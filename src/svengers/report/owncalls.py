"""Each carrier's own per-sample calls and the cohort-site PASS lookups."""

from __future__ import annotations

import bisect
from collections import defaultdict
from pathlib import Path

import pysam

from ..vcfout import span as vcf_span
from ..vcfout import spec_coords
from .collapse import _bridges
from .labels import REPORT_TYPES


def own_call_index(run_dir: Path, members: list[str], details: dict | None = None) -> dict:
    """{(contig, svtype): [(start, stop, is_pass, member)]} of the family's OWN calls.

    ``details``, when given, is filled in the same pass with
    {(member, contig, svtype): [(start, stop, own_call_fields(rec))]}, for the
    per-carrier evidence of the family export (#8).

    A cohort site records a breakpoint cluster; re-genotyping then assigns a
    genotype to every sample, whether or not that sample ever produced a call
    there. On PMS, 80% of the PASS events a family "carries" have no call of
    their own behind them — and blind IGV review scored those 0/33, against
    3/9 for the ones backed by an own PASS call. The distinction has to be
    visible, so it is computed here from the published per-sample VCFs.
    """
    idx: dict[tuple[str, str], list[tuple[int, int, bool, str]]] = defaultdict(list)
    for m in members:
        vcf_path = run_dir / "samples" / m / f"{m}.filtered.vcf.gz"
        if not vcf_path.exists():
            continue
        try:
            with pysam.VariantFile(str(vcf_path)) as vf:
                lengths = {c.name: c.length for c in vf.header.contigs.values()}
                spec = spec_coords(vf.header)
                for rec in vf:
                    svtype = rec.info.get("SVTYPE")
                    if svtype in REPORT_TYPES:
                        # per-sample VCFs written before vcfout clamped END
                        # run up to one depth bin past the contig end, and
                        # own_span hands these ends straight to the rows
                        start, stop = vcf_span(rec, spec)
                        if lengths.get(rec.contig):
                            stop = min(stop, lengths[rec.contig])
                        idx[(rec.contig, svtype)].append(
                            (start + 1, stop, list(rec.filter.keys()) == ["PASS"], m)
                        )
                        if details is not None:
                            details.setdefault((m, rec.contig, svtype), []).append(
                                (start + 1, stop, own_call_fields(rec, start + 1, stop)))
        except (OSError, ValueError):  # a report must survive a missing VCF
            continue
    for k in idx:
        idx[k].sort()
    for v in (details or {}).values():
        v.sort(key=lambda t: (t[0], t[1]))
    return idx


def own_call_fields(rec, pos: int, end: int) -> dict:
    """A member's own call as the family export gives it (#8): id, FILTER,
    bounds (1-based inclusive), SOURCE, precision, CIPOS/CIEND and the
    sample's evidence (SQ, PE, SR, CG, RD, CNQ), and the model that scored it."""
    info, fmt = rec.info, rec.samples[0]

    def get(d, k):
        try:
            v = d.get(k)
        except (KeyError, ValueError):  # undeclared in an older header
            return None
        return v

    def ci(k):
        v = get(info, k)
        return None if v is None else tuple(int(x) for x in v)
    return {
        "id": rec.id or "", "filter": ";".join(rec.filter.keys()) or "PASS",
        "start": pos, "end": end, "source": get(info, "SOURCE") or "",
        "precise": not bool(get(info, "IMPRECISE")),
        "cipos": ci("CIPOS"), "ciend": ci("CIEND"),
        "sq": get(fmt, "SQ"), "gq": get(fmt, "GQ"), "pe": get(fmt, "PE"), "sr": get(fmt, "SR"),
        "cg": get(fmt, "CG"), "rd": get(fmt, "RD"), "cnq": get(fmt, "CNQ"),
        "model_version": get(info, "MODEL_VER") or "",
    }


def own_call_detail(details: dict, member: str, contig: str, pos: int, end: int,
                    svtype: str, min_ro: float = 0.5) -> dict | None:
    """The member's own call behind a row: same type, reciprocal overlap >=
    ``min_ro`` (the rule of ``own_call_status``), a PASS call before a
    filtered one, then the larger overlap; None without one."""
    best, best_key = None, None
    for op, oe, f in details.get((member, contig, svtype), ()):
        if op > end:
            break
        ov = min(end, oe) - max(pos, op)
        if ov <= 0:
            continue
        ro = ov / max(end - pos, oe - op, 1)
        if ro < min_ro:
            continue
        key = (f["filter"] == "PASS", ro)
        if best_key is None or key > best_key:
            best, best_key = f, key
    return best


def own_call_status(idx: dict, contig: str, pos: int, end: int, svtype: str,
                    min_ro: float = 0.5) -> str:
    """"PASS", "filtré" or "" for the family's own call behind a cohort site."""
    best = ""
    for rec in idx.get((contig, svtype), ()):
        op, oe, is_pass = rec[0], rec[1], rec[2]
        if op > end:
            break
        ov = min(end, oe) - max(pos, op)
        if ov > 0 and ov / max(end - pos, oe - op) >= min_ro:
            if is_pass:
                return "PASS"
            best = "filtré"
    return best


def own_span(idx: dict, contig: str, pos: int, end: int, svtype: str,
             carriers, min_ro: float = 0.5, min_call_frac: float = 0.1):
    """The carriers' own breakpoints for a cohort site, or None.

    A cohort site carries its cluster representative's coordinates, and in a
    cohort ascertained for a locus the cluster pools patients with different
    breakpoints. Re-genotyping then gives a carrier GQ 99 on a site that does
    not match its event, as long as most of the site has the right copy
    number in it: FAM-10 (own call from 45,146,001, site from
    44,116,001) and FAM-09 (own calls from 43,785,001, site from
    43,570,001) were drawn up to 1 Mb too long.

    The carriers' own calls overlapping the site are chained with the
    collapse rule (`_bridges`): a large depth event comes back in pieces —
    FAM-09's deletion in nine, none overlapping its site by half — so the
    chain, not a single call, stands for the carrier's event. The best chain
    replaces the site's span when it matches the site at reciprocal overlap
    >= `min_ro`, the rule of the "appel propre" column. The span can grow as
    well as shrink: FAM-11's duplication was merged into a site
    starting 141 kb inside it. The reciprocal overlap is the scale guard: a
    small site inside a large own call (a polymorphism the mother also
    carries) keeps its own bounds.

    Only PASS own calls set the chain's ends: allowing any own call moved 57k
    PMS rows on calls the filter had rejected. Filtered own calls still link
    PASS pieces inside a chain — the middle 138 kb of FAM-08's
    deletion is a LowSQ call, and without it the event split in two. A call
    joins only if at least `min_call_frac` of it lies in the site: a call
    touching the site's edge belongs to the neighbour (a 19 kb subtelomeric
    PASS call sharing 1 bp with its site pushed rows past the end of chr22).

    An own PASS call whose own cohort site failed the cohort filters (5th
    field False, see `_cohort_site_pass`) links but does not set ends either:
    FAM-14's 23 kb PASS call at 50,796,001-50,819,001 belongs to the
    subtelomeric site every PMS sample carries, and ran the row past chr22.
    Nor does a call nested in a longer one: FAM-06's 712 kb LowSQ
    duplication holds five PASS calls of 0.1-0.8 kb, which clipped the row to
    a sub-kb breakpoint inside the event and split the 5.6 Mb duplication.
    """
    calls = []
    for rec in idx.get((contig, svtype), ()):
        op, oe, is_pass = rec[0], rec[1], rec[2]
        if op > end:
            break
        who = rec[3] if len(rec) > 3 else None
        ov = min(end, oe) - max(pos, op)
        if who in carriers and ov > 0 and ov >= min_call_frac * (oe - op):
            anchors = is_pass and (len(rec) < 5 or rec[4] is not False)
            calls.append((op, oe, anchors))
    # longest first at equal starts, so a nested call always follows its host
    calls.sort(key=lambda c: (c[0], -c[1]))
    reach = None
    for k, (op, oe, _anchors) in enumerate(calls):
        if reach is not None and oe <= reach:
            calls[k] = (op, oe, False)          # nested: links, never an end
        reach = oe if reach is None else max(reach, oe)
    # chains: [start, end, first PASS start, last PASS end]
    chains = []
    for op, oe, anchors in calls:
        if chains and _bridges(chains[-1][0], chains[-1][1], op, oe):
            c = chains[-1]
            c[1] = max(c[1], oe)
        else:
            chains.append([op, oe, None, None])
            c = chains[-1]
        if anchors:
            c[2] = op if c[2] is None else min(c[2], op)
            c[3] = oe if c[3] is None else max(c[3], oe)
    spans = [(c[2], c[3]) for c in chains if c[2] is not None]
    if not spans:
        return None

    def ro(c):
        return (min(end, c[1]) - max(pos, c[0])) / max(end - pos, c[1] - c[0])

    best = max(spans, key=ro)
    return best if ro(best) >= min_ro else None


def _site_index(sites: list[dict]):
    """{(contig, svtype): (sorted [(pos, end, is_pass)], starts)} of cohort sites."""
    by: dict[tuple[str, str], list[tuple[int, int, bool]]] = defaultdict(list)
    for st in sites:
        by[(st["contig"], st["svtype"])].append((st["start"] + 1, st["end"], st["filter"] == "PASS"))
    out = {}
    for k, v in by.items():
        v.sort()
        out[k] = (v, [x[0] for x in v])
    return out


def _cohort_site_pass(site_idx: dict, contig: str, op: int, oe: int, svtype: str,
                      min_ro: float = 0.5):
    """FILTER==PASS of the cohort site an own call belongs to (best reciprocal
    overlap >= min_ro), or None when no site matches it."""
    entry = site_idx.get((contig, svtype))
    if entry is None:
        return None
    lst, starts = entry
    length = max(oe - op, 1)
    # RO >= 0.5 bounds a matching site to at most twice the call's length
    i = bisect.bisect_left(starts, op - length)
    j = bisect.bisect_right(starts, oe)
    best, best_ro = None, 0.0
    for sp, se, ok in lst[i:j]:
        ov = min(se, oe) - max(sp, op)
        if ov <= 0:
            continue
        r = ov / max(se - sp, length)
        if r >= min_ro and r > best_ro:
            best, best_ro = ok, r
    return best
