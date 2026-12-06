"""Sub-threshold candidates: high-impact calls below the cohort threshold."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np
import pysam

from ..sexes import site_mode
from ..vcfout import span as vcf_span
from ..vcfout import spec_coords
from .cohortvcf import copies_at, site_copies
from .collapse import _reannotate
from .labels import gt_text

# Sub-threshold tier: a call the filter model under-scores but whose depth is
# unambiguous, private to its family and hitting an established dominant NDD
# gene. A PMS proband's 9 kb deletion of the 3' end of SHANK3 (CN 1, RD 0.50,
# GQ 99, confirmed in IGV) had SQ 0.38 for a threshold of 5: depth-only, no
# heterozygous site to read a BAF from in the GC-rich 22q13.33, noisy depth —
# v5's known weak spot on small depth-only deletions. A review list, not a
# PASS set.
SUB_MIN_GQ = 90
SUB_MIN_SIZE = 1_000
SUB_MIN_IMPACT = 0.90
# ... but they pile up in a few noisy genomes: without a cap, dataset_paper
# had 254 rows in 39 families, 71 in one genome (median 89 kb, no QC alert)
# and 53 in another; PMS 46 rows, 25 of them in one family's parent and
# child. A real sub-threshold event in an NDD gene is a one-off (per-genome
# counts on dataset_paper: 27 genomes with 1, 3 with 2, 2 with 3, then 4, 5,
# 8 ... 71); past SUB_MAX_PER_SAMPLE the genome's rows are masked and its
# other rows carry a QC alert instead. Left: PMS 8 rows, dataset_paper 39.
SUB_MAX_PER_SAMPLE = 3
# Large duplications: the v5 IGV review (blind, 141 depth-only calls) found
# 12 of 15 sub-threshold DUPs >= 100 kb true; SQ ranks nothing below the
# threshold (AUC 0.54 on DUPs). A de novo 15q11.2q13 duplication at CN 4 in
# an affected child was cut into LowSQ pieces (1.1 Mb and 5.7 Mb, SQ <= 0.06)
# by the repeats inside the region. Pieces of one carrier are joined across a
# gap of at most SUB_DUP_JOIN_FRAC of the joined span (and SUB_DUP_JOIN_MAX);
# a private join >= SUB_DUP_MIN_SIZE is a row whatever its genes. On the v5
# pool (665 trio children): 0.06 such rows per child.
SUB_DUP_MIN_SIZE = 100_000
SUB_DUP_JOIN_FRAC = 0.10
SUB_DUP_JOIN_MAX = 1_000_000


class SubCalls:
    """Sub-threshold candidates of a cohort (see `subthreshold_candidates`) in
    compact arrays. dataset_paper has ~6M of them (2,240 per genome): held as
    one dict each, plus an up-front sharer map, they took the report past
    32 GB; here they cost ~25 bytes each and sharers are looked up on demand,
    for the candidates of the family being written only."""

    _DT = np.dtype([("ci", np.int32), ("dup", np.int8), ("start", np.int64),
                    ("end", np.int64), ("cn", np.int8), ("gq", np.int16), ("sq", np.float32)])

    def __init__(self):
        self.samples: list[str] = []
        self.contigs: list[str] = []
        self._ci: dict[str, int] = {}
        self._rows: dict[str, np.ndarray] = {}
        self._chunks: dict[tuple[int, int], list] = defaultdict(list)
        self._by: dict[tuple[int, int], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}

    def add(self, sample: str, calls: list[tuple]) -> None:
        """calls: (contig, svtype, start, end, cn, gq, sq) of one sample."""
        si = len(self.samples)
        self.samples.append(sample)
        rows = np.array([(self._ci.setdefault(c, len(self._ci)), t == "DUP", a, b, cn, gq,
                          np.nan if sq is None else sq)
                         for c, t, a, b, cn, gq, sq in calls], dtype=self._DT)
        self._rows[sample] = rows
        for ci, dup in set(zip(rows["ci"].tolist(), rows["dup"].tolist(), strict=True)):
            sel = rows[(rows["ci"] == ci) & (rows["dup"] == dup)]
            self._chunks[(ci, dup)].append((sel["start"], sel["end"], np.full(len(sel), si, np.int32)))

    def freeze(self) -> SubCalls:
        self.contigs = sorted(self._ci, key=self._ci.get)
        for k, parts in self._chunks.items():
            st = np.concatenate([x[0] for x in parts])
            en = np.concatenate([x[1] for x in parts])
            sm = np.concatenate([x[2] for x in parts])
            o = np.argsort(st, kind="stable")
            self._by[k] = (st[o], en[o], sm[o])
        self._chunks = defaultdict(list)
        self._index = {s: i for i, s in enumerate(self.samples)}
        return self

    def __contains__(self, sample: str) -> bool:
        return sample in self._rows

    def __bool__(self) -> bool:
        return bool(self._rows)

    def __len__(self) -> int:
        return sum(len(r) for r in self._rows.values())

    def calls(self, sample: str) -> list[dict]:
        return [{"sample": sample, "contig": self.contigs[r["ci"]],
                 "svtype": "DUP" if r["dup"] else "DEL", "start": int(r["start"]),
                 "end": int(r["end"]), "cn": int(r["cn"]), "gq": int(r["gq"]),
                 "sq": None if np.isnan(r["sq"]) else float(r["sq"])}
                for r in self._rows.get(sample, ())]

    def sharers(self, sample: str, contig: str, start: int, end: int, svtype: str,
                min_ro: float = 0.5) -> set[str]:
        """Other samples with a candidate at reciprocal overlap >= min_ro."""
        entry = self._by.get((self._ci.get(contig, -1), svtype == "DUP"))
        if entry is None:
            return set()
        st, en, sm = entry
        length = end - start
        # RO >= 0.5 bounds a match to at most twice the call's length
        i = np.searchsorted(st, start - length, "left")
        j = np.searchsorted(st, end, "right")
        s_, e_, x_ = st[i:j], en[i:j], sm[i:j]
        ov = np.minimum(e_, end) - np.maximum(s_, start)
        hit = (ov > 0) & (ov >= min_ro * np.maximum(length, e_ - s_)) & (x_ != self._index[sample])
        return {self.samples[k] for k in np.unique(x_[hit])}


def clear_cn(svtype: str, cn: int, copies: int = 2) -> bool:
    """A copy number that leaves no doubt about the type, against the carrier's own
    copies at the call: a deletion below them, a duplication above (CN <= 1 and
    CN >= 3 with two copies; on a man's chrX outside the PARs CN 0 and CN >= 2)."""
    if copies <= 0:
        return False
    return cn < copies if svtype == "DEL" else svtype == "DUP" and cn > copies


def sub_gt(svtype: str, cn: int, copies: int = 2) -> str:
    """The genotype a sub-threshold row shows, from the call's copy number: with one
    copy haploid (``1``); else a duplication 0/1, a deletion 0/1 at CN 1, 1/1 at 0."""
    if copies == 1:
        return gt_text(2, 1)
    return "0/1" if svtype == "DUP" or cn == 1 else "1/1"


def _sample_subthreshold(task) -> list[tuple] | None:
    """One genome's sub-threshold candidates (see subthreshold_candidates);
    None when its VCF is missing or unreadable. ``task``: (VCF path, the sample's
    SamplePloidy or None)."""
    vcf_path, ploidy = task
    if not vcf_path.exists():
        return None
    calls = []
    try:
        with pysam.VariantFile(str(vcf_path)) as vf:
            lengths = {c.name: c.length for c in vf.header.contigs.values()}
            spec = spec_coords(vf.header)
            for rec in vf:
                if list(rec.filter.keys()) != ["LowSQ"]:
                    continue
                svtype = rec.info.get("SVTYPE")
                fmt = rec.samples[0]
                cn, gq = fmt.get("CN"), fmt.get("GQ")
                if cn is None or gq is None or gq < SUB_MIN_GQ:
                    continue
                start, end = vcf_span(rec, spec)
                if not clear_cn(svtype, cn, copies_at(ploidy, site_mode(rec.contig, start, end))):
                    continue
                end = min(end, lengths.get(rec.contig) or end)
                if end - start < SUB_MIN_SIZE:
                    continue
                calls.append((rec.contig, svtype, start, end, min(int(cn), 127),
                              min(int(gq), 32767), fmt.get("SQ")))
    except (OSError, ValueError):  # a report must survive a missing VCF
        return None
    return calls


def subthreshold_candidates(run_dir: Path, samples: list[str], jobs: int = 1,
                            ploidy: dict | None = None) -> SubCalls:
    """The calls rejected by the score alone (FILTER is exactly LowSQ) with a
    clear copy number (``clear_cn``: DEL CN <= 1, DUP CN >= 3 with two copies, from
    each sample's ``ploidy`` on chrX and chrY), GQ >= SUB_MIN_GQ and >=
    SUB_MIN_SIZE, from the published per-sample VCFs (read in parallel with
    ``jobs`` > 1, added in sample order)."""
    from ..parallel import pmap

    out = SubCalls()
    tasks = [(run_dir / "samples" / s / f"{s}.filtered.vcf.gz", (ploidy or {}).get(s))
             for s in samples]
    for s, calls in zip(samples, pmap(_sample_subthreshold, tasks, jobs), strict=True):
        if calls:
            out.add(s, calls)
    return out.freeze()


def join_dup_pieces(calls: list[dict]) -> list[dict]:
    """One carrier's sub-threshold DUP calls joined into events: neighbouring
    pieces on a contig whose gap is at most SUB_DUP_JOIN_FRAC of the joined
    span and SUB_DUP_JOIN_MAX, repeated until nothing joins (a large piece
    can bring a small neighbour within reach). Each event keeps its pieces
    (``pieces``), the highest CN and SQ and the lowest GQ."""
    groups = [[c] for c in sorted((c for c in calls if c["svtype"] == "DUP"),
                                  key=lambda c: (c["contig"], c["start"]))]
    joined = True
    while joined:
        joined, out = False, []
        for g in groups:
            last = out[-1] if out else None
            if last is not None and last[0]["contig"] == g[0]["contig"]:
                left_end = max(c["end"] for c in last)
                right_end = max(c["end"] for c in g)
                span = max(left_end, right_end) - last[0]["start"]
                if g[0]["start"] - left_end <= min(SUB_DUP_JOIN_FRAC * span, SUB_DUP_JOIN_MAX):
                    last.extend(g)
                    joined = True
                    continue
            out.append(list(g))
        groups = out
    events = []
    for g in groups:
        sqs = [c["sq"] for c in g if c["sq"] is not None]
        events.append({**g[0], "end": max(c["end"] for c in g),
                       "cn": max(c["cn"] for c in g), "gq": min(c["gq"] for c in g),
                       "sq": max(sqs) if sqs else None, "pieces": g})
    return events


def subthreshold_events(members: list[str], cands: SubCalls,
                        shown: list[dict], genes_fn=None, impact_fn=None,
                        segdup_iv=None, lcr_iv=None,
                        skip: set[str] | frozenset = frozenset(),
                        sex_aneuploid: dict[str, set[str]] | None = None,
                        ploidy: dict | None = None,
                        ) -> tuple[list[dict], dict[str, int]]:
    """(rows, masked): family-page rows for the members' sub-threshold calls
    (see SUB_*) found in no genome outside the family and not already on the
    page, that hit an established NDD gene (impact >= SUB_MIN_IMPACT,
    "SOUS-SEUIL NDD") or are duplications >= SUB_DUP_MIN_SIZE once their
    pieces are joined ("SOUS-SEUIL GRANDE DUP"; not on a sex chromosome whose
    copy number the carrier's karyotype changes, ``sex_aneuploid``);
    `masked` = {member: n} of the members past SUB_MAX_PER_SAMPLE, whose rows
    are left out. ``ploidy`` (cohort_ploidy) gives the genotypes their copies."""
    fam = set(members)
    rows, masked = [], {}
    for m in members:
        if m in skip:
            continue
        mine = []
        calls = cands.calls(m)
        aneu = {f"chr{x}" for x in (sex_aneuploid or {}).get(m, ())}
        aneu |= {x.removeprefix("chr") for x in aneu}
        units = []
        in_big = set()
        for j in join_dup_pieces(calls):
            if j["end"] - j["start"] < SUB_DUP_MIN_SIZE or j["contig"] in aneu:
                continue
            # private: the joined event and its largest piece (not every
            # piece: a small one can be a common CNV the event runs through,
            # as 15q11.2 BP1-BP2 next to a 15q11.2q13 duplication)
            big = max(j["pieces"], key=lambda c: c["end"] - c["start"])
            others = (cands.sharers(m, j["contig"], j["start"], j["end"], "DUP")
                      | cands.sharers(m, big["contig"], big["start"], big["end"], "DUP"))
            units.append((j, others, "SOUS-SEUIL GRANDE DUP"))
            in_big.update(id(c) for c in j["pieces"])
        units += [(c, None, "SOUS-SEUIL NDD") for c in calls if id(c) not in in_big]
        for c, others, rescue in units:
            if others is None:
                # cheapest test first: ~2,240 candidates per genome, most shared
                others = cands.sharers(m, c["contig"], c["start"], c["end"], c["svtype"])
            if others - fam:
                continue
            pos, end = c["start"] + 1, c["end"]
            if rescue == "SOUS-SEUIL NDD" and (
                    impact_fn is None
                    or impact_fn(c["contig"], c["start"], end, c["svtype"])[0] < SUB_MIN_IMPACT):
                continue
            if any(e["contig"] == c["contig"] and e["svtype"] == c["svtype"]
                   and min(e["end"], end) - max(e["pos"], pos) > 0.5 * max(e["end"] - e["pos"], end - pos)
                   for e in shown):
                continue
            also = sorted(x[-3:] for x in others & fam)
            sq = "" if c["sq"] is None else f"{c['sq']:.2f}"
            e = {
                "id": f"sub_{m}_{c['contig']}_{c['start']}",
                "contig": c["contig"], "pos": pos, "end": end, "svtype": c["svtype"],
                "size": end - c["start"], "filter": "LowSQ", "rescue": rescue,
                "genes": "", "impact": "", "sqmax": sq, "cfrac": "", "refcf": "",
                "lcr": "", "segdup": "", "support": "fort", "own": "LowSQ",
                "inherit": f"sous le seuil (SQ {sq})"
                           + (f" · {len(c['pieces'])} appels joints" if len(c.get("pieces", ())) > 1 else "")
                           + (f" · appel aussi chez {', '.join(also)}" if also else ""),
                "carriers": [m],
                "gt": [(sub_gt(c["svtype"], c["cn"], site_copies(
                            ploidy or {}, m, site_mode(c["contig"], c["start"], end))),
                        str(c["gq"]), str(c["cn"])) if x == m else ("—", "", "")
                       for x in members],
                "n_sites": 1, "_ids": [], "sub": True,
            }
            _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
            mine.append(e)
        if len(mine) > SUB_MAX_PER_SAMPLE:
            masked[m] = len(mine)
        else:
            rows += mine
    return _merge_member_rows(rows, members, genes_fn, impact_fn, segdup_iv, lcr_iv), masked


def _merge_member_rows(rows: list[dict], members: list[str], genes_fn=None, impact_fn=None,
                       segdup_iv=None, lcr_iv=None) -> list[dict]:
    """One row per event: the sub-threshold rows of several members that
    cover the same event (same type, overlap > 50 % of the larger) become one
    row with every carrier. A parent and child carrying the same inherited
    duplication came out as a row each (v1.6.0: 7 PMS events took 15 of the
    41 large-DUP rows)."""
    out: list[dict] = []
    for e in rows:
        m = e["carriers"][0]
        twin = next((x for x in out
                     if x["contig"] == e["contig"] and x["svtype"] == e["svtype"]
                     and m not in x["carriers"]
                     and min(x["end"], e["end"]) - max(x["pos"], e["pos"])
                     > 0.5 * max(x["end"] - x["pos"], e["end"] - e["pos"])), None)
        if twin is None:
            out.append(e)
            continue
        k = members.index(m)
        twin["carriers"].append(m)
        twin["gt"][k] = e["gt"][k]
        if e["rescue"] == "SOUS-SEUIL GRANDE DUP":
            twin["rescue"] = e["rescue"]
        if e["sqmax"] and (not twin["sqmax"] or float(e["sqmax"]) > float(twin["sqmax"])):
            twin["sqmax"] = e["sqmax"]
        if (e["pos"], e["end"]) != (twin["pos"], twin["end"]):
            twin["pos"], twin["end"] = min(twin["pos"], e["pos"]), max(twin["end"], e["end"])
            twin["size"] = twin["end"] - twin["pos"] + 1
            _reannotate(twin, genes_fn, impact_fn, segdup_iv, lcr_iv)
    return out
