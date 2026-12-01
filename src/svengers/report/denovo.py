"""De novo rows: event counts, alerts, collapse and the per-child guard."""

from __future__ import annotations

from collections import defaultdict

import numpy as np

from ..karyotype import aneuploid_sex_chromosomes
from .collapse import _bridges
from .owncalls import own_span


def denovo_event_count(rows: list[dict]) -> int:
    """De novo candidate events of one child: candidate sites merged by type
    with the collapse rule (`_bridges`), so that one event spanning several
    cohort sites (patients' breakpoints differ) counts once. Measured on PMS
    the effect is small — the children's candidates are mostly distinct
    small events (SMP-01: 116 sites, 114 events).
    """
    by: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for r in rows:
        by[(r["contig"], r["svtype"])].append((int(r["start"]), int(r["end"])))
    n = 0
    for ivs in by.values():
        ivs.sort(key=lambda iv: (iv[0], -iv[1]))
        cur = None
        for a, b in ivs:
            if cur is not None and _bridges(cur[0], cur[1], a, b):
                cur = (cur[0], max(cur[1], b))
            else:
                n += 1
                cur = (a, b)
    return n


# Per-child de novo guard. An absolute cutoff stopped meaning anything once
# the callset was measured: with > 20 events it flagged 664 of 665
# dataset_paper children and all 77 PMS children (and hid their de novo
# tables). Cohort-relative instead, as the carrier-load guard:
#   dataset_paper  median 75, p90 367, p99 3173 -> 5x median flags 63 (9.5%)
#   PMS            median 100, max 576          -> 5x median flags 1
# The absolute floor stays the cutoff below DENOVO_REL_MIN_CHILDREN children
# (family runs), where a median says nothing.
DENOVO_REL = 5.0
DENOVO_REL_MIN_CHILDREN = 20


# De novo row alerts, from Alexandre's IGV review of 63 high-impact de novo
# rows (2026-10-13): all 7 false ones were small (177 bp - 3.1 kb; one 3.1 kb
# site in 3 unrelated families), the smallest true one 10.5 kb. Recurrence
# alone is no sign of artefact: PMS's true 22q13 deletions share sites across
# up to 40 families, dataset_paper's SHANK2 and 16p11.2 across 2-3. Flagging
# < 1 kb, and recurrent below 10 kb, catches the 7 and none of the 56 true.
DENOVO_SMALL = 1_000
DENOVO_RECURRENT_MAX = 10_000


def denovo_alerts(size: int, n_families: int) -> list[str]:
    out = []
    if size < DENOVO_SMALL:
        out.append("de novo < 1 kb")
    if n_families >= 2 and size < DENOVO_RECURRENT_MAX:
        out.append(f"de novo récurrent ({n_families} familles)")
    return out


def collapse_denovo(rows: list[dict], own_idx_of=None, site_idx=None) -> list[dict]:
    """A family's de novo candidate sites as events, one per child and event.

    In a cohort ascertained for a locus, the merge makes one site per
    breakpoint cluster, and a child carrying the largest deletion is
    re-genotyped as carrier of every site nested in it: a PMS proband's
    8.2 Mb terminal 22q13 deletion filled the report's de novo table with 61
    sites. Each site first takes the child's own bounds (`own_span`, as on the
    family pages), then sites of the same child and type that overlap or
    bridge (`_bridges`, the family pages' rule) become one event, with the
    union of their bounds."""
    by: dict[tuple, list] = defaultdict(list)
    for r in rows:
        pos, end = int(r["start"]) + 1, int(r["end"])
        if own_idx_of is not None:
            idx = own_idx_of(r["child"])
            span = own_span(idx, r["contig"], pos, end, r["svtype"], {r["child"]})
            if span is not None:
                pos, end = span
        by[(r["child"], r["contig"], r["svtype"])].append((pos, end, r))
    out = []
    for (child, contig, svtype), items in by.items():
        items.sort(key=lambda t: t[0])
        cur = None
        for pos, end, r in items:
            if cur is not None and _bridges(cur["pos"], cur["end"], pos, end):
                cur["end"] = max(cur["end"], end)
                cur["sites"].append(r)
            else:
                cur = {"child": child, "contig": contig, "svtype": svtype,
                       "pos": pos, "end": end, "sites": [r]}
                out.append(cur)
    return out


def denovo_family_counts(denovo_by_family: dict[str, list[dict]]) -> dict[str, int]:
    """{site_id: families with a de novo candidate at that site}."""
    fams: dict[str, set] = defaultdict(set)
    for fid, rows in denovo_by_family.items():
        for r in rows:
            fams[r["site_id"]].add(fid)
    return {k: len(v) for k, v in fams.items()}


def denovo_counts(denovo_by_family: dict[str, list[dict]]) -> dict[str, int]:
    """{child: de novo candidate events}, across families."""
    per_child: dict[str, list[dict]] = defaultdict(list)
    for rows in denovo_by_family.values():
        for r in rows:
            per_child[r["child"]].append(r)
    return {c: denovo_event_count(rs) for c, rs in per_child.items()}


def denovo_cutoff(counts: dict[str, int], floor: int) -> float:
    """Count above which a child is a technical outlier: DENOVO_REL x the
    cohort median, never below `floor`."""
    if len(counts) < DENOVO_REL_MIN_CHILDREN:
        return float(floor)
    return max(float(floor), DENOVO_REL * float(np.median(list(counts.values()))))


def denovo_outliers(
    denovo_by_family: dict[str, list[dict]], threshold: int
) -> dict[str, int]:
    """Children with more de novo candidate events than `denovo_cutoff`.

    A genuine genome carries <1 de novo CNV on average; a child far above its
    cohort is a technical outlier (waviness under the QC bar, contamination,
    swap) whose candidates would drown the family tables — measured on
    dataset_paper: two such children held 39 of the 81 top-impact candidates.
    """
    counts = denovo_counts(denovo_by_family)
    cut = denovo_cutoff(counts, threshold)
    return {c: n for c, n in counts.items() if n > cut}


def drop_karyotype_denovo(
    denovo_by_family: dict[str, list[dict]], karyo: dict[str, dict]
) -> dict[str, tuple[str, int]]:
    """Removes, in place, the de novo candidates on a sex chromosome whose
    copy number the child's karyotype explains (chrX of an XXY boy);
    {child: (karyotype, candidates removed)}.

    The extra or missing chromosome reads as a whole-chromosome de novo gain
    or loss cut into dozens of sites: a dataset_paper XXY boy had 681 of his
    695 de novo sites on chrX, enough to be excluded as a technical outlier,
    and a 1.4 Mb piece of it over MECP2 looked like a de novo duplication.
    The aneuploidy itself is reported under « Chromosomes sexuels ».
    """
    sex_chr = {c: aneuploid_sex_chromosomes(k["karyotype"]) for c, k in karyo.items()}
    removed: dict[str, int] = defaultdict(int)
    for fid, rows in denovo_by_family.items():
        kept = []
        for r in rows:
            if r["contig"].removeprefix("chr") in sex_chr.get(r["child"], ()):
                removed[r["child"]] += 1
            else:
                kept.append(r)
        denovo_by_family[fid] = kept
    return {c: (karyo[c]["karyotype"], n) for c, n in removed.items()}
