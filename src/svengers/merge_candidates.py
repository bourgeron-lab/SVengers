"""Reconciliation of HMM depth segments and PE/SR junctions into candidates.

- depth segment + concordant junction  -> one call, junction coordinates
  (base-pair precise when both ends have split reads), source=BOTH;
- junction alone -> call kept below the size where depth is underpowered,
  source=JUNCTION;
- depth segment alone -> imprecise call, source=DEPTH (large CNVs without
  clean breakpoints, e.g. in repeats).
"""

from __future__ import annotations

import logging
from bisect import bisect_left, bisect_right

import numpy as np

from .breakpoints.cluster import Junction
from .config import Config
from .segment.hmm import Segment
from .variants import SOURCE_BOTH, SOURCE_DEPTH, SOURCE_JUNCTION, CNVCall

logger = logging.getLogger(__name__)


def segment_to_call(
    contig: str, seg: Segment, bin_size: int, ploidy: int, config: Config
) -> CNVCall:
    svtype = "DEL" if seg.cn < ploidy else "DUP"
    call = CNVCall(
        contig=contig,
        start=seg.start_bin * bin_size,
        end=seg.end_bin * bin_size,
        svtype=svtype,
        source=SOURCE_DEPTH,
        cn=seg.cn,
        cn_posterior=seg.posterior,
        mean_ratio=seg.mean_ratio,
        n_bins=seg.n_bins,
        masked_frac=seg.masked_frac,
        cipos=(-bin_size * (1 + seg.trim_left), bin_size),
        ciend=(-bin_size, bin_size * (1 + seg.trim_right)),
        precise=False,
    )
    if seg.n_bins < config.segment.min_bins:
        call.filters.append("NoEvidence")
    if seg.masked_frac > config.segment.max_masked_frac:
        call.filters.append("MaxN")
    if seg.posterior < config.segment.min_cn_posterior:
        call.filters.append("LowPosterior")
    if call.size < config.breakpoint.min_size:
        call.filters.append("MinSize")
    return call


def _boundary_tolerance(size: int, bin_size: int) -> int:
    return max(2 * bin_size, int(0.1 * size))


def reconcile(
    contig: str,
    segments: list[Segment],
    junctions: list[Junction],
    bin_size: int,
    ploidy: int,
    config: Config,
) -> list[CNVCall]:
    calls: list[CNVCall] = []
    # a segment called against its own baseline (a PAR) is typed against it
    seg_calls = [
        segment_to_call(contig, seg, bin_size, seg.baseline if seg.baseline >= 0 else ploidy, config)
        for seg in segments
        if seg.cn != (seg.baseline if seg.baseline >= 0 else ploidy)
    ]
    used_junction = np.zeros(len(junctions), dtype=bool)
    # junctions per type, sorted by start: a call only looks at those whose
    # start can lie within its tolerance (the scan over every junction per
    # call was quadratic on junction-dense genomes)
    by_type: dict[str, tuple[list[int], list[int]]] = {}
    for j in sorted(range(len(junctions)), key=lambda j: junctions[j].start):
        starts, idx = by_type.setdefault(junctions[j].svtype, ([], []))
        starts.append(junctions[j].start)
        idx.append(j)

    for call in seg_calls:
        # masked ends trimmed off the segment widen the tolerance by as much
        trimmed = max(-call.cipos[0], call.ciend[1]) - bin_size
        base_tol = _boundary_tolerance(call.size, bin_size) + trimmed
        best_idx, best_dist = -1, None
        starts, idx = by_type.get(call.svtype, ([], []))
        # the largest tolerance a matching junction can have: a junction's own
        # 10 % reaches past 2 bins only if it is longer than the call, and
        # matching keeps it below 1.25x the call (+2: float rounding)
        reach = max(base_tol, 2 * bin_size, int(0.125 * call.size) + 2)
        lo = bisect_left(starts, call.start - reach)
        hi = bisect_right(starts, call.start + reach)
        # candidates in junction order: the first of equally distant ones wins
        for j in sorted(idx[lo:hi]):
            junc = junctions[j]
            if used_junction[j]:
                continue
            dist = max(abs(junc.start - call.start), abs(junc.end - call.end))
            # 10 % of the larger of the two: a mosaic deletion's depth run stops
            # short of its junction (a 96 kb deletion at ratio 0.66 came out as an
            # 83 kb run, 79 bp past the 10 %-of-run tolerance)
            tol = max(base_tol, _boundary_tolerance(junc.size, bin_size))
            if dist <= tol and (best_dist is None or dist < best_dist):
                best_idx, best_dist = j, dist
        if best_idx >= 0:
            junc = junctions[best_idx]
            used_junction[best_idx] = True
            call.start, call.end = junc.start, junc.end
            call.cipos, call.ciend = junc.cipos, junc.ciend
            call.pe_support = junc.pe
            call.sr_support = junc.sr
            call.cig_support = junc.cig
            call.precise = junc.precise
            call.source = SOURCE_BOTH
            if junc.homlen >= 0:
                call.info_extra["HOMLEN"] = junc.homlen
            # junction-confirmed calls are exempt from depth-only caveats
            call.filters = [
                f for f in call.filters if f not in ("LowPosterior", "NoEvidence")
            ]
        calls.append(call)

    max_no_depth = config.breakpoint.junction_only_max_size
    for j, junc in enumerate(junctions):
        if used_junction[j] or junc.size > max_no_depth:
            continue
        if (
            config.breakpoint.dup_junction_requires_sr
            and junc.svtype == "DUP"
            and junc.sr == 0
            and junc.cig == 0
        ):
            continue  # everted pairs alone: overwhelmingly artifactual
        call = CNVCall(
            contig=contig,
            start=junc.start,
            end=junc.end,
            svtype=junc.svtype,
            source=SOURCE_JUNCTION,
            cipos=junc.cipos,
            ciend=junc.ciend,
            pe_support=junc.pe,
            sr_support=junc.sr,
            cig_support=junc.cig,
            precise=junc.precise,
        )
        if junc.homlen >= 0:
            call.info_extra["HOMLEN"] = junc.homlen
        if junc.size < config.breakpoint.min_size:
            call.filters.append("MinSize")
        calls.append(call)

    calls.sort(key=lambda c: (c.start, c.end))
    n_both = sum(1 for c in calls if c.source == SOURCE_BOTH)
    logger.debug(
        "%s: %d calls (%d depth+junction, %d junction-only)",
        contig, len(calls), n_both,
        sum(1 for c in calls if c.source == SOURCE_JUNCTION),
    )
    return calls
