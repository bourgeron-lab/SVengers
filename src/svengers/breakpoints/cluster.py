"""Clustering of discordant-pair and split-read evidence into junctions.

A *junction* is a putative adjacency (two breakpoints on the same contig for
DEL/tandem-DUP). PE clusters give imprecise intervals; SR pileups refine them
to base pairs. SR-only junctions are also formed (small events below insert
resolution) but flagged as such for the downstream filter.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np

from ..config import BreakpointConfig
from ..extract.store import PE_DEL, PE_DUP, SR_LEFT_CLIP, SR_RIGHT_CLIP, InsertModel

logger = logging.getLogger(__name__)

DUP_TOL = 20        # bp a tandem-DUP breakpoint may lie inside its outermost everted read (make_junctions)
DUP_MIN_SPAN = 20   # everted pairs closer than this are read-through artefacts, not duplication evidence
TAIL_Z = 8.0        # fragments up to mu + TAIL_Z sigma: the insert tail del_pair_bound weighs (longer: deletions)
# contigs left out of the stray-pair density: one copy or none in many genomes
_NOT_AUTOSOMES = frozenset({"chrX", "chrY", "chrM", "X", "Y", "M", "MT"})


def del_pair_bound(fragments: np.ndarray, genome_bp: int, insert: InsertModel,
                   config: BreakpointConfig) -> float:
    """The fragment length a deletion-like pair must exceed to count (breakpoint.pe_del_min_z,
    pe_del_stray_per_gap): mu + pe_del_min_z sigma, raised until at most pe_del_stray_per_gap
    tail pairs are left per PE cluster gap (mu + 3 sigma, as in cluster_pe) over `genome_bp`.
    ``fragments``: the deletion-like pairs' fragments (start-to-start span + read length) of
    those `genome_bp`; only those up to mu + TAIL_Z sigma are weighed (the insert tail, and the
    pairs of the smaller deletions, which make the bound a little stricter)."""
    mu, sigma = float(insert.mu), float(insert.sigma)
    floor = mu + config.pe_del_min_z * sigma
    if config.pe_del_stray_per_gap <= 0 or sigma <= 0 or genome_bp <= 0:
        return floor
    tail = np.sort(fragments[(fragments > floor) & (fragments <= mu + TAIL_Z * sigma)])
    allowed = int(config.pe_del_stray_per_gap * genome_bp / (mu + 3 * sigma))
    if len(tail) <= allowed:
        return floor
    return float(tail[len(tail) - allowed - 1])   # at most `allowed` fragments exceed it


def store_del_pair_bound(store, insert: InsertModel, config: BreakpointConfig) -> float:
    """del_pair_bound over a store's autosomes (contig lengths from the depth bins)."""
    rl = float(store.read_length or insert.read_length or 150.0)
    frags, genome_bp = [], 0
    for contig in store.contigs:
        if contig in _NOT_AUTOSOMES or not store.has_junction_evidence(contig):
            continue
        pe = store.pe(contig, 0, 2**62)
        m = np.asarray(pe["orient"]) == PE_DEL
        frags.append(np.asarray(pe["pos2"], np.int64)[m] - np.asarray(pe["pos1"], np.int64)[m] + rl)
        genome_bp += int(store.root[contig]["depth_raw"].shape[0]) * store.bin_size
    fragments = np.concatenate(frags) if frags else np.zeros(0, np.int64)
    return del_pair_bound(fragments.astype(np.float64), genome_bp, insert, config)


def keep_del_pairs(pe: dict[str, np.ndarray], bound: float | None, read_length: float) -> dict[str, np.ndarray]:
    """`pe` without the deletion-like pairs whose fragment (span + read length) is at most `bound`."""
    if bound is None or not len(pe["orient"]):
        return pe
    span = np.asarray(pe["pos2"], np.int64) - np.asarray(pe["pos1"], np.int64)
    drop = (np.asarray(pe["orient"]) == PE_DEL) & (span + read_length <= bound)
    if not drop.any():
        return pe
    return {k: v[~drop] for k, v in pe.items()}


@dataclass
class PECluster:
    orient: int
    n: int
    mean_mapq: float
    pos1_lo: int
    pos1_hi: int
    pos2_lo: int
    pos2_hi: int


@dataclass
class SRBreakpoint:
    pos: int
    side: int          # SR_LEFT_CLIP / SR_RIGHT_CLIP
    n: int
    mean_mapq: float
    max_cliplen: int


@dataclass
class Junction:
    svtype: str        # "DEL" | "DUP"
    start: int         # 0-based breakpoint (left)
    end: int           # 0-based breakpoint (right, exclusive)
    cipos: tuple[int, int]
    ciend: tuple[int, int]
    pe: int
    sr_start: int
    sr_end: int
    precise: bool
    homlen: int = -1   # reference micro-homology at the junction (-1 = not measured)
    cig: int = 0       # reads carrying the event as a CIGAR deletion

    @property
    def sr(self) -> int:
        return self.sr_start + self.sr_end

    @property
    def size(self) -> int:
        return self.end - self.start


def cluster_pe(
    pe: dict[str, np.ndarray],
    insert: InsertModel,
    config: BreakpointConfig,
    orient_wanted: int,
) -> list[PECluster]:
    """Greedy single-linkage clustering of same-orientation pairs sorted by pos1.

    A pair joins the open cluster if its pos1 gap is within the insert spread
    AND its pos2 is compatible with the cluster's running pos2 range.
    """
    sel = pe["orient"] == orient_wanted
    if not sel.any():
        return []
    pos1 = pe["pos1"][sel].astype(np.int64)
    pos2 = pe["pos2"][sel].astype(np.int64)
    mapq = pe["mapq"][sel].astype(np.float64)
    # already sorted by pos1 in the store; enforce for safety
    order = np.argsort(pos1, kind="stable")
    pos1, pos2, mapq = pos1[order], pos2[order], mapq[order]

    gap = insert.mu + 3 * insert.sigma
    clusters: list[PECluster] = []
    start_idx = 0
    p2_lo = p2_hi = pos2[0]

    def _flush(a: int, b: int, lo: int, hi: int) -> None:
        n = b - a
        if n >= config.min_pe:
            clusters.append(
                PECluster(
                    orient=orient_wanted,
                    n=n,
                    mean_mapq=float(mapq[a:b].mean()),
                    pos1_lo=int(pos1[a]),
                    pos1_hi=int(pos1[b - 1]),
                    pos2_lo=int(lo),
                    pos2_hi=int(hi),
                )
            )

    for i in range(1, len(pos1)):
        compatible = (
            pos1[i] - pos1[i - 1] <= gap
            and min(abs(pos2[i] - p2_lo), abs(pos2[i] - p2_hi)) <= gap
        )
        if compatible:
            p2_lo, p2_hi = min(p2_lo, pos2[i]), max(p2_hi, pos2[i])
        else:
            _flush(start_idx, i, p2_lo, p2_hi)
            start_idx = i
            p2_lo = p2_hi = pos2[i]
    _flush(start_idx, len(pos1), p2_lo, p2_hi)
    return clusters


def sr_pileups(sr: dict[str, np.ndarray], config: BreakpointConfig) -> dict[str, np.ndarray]:
    """cluster_sr's pileups as arrays (pos, side, n, mean_mapq, max_cliplen),
    in its order: no Python object per pileup (a junction-dense contig has
    millions)."""
    parts = []
    for side in (SR_LEFT_CLIP, SR_RIGHT_CLIP):
        sel = sr["side"] == side
        if not sel.any():
            continue
        pos = sr["pos"][sel].astype(np.int64)
        mapq = sr["mapq"][sel].astype(np.float64)
        clip = sr["cliplen"][sel].astype(np.int64)
        order = np.argsort(pos, kind="stable")
        pos, mapq, clip = pos[order], mapq[order], clip[order]

        starts = np.concatenate([[0], np.flatnonzero(np.diff(pos) > config.sr_pos_tolerance) + 1])
        n = np.diff(np.concatenate([starts, [len(pos)]]))
        keep = n >= config.min_sr
        mapq_sum = np.add.reduceat(mapq, starts)[keep]
        clip_max = np.maximum.reduceat(clip, starts)[keep]
        a, n = starts[keep], n[keep]
        # the median of a sorted group: its middle clip, or the mean of the two
        med = (pos[a + (n - 1) // 2] + pos[a + n // 2]) / 2
        parts.append((med.astype(np.int64), np.full(len(n), side, np.int64), n.astype(np.int64),
                      mapq_sum / n, clip_max))
    if not parts:
        return {k: np.zeros(0, np.float64 if k == "mean_mapq" else np.int64)
                for k in ("pos", "side", "n", "mean_mapq", "max_cliplen")}
    cols = [np.concatenate(c) for c in zip(*parts, strict=True)]
    order = np.argsort(cols[0], kind="stable")   # by position, left-clip pileups first on ties
    return dict(zip(("pos", "side", "n", "mean_mapq", "max_cliplen"),
                    (c[order] for c in cols), strict=True))


def cluster_sr(
    sr: dict[str, np.ndarray], config: BreakpointConfig
) -> list[SRBreakpoint]:
    """Pile up clip positions (per side) within the position tolerance.

    Vectorised over the groups (a whole contig's clips are millions; the
    per-clip loop was 70 % of `svengers bnd`): same pileups, positions and
    order as the loop kept in the tests as reference."""
    p = sr_pileups(sr, config)
    return [
        SRBreakpoint(pos=m, side=s, n=k, mean_mapq=q, max_cliplen=c)
        for m, s, k, q, c in zip(p["pos"].tolist(), p["side"].tolist(), p["n"].tolist(),
                                 p["mean_mapq"].tolist(), p["max_cliplen"].tolist(), strict=True)
    ]


def cluster_cigar_dels(
    cig: dict[str, np.ndarray], config: BreakpointConfig, pos_tol: int = 10
) -> list[Junction]:
    """Cluster large CIGAR deletions into precise DEL junctions.

    Aligners left-align indels, so reads carrying the same deletion agree on
    (pos, len) almost exactly; a small tolerance absorbs tandem-repeat jitter.
    """
    if not len(cig.get("pos", ())):
        return []
    pos = cig["pos"].astype(np.int64)
    svlen = cig["svlen"].astype(np.int64)
    order = np.lexsort((svlen, pos))
    pos, svlen = pos[order], svlen[order]

    junctions: list[Junction] = []
    start_idx = 0
    for i in range(1, len(pos) + 1):
        boundary = (
            i == len(pos)
            or pos[i] - pos[start_idx] > pos_tol
            or abs(svlen[i] - svlen[start_idx]) > max(pos_tol, 0.1 * svlen[start_idx])
        )
        if not boundary:
            continue
        n = i - start_idx
        if n >= config.min_cigar_support:
            p = int(np.median(pos[start_idx:i]))
            ln = int(np.median(svlen[start_idx:i]))
            if config.min_size <= ln <= config.max_junction_size:
                junctions.append(
                    Junction(
                        svtype="DEL", start=p, end=p + ln,
                        cipos=(0, 0), ciend=(0, 0),
                        pe=0, sr_start=0, sr_end=0,
                        precise=True, cig=n,
                    )
                )
        start_idx = i
    return junctions


def _nearest_sr(
    breakpoints: list[SRBreakpoint], side: int, lo: int, hi: int
) -> SRBreakpoint | None:
    """Best SR pileup of the wanted side within [lo, hi] (most reads wins;
    the first of equals in position order). Reference for _SRIndex."""
    best = None
    for bp in breakpoints:
        if bp.side != side or not (lo <= bp.pos <= hi):
            continue
        if best is None or bp.n > best.n:
            best = bp
    return best


class _SRIndex:
    """_nearest_sr by binary search on per-side, position-sorted pileups.

    The linear scan ran once per PE cluster over every pileup of the contig:
    quadratic, and a noisy genome has millions of pileups (a batch of five
    noisy dataset_paper genomes: 1.9 M on chr20, 7 of the 13 min of its chr20
    call, 5-9 h per genome). Same answer: the pileups of one side keep their relative
    order, so the first maximum in the window is the same pileup.
    """

    def __init__(self, breakpoints: list[SRBreakpoint]):
        self._by_side: dict[int, tuple[np.ndarray, list[SRBreakpoint]]] = {}
        for side in {bp.side for bp in breakpoints}:
            bps = [bp for bp in breakpoints if bp.side == side]
            order = sorted(range(len(bps)), key=lambda i: bps[i].pos)  # stable
            bps = [bps[i] for i in order]
            self._by_side[side] = (np.array([bp.pos for bp in bps], dtype=np.int64), bps)

    def nearest(self, side: int, lo: int, hi: int) -> SRBreakpoint | None:
        entry = self._by_side.get(side)
        if entry is None:
            return None
        pos, bps = entry
        i = int(np.searchsorted(pos, lo, "left"))
        j = int(np.searchsorted(pos, hi, "right"))
        best = None
        for bp in bps[i:j]:
            if best is None or bp.n > best.n:
                best = bp
        return best


class _SRArrayIndex:
    """_SRIndex on sr_pileups' arrays: (pos, n) of the first best-supported
    pileup of a side in [lo, hi] (np.argmax gives the first maximum, as the
    loop's strict "more reads wins")."""

    def __init__(self, piles: dict[str, np.ndarray]):
        self._by_side = {}
        for side in np.unique(piles["side"]).tolist():
            sel = piles["side"] == side   # pileups are position-sorted: so is each side
            self._by_side[side] = (piles["pos"][sel], piles["n"][sel])

    def nearest(self, side: int, lo: int, hi: int) -> tuple[int, int] | None:
        entry = self._by_side.get(side)
        if entry is None:
            return None
        pos, n = entry
        i = int(np.searchsorted(pos, lo, "left"))
        j = int(np.searchsorted(pos, hi, "right"))
        if i >= j:
            return None
        k = i + int(np.argmax(n[i:j]))
        return int(pos[k]), int(n[k])


def make_junctions(
    pe: dict[str, np.ndarray],
    sr: dict[str, np.ndarray],
    insert: InsertModel,
    config: BreakpointConfig,
    min_fragment: float | None = None,
) -> list[Junction]:
    """Combine PE clusters and SR pileups into DEL/DUP junction candidates.

    ``min_fragment``: deletion-like pairs count only beyond this fragment length
    (span + read length; the store's pe_del_bound, see del_pair_bound). None: all.

    Geometry (leftmost read recorded, FR library):
    - DEL: +/- pair with stretched insert. Left breakpoint lies right of the
      forward reads (pos1_hi .. pos1_hi + mu); right breakpoint left of the
      reverse reads (pos2_lo - mu .. pos2_lo + read length). At the left
      breakpoint reads are clipped on their RIGHT; at the right breakpoint on
      their LEFT.
    - Tandem DUP: everted -/+ pair, both reads inside the copy. The junction
      joins the DUP's END back to its START: reads crossing it are clipped on
      the LEFT at the start and on the RIGHT at the end (the DEL sides
      swapped, as in resolve.py). The reverse read starts at or right of the
      start, the forward read ends at or left of the end: start breakpoint in
      [pos1_lo - mu, pos1_lo + DUP_TOL], end in [pos2_hi + DUP_TOL, pos2_hi + mu
      + read length]. Wider windows reach clip pileups inside the copy and give
      a junction too short or inverted (a copy smaller than the insert has
      both windows overlapping). Pairs with pos2 - pos1 < DUP_MIN_SPAN (reads
      overlapping past each other on a fragment shorter than the read: everted
      by orientation, not by a duplication) are left out.
    """
    sr_bps = sr_pileups(sr, config)
    sr_index = _SRArrayIndex(sr_bps)
    junctions: list[Junction] = []
    mu = int(insert.mu) or 500
    rl = int(insert.read_length) if getattr(insert, "read_length", 0) else 150
    pe = keep_del_pairs(pe, min_fragment, rl)
    span = pe["pos2"].astype(np.int64) - pe["pos1"].astype(np.int64)
    pe_dup = {k: v[(pe["orient"] != PE_DUP) | (span >= DUP_MIN_SPAN)] for k, v in pe.items()}

    for orient, svtype in ((PE_DEL, "DEL"), (PE_DUP, "DUP")):
        for cl in cluster_pe(pe if orient == PE_DEL else pe_dup, insert, config, orient):
            if orient == PE_DEL:
                start_lo, start_hi = cl.pos1_hi, cl.pos1_hi + mu
                end_lo, end_hi = max(cl.pos2_lo - mu, 0), cl.pos2_lo + rl
                start_side, end_side = SR_RIGHT_CLIP, SR_LEFT_CLIP
            else:
                start_lo, start_hi = max(cl.pos1_lo - mu, 0), cl.pos1_lo + DUP_TOL
                end_lo, end_hi = cl.pos2_hi + DUP_TOL, cl.pos2_hi + mu + rl
                start_side, end_side = SR_LEFT_CLIP, SR_RIGHT_CLIP

            sr_at_start = sr_index.nearest(start_side, start_lo, start_hi)
            sr_at_end = sr_index.nearest(end_side, end_lo, end_hi)

            start = sr_at_start[0] if sr_at_start else (start_lo + start_hi) // 2
            end = sr_at_end[0] if sr_at_end else (end_lo + end_hi) // 2
            if end - start < config.min_size or end - start > config.max_junction_size:
                continue
            precise = sr_at_start is not None and sr_at_end is not None
            junctions.append(
                Junction(
                    svtype=svtype,
                    start=start,
                    end=end,
                    cipos=(0, 0) if sr_at_start else (start_lo - start, start_hi - start),
                    ciend=(0, 0) if sr_at_end else (end_lo - end, end_hi - end),
                    pe=cl.n,
                    sr_start=sr_at_start[1] if sr_at_start else 0,
                    sr_end=sr_at_end[1] if sr_at_end else 0,
                    precise=precise,
                )
            )

    junctions.sort(key=lambda j: (j.start, j.end))
    logger.debug("junctions: %d (from %d SR pileups)", len(junctions), len(sr_bps["pos"]))
    return junctions
