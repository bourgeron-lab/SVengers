"""Reference-allele counts at a site's breakpoints (store schema 0.8, design A1).

The store holds, per contig, two sampled tracks written by the scan:

- ``ref/span``: at every ``ref_span_stride`` bp, the reads whose aligned block
  covers the grid point by ``ref_span_anchor`` bp on both sides, without a
  recorded clip, deletion or insertion (so an alt read never counts);
- ``ref/gap``: at every ``ref_gap_stride`` bp, the concordant FR pairs whose
  unsequenced gap covers the grid point, both mates without such a feature.

At a breakpoint p the count is the linear interpolation of the track between
the two grid points around p; a site's reference reads (pairs) are the sum at
its two breakpoints. Counting 30 bp off the true breakpoint turns alt reads
into reference ones (design note, appendix B), so each breakpoint is first
moved to this genome's own pileup: the median of the clip positions on the
expected side within ``window`` bp, or of the matching CIGAR deletions, when
at least ``min_reads`` agree (decision D-A6). Without a pileup the site
coordinate is used if the site is precise; otherwise there is no reference
channel for this genome at this site.

Nor where the event is ambiguous along a tandem repeat: when the deleted (or
duplicated) sequence repeats next to itself, the event can slide along the
repeat with the same alt haplotype, and a read of the alt allele that covers a
breakpoint without spanning the whole repeat matches the reference there, so a
point-sampled track counts it as reference. On HG002 (GIAB v5.0q), 39 % of the
deletions under 300 bp slide more than 20 bp; on those the reference channel
told 0/1 from 1/1 no better than chance (0.48-0.57), against 0.72-0.95 on the
others. `Slider.slide` measures the shift on the reference FASTA.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP

REFINE_WINDOW = 100   # bp searched around a breakpoint for this genome's own pileup
REFINE_MIN_READS = 2  # clips (or CIGAR deletions) that must agree


class Slider:
    """How far an event can slide along the reference with the same alt
    haplotype (left plus right shift, bp), read from the FASTA."""

    def __init__(self, fasta: str):
        import pysam

        self._fa = pysam.FastaFile(str(fasta))

    def slide(self, contig: str, start: int, end: int, cap: int) -> int:
        """Left + right shift of [start, end), searched up to `cap` bp each way."""
        lo = max(start - cap, 0)
        try:
            seq = self._fa.fetch(contig, lo, end + cap).upper()
        except (KeyError, ValueError):
            return 0
        a, b = start - lo, end - lo
        left = 0
        while left < cap and a - left - 1 >= 0 and seq[a - left - 1] == seq[b - left - 1]:
            left += 1
        right = 0
        while right < cap and b + right < len(seq) and seq[a + right] == seq[b + right]:
            right += 1
        return left + right


@dataclass
class RefTrack:
    """One contig's sampled reference track."""

    count: np.ndarray   # uint8 per grid point (255 = 255 or more)
    stride: int

    def at(self, p: float) -> float:
        """Linear interpolation at position p (0-based); 0 outside the contig."""
        n = len(self.count)
        if n == 0:
            return 0.0
        x = p / self.stride
        j = int(np.floor(x))
        if j < 0 or j >= n:
            return 0.0
        if j == n - 1:
            return float(self.count[j])
        f = x - j
        return float((1.0 - f) * self.count[j] + f * self.count[j + 1])


@dataclass
class RefCounts:
    reads: float          # reference reads, summed over the two breakpoints
    pairs: float          # reference pairs, idem
    start: int            # breakpoints used (after refinement)
    end: int
    refined: int          # breakpoints moved to this genome's pileup (0-2)


def _pileup(sr_pos: np.ndarray, sr_side: np.ndarray, side: int, cig_at: np.ndarray,
            p: int, window: int, min_reads: int) -> int | None:
    """Median of this genome's clip positions (given side) or CIGAR-deletion
    breakpoints within ``window`` of p, if at least ``min_reads`` agree."""
    best: np.ndarray | None = None
    if len(sr_pos):
        lo = int(np.searchsorted(sr_pos, p - window, side="left"))
        hi = int(np.searchsorted(sr_pos, p + window, side="right"))
        if hi > lo:
            sel = sr_pos[lo:hi][sr_side[lo:hi] == side]
            if len(sel) >= min_reads:
                best = sel
    if len(cig_at):
        near = cig_at[np.abs(cig_at - p) <= window]
        if len(near) >= min_reads and (best is None or len(near) > len(best)):
            best = near
    return None if best is None else int(np.median(best))


def breakpoints(start: int, end: int, svtype: str, precise: bool, junc: dict | None,
                window: int = REFINE_WINDOW, min_reads: int = REFINE_MIN_READS
                ) -> tuple[int, int, int] | None:
    """(start, end, n refined) to count reference reads at, or None when neither
    a pileup nor a precise coordinate places a breakpoint (no reference channel).

    ``junc``: this genome's whole-contig junction arrays (``sr_pos``, ``sr_side``
    sorted by position; ``cig_pos``, ``cig_svlen``). A deletion's left breakpoint
    has reads clipped on their right (and CIGAR deletions starting there), its
    right breakpoint reads clipped on their left (and CIGAR deletions ending
    there); a tandem duplication's junction joins its end to its start, so the
    sides swap and no CIGAR deletion applies.
    """
    s_new = e_new = None
    if junc is not None:
        sr_pos, sr_side = junc["sr_pos"], junc["sr_side"]
        if svtype == "DEL":
            cig_s = junc["cig_pos"]
            cig_e = junc["cig_pos"] + junc["cig_svlen"]
            side_s, side_e = SR_RIGHT_CLIP, SR_LEFT_CLIP
        else:
            cig_s = cig_e = np.empty(0, np.int64)
            side_s, side_e = SR_LEFT_CLIP, SR_RIGHT_CLIP
        s_new = _pileup(sr_pos, sr_side, side_s, cig_s, start, window, min_reads)
        e_new = _pileup(sr_pos, sr_side, side_e, cig_e, end, window, min_reads)
    if not precise and (s_new is None or e_new is None):
        return None
    s = start if s_new is None else s_new
    e = end if e_new is None else e_new
    if e <= s:
        s, e = start, end
    return s, e, int(s_new is not None) + int(e_new is not None)


def ref_counts(span: RefTrack | None, gap: RefTrack | None, start: int, end: int,
               svtype: str, precise: bool, junc: dict | None) -> RefCounts | None:
    """Reference reads and pairs at the site's two breakpoints, or None when the
    store has no reference tracks or no breakpoint can be placed."""
    if span is None:
        return None
    bp = breakpoints(start, end, svtype, precise, junc)
    if bp is None:
        return None
    s, e, n = bp
    reads = span.at(s) + span.at(e)
    pairs = (gap.at(s) + gap.at(e)) if gap is not None else 0.0
    return RefCounts(reads=reads, pairs=pairs, start=s, end=e, refined=n)


def store_tracks(store, contig: str) -> tuple[RefTrack | None, RefTrack | None]:
    """The contig's ref/span and ref/gap tracks of an EvidenceStore (None, None on
    a store without them)."""
    meta = store.ref_tracks_meta()
    if meta is None:
        return None, None
    span, gap = store.ref_span(contig), store.ref_gap(contig)
    return (RefTrack(span["count"], int(meta["ref_span_stride"])) if span is not None else None,
            RefTrack(gap["count"], int(meta["ref_gap_stride"])) if gap is not None else None)


def junction_arrays(sr: dict, cig: dict) -> dict:
    """The arrays `breakpoints` reads, from a store's (or ContigEvidence's) sr/cig
    tables, sorted by position."""
    order = np.argsort(sr["pos"], kind="stable")
    return {
        "sr_pos": np.asarray(sr["pos"], np.int64)[order],
        "sr_side": np.asarray(sr["side"])[order],
        "cig_pos": np.asarray(cig["pos"], np.int64),
        "cig_svlen": np.asarray(cig["svlen"], np.int64),
    }


def annotate(call, span: RefTrack | None, gap: RefTrack | None, junc: dict | None,
             slider: Slider | None, max_slide: int) -> None:
    """Set call.ref_reads / ref_pairs (left NaN when there is no reference channel:
    no tracks, no placeable breakpoint, no FASTA to check the repeat context, or
    an event that slides more than `max_slide` bp along a tandem repeat)."""
    if call.svtype not in ("DEL", "DUP") or slider is None:
        return
    if slider.slide(call.contig, call.start, call.end, max_slide + 1) > max_slide:
        return
    rc = ref_counts(span, gap, call.start, call.end, call.svtype, call.precise, junc)
    if rc is not None:
        call.ref_reads, call.ref_pairs = rc.reads, rc.pairs
