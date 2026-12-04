"""Clips verified across a deletion: does a soft clip counted at a deletion site
continue on the reference on the far side of that deletion?

The cohort genotyper counts every right clip within ±100 bp of a site's start
and every left clip within ±100 bp of its end (cohort/genotyper.py
``_junction_support``). For a genome that carries the deletion, a right clip at
``p`` continues on the reference at ``p + size``, and a left clip at ``p`` is
preceded by the reference ending at ``p - size``. A clip from noise, an adapter,
an insertion or another event does not. Here the ``CLIP_K`` clipped bases nearest
the junction must align there, within ±``CLIP_SLOP`` bp, with at most
``CLIP_MAX_MISMATCH`` mismatches (N never matches).

One genome's verified clips separate its carriers from non-carriers no better
than its clip count. Below 1 kb, though, the fraction of carriers' clips that
verify, pooled over the carriers of a site, separates real sites from artefacts.
HG002, 100 dataset_paper genomes, sites with >= 10 pooled clips:

- verified fraction <= 0.05: HG002 carries 1-4 % as often as the cohort carrier
  fraction predicts;
- verified fraction > 0.4: 77-86 % as often, which is the breakpoint-matching
  loss of real sites;
- AUC 0.90 (50-150 bp) and 0.79 (150-300 bp) at matched frequency, against
  0.81-0.86 for one genome's clips.

`cohort-filter` pools the counts (FILTER UnverifiedJunction). From 1 kb, pairs
and depth carry real sites with no verified clip, so the count is not taken
there.
"""

from __future__ import annotations

import numpy as np

CLIP_K = 25            # clipped bases nearest the junction that must align
CLIP_SLOP = 15         # bp either way of the expected position on the far side
CLIP_MAX_MISMATCH = 2
CLIP_MIN_LEN = 15      # shorter clips are counted but never verified

_CODE = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    _CODE[_b] = _i
    _CODE[_b + 32] = _i   # lower case (soft-masked reference)


def encode(seq: bytes | str | np.ndarray) -> np.ndarray:
    """A, C, G, T as 0-3, anything else 4 (never matches)."""
    if isinstance(seq, str):
        seq = seq.encode()
    if isinstance(seq, (bytes, bytearray)):
        seq = np.frombuffer(seq, dtype=np.uint8)
    return _CODE[seq]


def min_mismatch(ref: np.ndarray, lo: int, hi: int, q: np.ndarray) -> int:
    """Fewest mismatches of ``q`` placed anywhere in ``ref[lo:hi]`` (encoded);
    a large number when the window is shorter than ``q``."""
    lo, hi = max(lo, 0), min(hi, len(ref))
    if hi - lo < len(q) or len(q) == 0:
        return 1 << 30
    w = np.lib.stride_tricks.sliding_window_view(ref[lo:hi], len(q))
    return int(((w != q) | (q == 4)).sum(axis=1).min())


def is_verified(ref: np.ndarray, p: int, right: bool, clip: np.ndarray, size: int) -> bool:
    """Clip at ``p`` (a right clip: the read's aligned part ends at ``p``; a left
    clip: it starts at ``p``) with clipped bases ``clip`` (encoded, read order)
    continues across a deletion of ``size`` bp."""
    if len(clip) < CLIP_MIN_LEN:
        return False
    if right:   # the clip's first bases follow the junction: reference from p + size
        q = clip[:CLIP_K]
        t = p + size
        lo, hi = t - CLIP_SLOP, t + CLIP_SLOP + len(q)
    else:       # the clip's last bases precede the junction: reference up to p - size
        q = clip[-CLIP_K:]
        t = p - size
        if t <= 0:
            return False
        lo, hi = t - CLIP_SLOP - len(q), t + CLIP_SLOP
    return min_mismatch(ref, lo, hi, q) <= CLIP_MAX_MISMATCH


def count_verified(ref: np.ndarray, sr_pos: np.ndarray, sr_side: np.ndarray,
                   offsets: np.ndarray, blob: np.ndarray, start: int, end: int,
                   tol: int, right_side: int) -> int:
    """Verified clips among those the genotyper counts at the deletion
    [start, end): right clips within ±``tol`` of ``start`` and left clips within
    ±``tol`` of ``end``. ``sr_pos`` sorted; clip i is ``blob[offsets[i]:
    offsets[i + 1]]``; ``right_side`` is the store's code of a right clip."""
    size = end - start
    n = 0
    for bp, want_right in ((start, True), (end, False)):
        lo = int(np.searchsorted(sr_pos, bp - tol, side="left"))
        hi = int(np.searchsorted(sr_pos, bp + tol, side="right"))
        for i in range(lo, hi):
            if (int(sr_side[i]) == right_side) != want_right:
                continue
            a, b = int(offsets[i]), int(offsets[i + 1])
            if b - a < CLIP_MIN_LEN:
                continue
            n += is_verified(ref, int(sr_pos[i]), want_right, _CODE[blob[a:b]], size)
    return n


class ContigReference:
    """One contig of the FASTA at a time, encoded (``None`` for a contig the
    FASTA lacks)."""

    def __init__(self, fasta: str):
        import pysam

        self._fa = pysam.FastaFile(str(fasta))
        self._contig: str | None = None
        self._seq: np.ndarray | None = None

    def get(self, contig: str) -> np.ndarray | None:
        if contig != self._contig:
            self._contig = contig
            self._seq = (encode(self._fa.fetch(contig)) if contig in self._fa.references
                         else None)
        return self._seq
