"""Brute-force reference of the store's reference-allele tracks and all-MAPQ depth
(schema 0.8: ``<contig>/ref/span``, ``<contig>/ref/gap``, ``<contig>/depth_allmq``;
docs/design/store-0.8-reference-reads-and-depth.md, sections 2.2 A1 and 3.2).

Slow and written to be read: every record of the contig through pysam, every grid point
tested on its own against the definition below. The scan engines (Python and Cython)
must give the same arrays bit for bit (tests/test_ref_tracks.py,
tests/test_scan_engines.py). Nothing here is shared with ``svengers.extract.scan``.

Definitions (``config``: ExtractConfig; ``insert``: the insert model of the scan):

- **counted read**: a mapped record that is not secondary, supplementary, duplicate or
  QC-fail, with MAPQ >= ``min_mapq_evidence`` and a CIGAR.
- **recorded feature** of a counted read: what the scan writes to ``sr/``, ``cig/`` or
  ``cig_ins/`` for it. A first (last) CIGAR operation that is a soft clip of
  >= ``min_clip_len`` bases whose mean base quality is >= ``min_clip_baseq`` (40 when
  the record has no qualities); on CIGARs of 3+ operations, a merged deletion run of
  >= ``min_cigar_sv`` bases (D operations starting at most ``cigar_merge_gap`` reference
  bases after the run's end are summed into it), or an insertion operation of
  >= ``min_cigar_ins`` bases.
- **aligned blocks** of a read: reference intervals [start, end) from an aligned base
  (M, =, X) to an aligned base; a D or N operation of >= ``min_cigar_sv`` bases or an I
  operation of >= ``min_cigar_ins`` bases ends the block (shorter ones stay inside it;
  S, H, P, B are ignored).
- ``ref/span`` uint8 ``[ceil(L / ref_span_stride)]``: at g = ``ref_span_stride * j``,
  the number of counted reads without a recorded feature with a block
  [start, end) such that start <= g - k and g + k <= end - 1 (k = ``ref_span_anchor``:
  the 2k + 1 bases centred on g are aligned), saturating at 255.
- ``ref/gap`` uint8 ``[ceil(L / ref_gap_stride)]``: at g = ``ref_gap_stride * j``, the
  number of pairs whose leftmost read is a counted read without a recorded feature,
  paired, mate mapped on the same contig, forward with a reverse mate, at a position
  <= the mate's, with ``|TLEN - mu| <= ref_gap_z * sigma``, whose mate passes the mate
  test, and whose gap [read end, mate start) contains g (read end: position plus the
  reference length of the CIGAR, M D N = X); saturating at 255.
  Mate test, ``ref_gap_mate_rule``:
  * ``"span"`` (tags not read): the mate is left out when its aligned span
    ``pos + TLEN - mate_pos`` is <= ``read_length - min_clip_len`` (read_length: the
    insert model's median), i.e. when it lost a clip of min_clip_len bases or more;
  * ``"mc"`` (extract.aux_evidence): the mate is left out when its ``MQ`` tag (255
    without one) is below ``min_mapq_evidence``, or when its ``MC`` tag (type Z, a
    CIGAR string of 1-9 digit lengths and operations among MIDNSHP=X) has a feature by
    the rules above (clip base quality not known: not tested); without a usable ``MC``
    tag the ``"span"`` rule applies.
- ``depth_allmq`` float32: read starts per bin of the reads that are mapped, not
  secondary, supplementary, duplicate or QC-fail, at any MAPQ: bins of ``bin_size``
  on the CRAM path (``count_depth``), of ``fast_bin_size`` on the fast path.
"""

from __future__ import annotations

import numpy as np
import pysam

UNMAPPED, SECONDARY, QCFAIL, DUP, SUPPLEMENTARY = 0x4, 0x100, 0x200, 0x400, 0x800
PAIRED, MATE_UNMAPPED, REVERSE, MATE_REVERSE = 0x1, 0x8, 0x10, 0x20
NOT_PRIMARY = UNMAPPED | SECONDARY | QCFAIL | DUP | SUPPLEMENTARY

M, INS, D, N, S, H, P, EQ, X, B = range(10)
REF_OPS = (M, D, N, EQ, X)
ALIGNED_OPS = (M, EQ, X)


def mean_clip_quality(rec: pysam.AlignedSegment, start: int, stop: int) -> float:
    quals = rec.query_qualities
    if quals is None:
        return 40.0
    q = list(quals)[start:stop]
    return sum(q) / max(len(q), 1)


def deletion_runs(cigar: list[tuple[int, int]], merge_gap: int) -> list[int]:
    """Lengths of the merged D runs: a D starting at most merge_gap reference bases after
    the end of the previous D joins its run."""
    runs: list[int] = []
    ref = 0
    last_end = None
    for op, n in cigar:
        if op == D:
            if last_end is not None and ref - last_end <= merge_gap:
                runs[-1] += n
            else:
                runs.append(n)
            last_end = ref + n
        if op in REF_OPS:
            ref += n
    return runs


def cigar_has_feature(cigar: list[tuple[int, int]], config, clip_quality=None) -> bool:
    """Whether the scan records a clip, a deletion run or an insertion for this CIGAR.
    ``clip_quality(side, length)``: mean base quality of the clip (None: not tested)."""
    if not cigar:
        return False
    for side, (op, n) in (("left", cigar[0]), ("right", cigar[-1])):
        if op == S and n >= config.min_clip_len:
            if clip_quality is None or clip_quality(side, n) >= config.min_clip_baseq:
                return True
    if len(cigar) > 2:
        if any(run >= config.min_cigar_sv for run in deletion_runs(cigar, config.cigar_merge_gap)):
            return True
        if any(op == INS and n >= config.min_cigar_ins for op, n in cigar):
            return True
    return False


def read_has_feature(rec: pysam.AlignedSegment, config) -> bool:
    qlen = rec.query_length

    def quality(side: str, n: int) -> float:
        return mean_clip_quality(rec, 0, n) if side == "left" else mean_clip_quality(
            rec, qlen - n, qlen)

    return cigar_has_feature(rec.cigartuples, config, quality)


def aligned_blocks(pos: int, cigar: list[tuple[int, int]], config) -> list[tuple[int, int]]:
    blocks = []
    ref = pos
    start = end = None
    for op, n in cigar:
        breaks = (op in (D, N) and n >= config.min_cigar_sv) or (
            op == INS and n >= config.min_cigar_ins)
        if breaks and start is not None:
            blocks.append((start, end))
            start = end = None
        if op in ALIGNED_OPS:
            if start is None:
                start = ref
            end = ref + n
        if op in REF_OPS:
            ref += n
    if start is not None:
        blocks.append((start, end))
    return blocks


def reference_length(cigar: list[tuple[int, int]]) -> int:
    return sum(n for op, n in cigar if op in REF_OPS)


_CIGAR_OPS = "MIDNSHP=X"


def parse_cigar_string(text: str) -> list[tuple[int, int]] | None:
    """A CIGAR string as (op, length) pairs, or None when it is not one: lengths of 1 to
    9 ASCII digits, operations among MIDNSHP=X, at least one operation."""
    out = []
    digits = ""
    for c in text:
        if c in "0123456789":
            digits += c
            if len(digits) > 9:
                return None
        elif c in _CIGAR_OPS and digits:
            out.append((_CIGAR_OPS.index(c), int(digits)))
            digits = ""
        else:
            return None
    if digits or not out:
        return None
    return out


def mate_left_out(rec: pysam.AlignedSegment, config, read_length: float) -> bool:
    pos, mate_pos, tlen = rec.reference_start, rec.next_reference_start, rec.template_length
    if config.ref_gap_mate_rule == "mc":
        mq = min(int(rec.get_tag("MQ")), 255) if rec.has_tag("MQ") else 255
        if mq < config.min_mapq_evidence:
            return True
        if rec.has_tag("MC"):
            value, value_type = rec.get_tag("MC", with_value_type=True)
            if value_type == "Z":
                cigar = parse_cigar_string(value)
                if cigar is not None:
                    return cigar_has_feature(cigar, config)
    return pos + tlen - mate_pos <= read_length - config.min_clip_len


def ref_tracks(path: str, fasta: str, contig: str, length: int, insert, config,
               count_depth: bool = True) -> dict[str, np.ndarray]:
    """{"span", "gap", "depth_allmq"} of one contig, by the definitions above."""
    s_span, k = config.ref_span_stride, config.ref_span_anchor
    s_gap = config.ref_gap_stride
    span = np.zeros(-(-length // s_span), np.int64)
    gap = np.zeros(-(-length // s_gap), np.int64)
    allmq_bin = config.bin_size if count_depth else config.fast_bin_size
    allmq = np.zeros(-(-length // allmq_bin), np.int64)
    max_dev = config.ref_gap_z * insert.sigma
    with pysam.AlignmentFile(path, "r", reference_filename=fasta) as af:
        tid = af.get_tid(contig)
        for rec in af.fetch(contig):
            if rec.flag & NOT_PRIMARY:
                continue
            allmq[rec.reference_start // allmq_bin] += 1
            if rec.mapping_quality < config.min_mapq_evidence or not rec.cigartuples:
                continue
            if read_has_feature(rec, config):
                continue
            for start, end in aligned_blocks(rec.reference_start, rec.cigartuples, config):
                for j in range(max(0, start // s_span), min(len(span), end // s_span + 1)):
                    g = j * s_span
                    if start <= g - k and g + k <= end - 1:
                        span[j] += 1
            # the pair, from its leftmost (forward) read
            flag = rec.flag
            if not (flag & PAIRED) or flag & MATE_UNMAPPED:
                continue
            if rec.next_reference_id != tid or flag & REVERSE or not (flag & MATE_REVERSE):
                continue
            pos, mate_pos = rec.reference_start, rec.next_reference_start
            if pos > mate_pos or abs(rec.template_length - insert.mu) > max_dev:
                continue
            if mate_left_out(rec, config, insert.read_length):
                continue
            read_end = pos + reference_length(rec.cigartuples)
            for j in range(max(0, read_end // s_gap), min(len(gap), mate_pos // s_gap + 1)):
                if read_end <= j * s_gap < mate_pos:
                    gap[j] += 1
    return {
        "span": np.minimum(span, 255).astype(np.uint8),
        "gap": np.minimum(gap, 255).astype(np.uint8),
        "depth_allmq": allmq.astype(np.float32),
    }
