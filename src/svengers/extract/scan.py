"""Single-pass CRAM evidence extraction (the self-contained path).

One coordinate-sorted sweep per contig (contigs run in parallel processes)
collecting, per record and with minimal Python work:

- binned depth: read-start counts per bin (MAPQ >= min_mapq_depth, primary,
  non-duplicate) — scale-free, the GC/ratio normalization downstream is
  invariant to counting reads vs coverage;
- discordant pairs: orientation class DEL/DUP/INV/INTER (recorded once, from
  the leftmost read of the pair), with the strands of both reads (``strand``
  bit 0: the recorded read is reverse, bit 1: its mate is reverse; it tells
  the ++ from the -- pairs PE_INV lumps together, and orients PE_INTER pairs);
- split reads: soft-clip positions >= min_clip_len with decent clip base
  quality;
- with extract.aux_evidence only (aux tags decoded, see _REQUIRED_FIELDS):
  the mate's MAPQ of each discordant pair (MQ tag, pe/mate_mapq) and, for a
  primary read with an SA tag and a soft clip >= min_clip_len, the first
  supplementary alignment of its SA (sa/);
- one-end-anchored reads: a mapped read whose mate is unmapped (position,
  strand, MAPQ), under the same filters as the discordant pairs: primary
  (neither secondary nor supplementary), not duplicate, not QC-fail, MAPQ >=
  min_mapq_evidence. The mate's sequence is not decoded or kept;
- CIGAR deletions: D operations >= min_cigar_sv bp in primary alignments —
  the dominant (often only) evidence for 50-300 bp deletions, which bwa
  aligns THROUGH rather than clipping (raw-candidate recall for that size
  class was 29% before this channel existed). Each merged run also keeps its
  reference end and its net length (D minus the I inside the run);
- CIGAR insertions: I operations >= min_cigar_ins bp, with their bases;
- reference-allele tracks (schema 0.8, ref/): per grid point, the reads at
  MAPQ >= min_mapq_evidence without a recorded clip, deletion or insertion
  whose aligned block spans the point (ref/span), and the concordant FR pairs
  without a junction feature on either mate whose unsequenced gap covers it
  (ref/gap); definitions in _scan_records_py and in the README (store layout);
- all-MAPQ depth (depth_allmq): read starts per bin at every MAPQ, in the
  depth's bins on the CRAM path, in fast_bin_size bins on the fast path (the
  fallback when no all-MAPQ bedgraph is given).

The insert-size model is fit beforehand on proper pairs sampled across the genome.
"""

from __future__ import annotations

import logging
from array import array
from dataclasses import dataclass, field
from multiprocessing import get_context

import numpy as np
import pysam

from ..config import SCAN_ENGINES, ExtractConfig
from . import cscan
from .store import (
    PE_DEL,
    PE_DUP,
    PE_INTER,
    PE_INV,
    SR_LEFT_CLIP,
    SR_RIGHT_CLIP,
    EvidenceStoreWriter,
    InsertModel,
    PackedSeqs,
)

logger = logging.getLogger(__name__)

# SAM flags
_PAIRED = 0x1
_UNMAPPED = 0x4
_MATE_UNMAPPED = 0x8
_REVERSE = 0x10
_MATE_REVERSE = 0x20
_SECONDARY = 0x100
_QCFAIL = 0x200
_DUP = 0x400
_SUPPLEMENTARY = 0x800

_PROPER_PAIR = 0x2

_SKIP_ALWAYS = _UNMAPPED | _SECONDARY | _QCFAIL | _DUP

# CRAM decoding: only the fields the scan reads (htslib sam_fields): FLAG,
# RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ (clip sequences, query
# length) and QUAL (clip base quality). Read names are never decoded, nor
# MD/NM regenerated from the reference. Aux tags (SAM_AUX, 0x800) only with
# extract.aux_evidence: htslib decodes all of them or none, and on a bwa-mem2
# + samblaster CRAM (AS XS MC MQ RG, XA/SA on some reads) they cost +20% of
# the decoding and +12% of this scan, for the MQ of the discordant pairs
# (0.3% of the reads) and the SA of the clipped ones (0.2%). Ignored on BAM.
_REQUIRED_FIELDS = (
    0x002 | 0x004 | 0x008 | 0x010 | 0x020 | 0x040 | 0x080 | 0x100 | 0x200 | 0x400
)
_SAM_AUX = 0x800


def _cram_options(aux: bool = False) -> list[bytes]:
    fields = _REQUIRED_FIELDS | (_SAM_AUX if aux else 0)
    return [b"decode_md=0", f"required_fields={fields:#x}".encode()]


def _open_reads(path: str, fasta: str, aux: bool = False) -> pysam.AlignmentFile:
    """mode "r" auto-detects BAM vs CRAM; reference_filename and the CRAM
    decoding options are ignored for BAM."""
    return pysam.AlignmentFile(
        path, "r", reference_filename=fasta, format_options=_cram_options(aux)
    )


def _mate_mapq(rec) -> int:
    """The mate's MAPQ from the MQ tag (samblaster --addMateTags, Picard,
    GATK), 255 when absent (255 is also SAM's "unavailable")."""
    return min(int(rec.get_tag("MQ")), 255) if rec.has_tag("MQ") else 255


_CIGAR_OPS = "MIDNSHP=X"


def _cigar_string_feature(text: str, min_clip, min_cigar, merge_gap, min_ins) -> int:
    """Whether a CIGAR string (the MC tag: the mate's CIGAR) has what the scan records
    as a junction feature: a first or last soft clip >= min_clip (its base quality is
    not known), and on 3+ operations a merged D run >= min_cigar or an I >= min_ins.
    1 or 0; -1 when the string is not a CIGAR (lengths of 1 to 9 ASCII digits, each
    followed by one of MIDNSHP=X; at least one operation)."""
    ops: list[int] = []
    lens: list[int] = []
    digits = 0
    n = 0
    for c in text:
        if "0" <= c <= "9":
            digits += 1
            if digits > 9:
                return -1
            n = n * 10 + (ord(c) - 48)
        else:
            op = _CIGAR_OPS.find(c)
            if op < 0 or digits == 0:
                return -1
            ops.append(op)
            lens.append(n)
            digits = 0
            n = 0
    if digits or not ops:
        return -1
    if (ops[0] == 4 and lens[0] >= min_clip) or (ops[-1] == 4 and lens[-1] >= min_clip):
        return 1
    if len(ops) > 2:
        ref_cursor = 0
        run_len, run_end = 0, -1        # the merged D run of the scan's CIGAR walk
        for op, oplen in zip(ops, lens, strict=True):
            if op == 2:
                if run_end >= 0 and ref_cursor - run_end <= merge_gap:
                    run_len += oplen
                else:
                    run_len = oplen
                if run_len >= min_cigar:
                    return 1
                ref_cursor += oplen
                run_end = ref_cursor
            elif op == 1:
                if oplen >= min_ins:
                    return 1
            elif op in (0, 3, 7, 8):
                ref_cursor += oplen
    return 0


def _mate_cigar_feature(rec, p: ScanParams) -> int:
    """_cigar_string_feature of the record's MC tag (type Z): 1 the mate carries a
    junction feature, 0 it does not, -1 no usable MC tag (absent, another type, not a
    CIGAR string)."""
    if not rec.has_tag("MC"):
        return -1
    value, value_type = rec.get_tag("MC", with_value_type=True)
    if value_type != "Z":
        return -1
    return _cigar_string_feature(value, p.min_clip, p.min_cigar, p.merge_gap, p.min_ins)


def _first_sa(sa: str, tids: dict[str, int]) -> tuple[int, int, int, int]:
    """(contig index, 0-based pos, strand, MAPQ) of the first alignment of
    an SA tag (``rname,pos,strand,CIGAR,mapQ,NM;...``, pos 1-based); contig
    index -1 for a name the header lacks, strand 1 for '-'."""
    rname, pos, strand, _cigar, mapq = sa.split(";", 1)[0].split(",")[:5]
    return tids.get(rname, -1), int(pos) - 1, int(strand == "-"), min(int(mapq), 255)


@dataclass
class ContigEvidence:
    contig: str
    depth: np.ndarray                     # float32 read-start counts per bin
    pe: dict[str, np.ndarray] = field(default_factory=dict)
    sr: dict[str, np.ndarray] = field(default_factory=dict)
    # clip sequences, aligned with sr rows (PackedSeqs from the scan)
    sr_seq: list[bytes] | PackedSeqs = field(default_factory=list)
    cig: dict[str, np.ndarray] = field(default_factory=dict)  # large CIGAR deletions
    # schema 0.8 groups; None = not collected (a re-call from an older store;
    # sa without extract.aux_evidence)
    oea: dict[str, np.ndarray] | None = None   # one-end-anchored reads
    cig_ins: dict[str, np.ndarray] | None = None   # large CIGAR insertions
    cig_ins_seq: PackedSeqs | None = None          # their inserted bases
    sa: dict[str, np.ndarray] | None = None        # first SA of clipped reads (aux only)
    ins: dict[str, np.ndarray] = field(default_factory=dict)  # binned insert-size track
    # schema 0.8 tracks; None = not collected (a re-call from an older store)
    ref: dict[str, np.ndarray] | None = None   # {"span", "gap"}: uint8 reference tracks
    depth_allmq: np.ndarray | None = None      # float32 all-MAPQ read starts per bin
    n_reads: int = 0


def _fit_windows(contigs: dict[str, int], n: int) -> list[tuple[str, int, int]]:
    """``n`` windows evenly spaced along the contigs laid end to end: (contig, start, end),
    each from its sample point to the next one or its contig's end."""
    names = list(contigs)
    offsets = np.cumsum([0, *(contigs[c] for c in names)])
    total = int(offsets[-1])
    points = [i * total // n for i in range(n)]
    windows = []
    for k, g in enumerate(points):
        ci = int(np.searchsorted(offsets, g, side="right")) - 1
        nxt = points[k + 1] if k + 1 < n else total
        end = min(int(offsets[ci + 1]), nxt) - int(offsets[ci])
        start = g - int(offsets[ci])
        if end > start:
            windows.append((names[ci], start, end))
    return windows


def fit_insert_model(
    cram: str, fasta: str, contigs: dict[str, int], config: ExtractConfig
) -> InsertModel:
    """Robust insert-size model (median/MAD) from proper pairs (their leftmost read),
    sampled across the genome: ``insert_fit_windows`` windows evenly spaced over the
    contigs, up to ``insert_fit_pairs / insert_fit_windows`` pairs from each (the first
    pairs of a BAM, the start of chr1, are a GC-rich telomeric arm)."""
    sizes: list[int] = []
    read_lengths: list[int] = []
    n_windows = max(int(config.insert_fit_windows), 1)
    quota = -(-config.insert_fit_pairs // n_windows)
    windows = _fit_windows(contigs, n_windows)
    used = 0
    with _open_reads(cram, fasta) as af:
        for contig, start, end in windows:
            n = 0
            for rec in af.fetch(contig, start, end):
                if rec.reference_start < start:
                    continue   # counted in the window before
                flag = rec.flag
                if flag & (_SKIP_ALWAYS | _SUPPLEMENTARY):
                    continue
                if not (flag & _PAIRED) or not (flag & _PROPER_PAIR):
                    continue
                tlen = rec.template_length
                if 0 < tlen < 100_000:
                    sizes.append(tlen)
                    if len(read_lengths) < 100_000:
                        read_lengths.append(rec.query_length)
                    n += 1
                    if n >= quota:
                        break
            used += n > 0
    if len(sizes) < 10_000:
        raise ValueError(f"{cram}: only {len(sizes)} proper pairs for the insert model")
    arr = np.asarray(sizes)
    mu = float(np.median(arr))
    sigma = float(np.median(np.abs(arr - mu)) * 1.4826)
    read_length = float(np.median(read_lengths)) if read_lengths else 150.0
    logger.info(
        "Insert model: mu=%.1f sigma=%.1f readlen=%.0f (n=%d, %d of %d windows)",
        mu, sigma, read_length, len(arr), used, len(windows),
    )
    return InsertModel(mu=mu, sigma=sigma, n_pairs=len(arr), read_length=read_length)


def _mean_clip_qual(qualities, start: int, end: int) -> float:
    if qualities is None:
        return 40.0  # no base qualities stored: do not penalize
    q = qualities[start:end]
    return float(sum(q) / max(len(q), 1))


# Two per-record loops (SCAN_ENGINES, ``extract.scan_engine``) fill the same buffers:
# "cython", the compiled loop of _cscan.scan_records (the default), and "python",
# _scan_records_py below, the reference it is tested against bit for bit
# (tests/test_scan_engines.py).

# the Python loop bins its read starts and template midpoints once per this many
# (module constants so that the tests can flush often)
_DEPTH_FLUSH = 1_000_000
_INSERT_FLUSH = 2_000_000


@dataclass(frozen=True)
class ScanParams:
    """What the per-record loop of either engine reads, set once per contig."""

    tid: int                    # the contig's index in the header
    count_depth: bool
    bin_size: int               # depth bins (read starts)
    n_bins: int
    ins_bin: int                # insert-size track bins
    n_ins_bins: int
    min_mapq_depth: int         # 1 << 30 without count_depth: no read is counted
    min_mapq_ev: int
    min_clip: int
    min_clip_q: float
    max_span: int
    max_insert: float           # discordant threshold of the insert model
    min_ins: int
    min_cigar: int
    merge_gap: int
    aux: bool
    # all-MAPQ read starts (depth_allmq) in bins of allmq_bin; none without count_allmq
    count_allmq: bool
    allmq_bin: int
    n_allmq_bins: int
    # reference-allele tracks: grid strides and lengths, the anchor of ref/span
    span_stride: int
    span_anchor: int
    n_span: int
    gap_stride: int
    n_gap: int
    gap_mu: float               # ref/gap: pairs with |TLEN - gap_mu| <= gap_max_dev
    gap_max_dev: float
    mate_rule_mc: bool          # the mate's MC and MQ tags (else its aligned span)
    mate_min_span: float        # span rule: a mate aligned on <= this many bases is clipped
    # store codes, so that the compiled loop writes the store's own values
    pe_del: int = PE_DEL
    pe_dup: int = PE_DUP
    pe_inv: int = PE_INV
    pe_inter: int = PE_INTER
    sr_left: int = SR_LEFT_CLIP
    sr_right: int = SR_RIGHT_CLIP


class ScanBuffers:
    """The typed arrays both engines append to, one per output column.

    Typed arrays, not lists: 1-4 bytes per value instead of a pointer and an
    int object (a junction-dense contig has tens of millions of clips); the
    clip and insertion sequences go to one byte blob with offsets (PackedSeqs).
    """

    def __init__(self) -> None:
        self.pe_pos1 = array("I")
        self.pe_pos2 = array("I")
        self.pe_mate_tid = array("i")
        self.pe_orient = array("B")
        self.pe_mapq = array("B")
        self.pe_strand = array("B")      # bit 0: this read reverse, bit 1: mate reverse
        self.pe_mate_mapq = array("B")   # MQ tag, 255 = absent (aux only)
        self.sa_pos = array("I")         # junction position of the clip, as sr/pos
        self.sa_side = array("B")
        self.sa_tid = array("i")
        self.sa_apos = array("I")
        self.sa_strand = array("B")
        self.sa_mapq = array("B")
        self.oea_pos = array("I")
        self.oea_strand = array("B")     # 1 = the mapped read is reverse
        self.oea_mapq = array("B")
        self.sr_pos = array("I")
        self.sr_side = array("B")
        self.sr_mapq = array("B")
        self.sr_cliplen = array("H")
        self.sr_blob = bytearray()
        self.sr_end = array("Q", [0])    # sequence i is sr_blob[sr_end[i]:sr_end[i + 1]]
        self.cig_pos = array("I")
        self.cig_len = array("I")
        self.cig_end = array("I")        # reference end of the merged D run
        self.cig_net = array("i")        # sum of D minus sum of I inside the run
        self.ins_pos = array("I")        # CIGAR insertions >= min_cigar_ins
        self.ins_len = array("I")
        self.ins_blob = bytearray()
        self.ins_end = array("Q", [0])   # inserted bases i: ins_blob[ins_end[i]:ins_end[i + 1]]


def scan_contig(
    cram: str,
    fasta: str,
    contig: str,
    contig_length: int,
    insert: InsertModel,
    config: ExtractConfig,
    count_depth: bool = True,
    engine: str | None = None,
    count_allmq: bool = True,
) -> ContigEvidence:
    """One contig's evidence. ``count_depth=False`` (depth from a bedgraph):
    the read-start depth is not counted and ``depth`` comes back empty.
    ``count_allmq``: the all-MAPQ read starts (``depth_allmq``), in the depth's
    bins (``bin_size``) with ``count_depth``, else in ``fast_bin_size`` bins (the
    fast path's fallback); None without.
    ``engine``: "cython" or "python" (SCAN_ENGINES), default
    ``config.scan_engine``; both give the same evidence, bit for bit."""
    engine = config.scan_engine if engine is None else engine
    if engine not in SCAN_ENGINES:
        raise ValueError(f"extract.scan_engine must be one of {SCAN_ENGINES}, not {engine!r}")
    bin_size = config.bin_size
    n_bins = -(-contig_length // bin_size)
    # read starts per bin: the same counts as one float32 += 1 per read
    depth_n = np.zeros(n_bins if count_depth else 0, dtype=np.int64)
    # local insert-size track: mean template length of spanning proper pairs
    # per small bin — the collective shift detects sub-insert deletions that
    # leave no clean junction (VNTR contractions)
    ins_bin = config.insert_bin_size
    n_ins_bins = -(-contig_length // ins_bin)
    ins_sum = np.zeros(n_ins_bins, dtype=np.float64)
    ins_n = np.zeros(n_ins_bins, dtype=np.uint32)
    aux = config.aux_evidence
    buf = ScanBuffers()
    # all-MAPQ read starts per bin
    allmq_bin = config.bin_size if count_depth else config.fast_bin_size
    allmq_n = np.zeros(-(-contig_length // allmq_bin) if count_allmq else 0, dtype=np.int64)
    # reference tracks as difference arrays on their grids: a read (pair) adds 1 at the
    # first grid index it covers and -1 after the last; the cumulative sum is the count
    n_span = -(-contig_length // config.ref_span_stride)
    n_gap = -(-contig_length // config.ref_gap_stride)
    span_diff = np.zeros(n_span + 1, dtype=np.int32)
    gap_diff = np.zeros(n_gap + 1, dtype=np.int32)
    mate_rule_mc = config.ref_gap_mate_rule == "mc"
    if mate_rule_mc and not aux:   # (ExtractConfig refuses it already)
        raise ValueError('ref_gap_mate_rule = "mc" needs extract.aux_evidence')

    with _open_reads(cram, fasta, aux) as af:
        params = ScanParams(
            tid=af.get_tid(contig),
            count_depth=count_depth,
            bin_size=bin_size,
            n_bins=len(depth_n),
            ins_bin=ins_bin,
            n_ins_bins=n_ins_bins,
            # a read below this MAPQ is not counted in the depth
            min_mapq_depth=config.min_mapq_depth if count_depth else 1 << 30,
            min_mapq_ev=config.min_mapq_evidence,
            min_clip=config.min_clip_len,
            min_clip_q=config.min_clip_baseq,
            max_span=config.max_discordant_insert,
            max_insert=insert.discordant_threshold(config.insert_z_discordant),
            min_ins=config.min_cigar_ins,
            min_cigar=config.min_cigar_sv,
            merge_gap=config.cigar_merge_gap,
            aux=aux,
            count_allmq=count_allmq,
            allmq_bin=allmq_bin,
            n_allmq_bins=len(allmq_n),
            span_stride=config.ref_span_stride,
            span_anchor=config.ref_span_anchor,
            n_span=n_span,
            gap_stride=config.ref_gap_stride,
            n_gap=n_gap,
            gap_mu=float(insert.mu),
            gap_max_dev=float(config.ref_gap_z * insert.sigma),
            mate_rule_mc=mate_rule_mc,
            # a mate whose clip is >= min_clip_len is aligned on <= this many bases
            mate_min_span=float(insert.read_length - config.min_clip_len),
        )
        tids = {name: i for i, name in enumerate(af.references)}
        if engine == "cython":
            n_reads = cscan.scan_records(
                af, contig, params, buf, tids, depth_n, ins_sum, ins_n,
                allmq_n, span_diff, gap_diff, _mate_mapq, _first_sa, _mate_cigar_feature,
            )
        else:
            n_reads = _scan_records_py(af, contig, params, buf, tids, depth_n, ins_sum, ins_n,
                                       allmq_n, span_diff, gap_diff)
    ref = {"span": _saturated(span_diff), "gap": _saturated(gap_diff)}
    depth_allmq = allmq_n.astype(np.float32) if count_allmq else None

    b = buf
    pe = {
        "pos1": _np(b.pe_pos1, np.uint32),
        "pos2": _np(b.pe_pos2, np.uint32),
        "mate_tid": _np(b.pe_mate_tid, np.int32),
        "orient": _np(b.pe_orient, np.uint8),
        "mapq": _np(b.pe_mapq, np.uint8),
        "strand": _np(b.pe_strand, np.uint8),
    }
    sa = None
    if aux:
        pe["mate_mapq"] = _np(b.pe_mate_mapq, np.uint8)
        sa = {
            "pos": _np(b.sa_pos, np.uint32),
            "side": _np(b.sa_side, np.uint8),
            "sa_tid": _np(b.sa_tid, np.int32),
            "sa_pos": _np(b.sa_apos, np.uint32),
            "sa_strand": _np(b.sa_strand, np.uint8),
            "sa_mapq": _np(b.sa_mapq, np.uint8),
        }
    return ContigEvidence(
        contig=contig,
        depth=depth_n.astype(np.float32),
        pe=pe,
        sa=sa,
        sr={
            "pos": _np(b.sr_pos, np.uint32),
            "side": _np(b.sr_side, np.uint8),
            "mapq": _np(b.sr_mapq, np.uint8),
            "cliplen": _np(b.sr_cliplen, np.uint16),
        },
        sr_seq=PackedSeqs(_np(b.sr_end, np.uint64), np.frombuffer(b.sr_blob, dtype=np.uint8)),
        cig={
            "pos": _np(b.cig_pos, np.uint32),
            "svlen": _np(b.cig_len, np.uint32),
            "end": _np(b.cig_end, np.uint32),
            "net": _np(b.cig_net, np.int32),
        },
        ins={"sum": ins_sum.astype(np.float32), "n": ins_n},
        cig_ins={"pos": _np(b.ins_pos, np.uint32), "len": _np(b.ins_len, np.uint32)},
        cig_ins_seq=PackedSeqs(
            _np(b.ins_end, np.uint64), np.frombuffer(b.ins_blob, dtype=np.uint8)
        ),
        oea={
            "pos": _np(b.oea_pos, np.uint32),
            "strand": _np(b.oea_strand, np.uint8),
            "mapq": _np(b.oea_mapq, np.uint8),
        },
        ref=ref,
        depth_allmq=depth_allmq,
        n_reads=n_reads,
    )


def _saturated(diff: np.ndarray) -> np.ndarray:
    """A grid track from its difference array (one more element than the grid): the
    counts, saturating at 255, as uint8."""
    return np.minimum(np.cumsum(diff[:-1], dtype=np.int64), 255).astype(np.uint8)


def _scan_records_py(
    af: pysam.AlignmentFile,
    contig: str,
    p: ScanParams,
    b: ScanBuffers,
    tids: dict[str, int],
    depth_n: np.ndarray,
    ins_sum: np.ndarray,
    ins_n: np.ndarray,
    allmq_n: np.ndarray,
    span_diff: np.ndarray,
    gap_diff: np.ndarray,
) -> int:
    """The per-record loop in Python (``extract.scan_engine = "python"``): the
    reference of the compiled loop (_cscan.scan_records), which must fill the
    same buffers, depth, all-MAPQ depth (``allmq_n``), insert track and
    reference-track difference arrays (``span_diff``, ``gap_diff``) bit for bit.
    Returns ``n_reads``.

    Reference tracks (schema 0.8; tests/ref_tracks_bruteforce.py is their
    brute-force definition). A read counts when it passes the evidence filters
    (primary, MAPQ >= min_mapq_evidence), has a CIGAR, and gave no row to sr/,
    cig/ or cig_ins/ (no recorded feature). Its aligned blocks run from an aligned
    base (M = X) to an aligned base, across D and N operations < min_cigar_sv and
    I operations < min_cigar_ins (longer ones end the block). ref/span at grid
    point g = span_stride * j: the reads with a block [start, end) such that
    start <= g - span_anchor and g + span_anchor <= end - 1. ref/gap at
    g = gap_stride * j: the pairs counted at their leftmost read (a counted read,
    forward, mate reverse on the same contig at a position >= its own, |TLEN - mu|
    <= gap_max_dev) whose mate passes the mate test, with g in [read end, mate
    start) (read end: position + reference length of the CIGAR). Mate test:
    mate_rule_mc, its MQ (255 without the tag) >= min_mapq_evidence and its MC
    CIGAR without a feature (_cigar_string_feature); otherwise, or without a usable
    MC tag, its aligned span pos + TLEN - mate_pos > mate_min_span."""
    tid = p.tid
    bin_size = p.bin_size
    n_bins = p.n_bins
    # read starts per bin, counted in buffers (an int per read, binned once
    # per million): the same counts as one float32 += 1 per read
    buf_start: list[int] = []
    count_allmq = p.count_allmq
    allmq_bin = p.allmq_bin
    n_allmq_bins = p.n_allmq_bins
    buf_allmq: list[int] = []
    # first and past-the-last grid indices of each counted read block / pair gap
    buf_span_lo: list[int] = []
    buf_span_hi: list[int] = []
    buf_gap_lo: list[int] = []
    buf_gap_hi: list[int] = []
    span_stride = p.span_stride
    span_anchor = p.span_anchor
    span_min_block = 2 * span_anchor + 1    # a shorter block spans no grid point
    n_span = p.n_span
    gap_stride = p.gap_stride
    n_gap = p.n_gap
    gap_mu = p.gap_mu
    gap_max_dev = p.gap_max_dev
    mate_rule_mc = p.mate_rule_mc
    mate_min_span = p.mate_min_span

    max_insert = p.max_insert
    min_mapq_ev = p.min_mapq_ev
    min_mapq_depth = p.min_mapq_depth
    min_clip = p.min_clip
    min_clip_q = p.min_clip_q
    max_span = p.max_span
    aux = p.aux

    pe_pos1 = b.pe_pos1
    pe_pos2 = b.pe_pos2
    pe_mate_tid = b.pe_mate_tid
    pe_orient = b.pe_orient
    pe_mapq = b.pe_mapq
    pe_strand = b.pe_strand
    pe_mate_mapq = b.pe_mate_mapq
    sa_pos = b.sa_pos
    sa_side = b.sa_side
    sa_tid = b.sa_tid
    sa_apos = b.sa_apos
    sa_strand = b.sa_strand
    sa_mapq = b.sa_mapq
    oea_pos = b.oea_pos
    oea_strand = b.oea_strand
    oea_mapq = b.oea_mapq
    sr_pos = b.sr_pos
    sr_side = b.sr_side
    sr_mapq = b.sr_mapq
    sr_cliplen = b.sr_cliplen
    sr_blob = b.sr_blob
    sr_end = b.sr_end
    cig_pos = b.cig_pos
    cig_len = b.cig_len
    cig_end = b.cig_end
    cig_net = b.cig_net
    ins_pos = b.ins_pos
    ins_len = b.ins_len
    ins_blob = b.ins_blob
    ins_end = b.ins_end
    min_ins = p.min_ins
    min_cigar = p.min_cigar
    merge_gap = p.merge_gap

    ins_bin = p.ins_bin
    buf_mid: list[int] = []
    buf_tlen: list[int] = []

    def _flush_insert_buffer() -> None:
        if buf_mid:
            bins = np.asarray(buf_mid, np.int64) // ins_bin
            np.add.at(ins_sum, bins, np.asarray(buf_tlen, np.float64))
            np.add.at(ins_n, bins, 1)
            buf_mid.clear()
            buf_tlen.clear()

    def _flush_depth_buffer() -> None:
        if buf_start:
            depth_n[:] += np.bincount(
                np.asarray(buf_start, np.int64) // bin_size, minlength=n_bins
            )
            buf_start.clear()

    def _flush_allmq_buffer() -> None:
        if buf_allmq:
            allmq_n[:] += np.bincount(
                np.asarray(buf_allmq, np.int64) // allmq_bin, minlength=n_allmq_bins
            )
            buf_allmq.clear()

    def _flush_grid_buffers() -> None:
        for diff, lo, hi, n in ((span_diff, buf_span_lo, buf_span_hi, n_span),
                                (gap_diff, buf_gap_lo, buf_gap_hi, n_gap)):
            if lo:
                diff += np.bincount(np.asarray(lo, np.int64), minlength=n + 1).astype(np.int32)
                diff -= np.bincount(np.asarray(hi, np.int64), minlength=n + 1).astype(np.int32)
                lo.clear()
                hi.clear()

    # flag tests below: what is left after the always-skipped flags
    paired_mate_mapped = _PAIRED | _MATE_UNMAPPED
    proper = _PAIRED | _PROPER_PAIR
    sr_left, sr_right = p.sr_left, p.sr_right

    n_reads = 0
    for rec in af.fetch(contig):
        flag = rec.flag
        if flag & _SKIP_ALWAYS:
            continue
        n_reads += 1
        if flag & _SUPPLEMENTARY:
            continue  # counted, no depth/clip/insert/pair evidence
        mapq = rec.mapping_quality
        pos = rec.reference_start

        # ---- depth (primary only)
        if mapq >= min_mapq_depth:
            buf_start.append(pos)
            if len(buf_start) >= _DEPTH_FLUSH:
                _flush_depth_buffer()
        if count_allmq:
            buf_allmq.append(pos)
            if len(buf_allmq) >= _DEPTH_FLUSH:
                _flush_allmq_buffer()

        if mapq < min_mapq_ev:
            continue

        # ---- split reads: soft clips on primary alignments. The CIGAR
        # string is cheaper than its tuples: most reads have no soft clip,
        # deletion or insertion, and give nothing here
        featured = False    # a row written to sr/, cig/ or cig_ins/ for this read
        cigar = None
        cs = rec.cigarstring
        if cs and ("S" in cs or "D" in cs or "I" in cs):
            cigar = rec.cigartuples
            op0, len0 = cigar[0]
            if op0 == 4 and len0 >= min_clip:  # leading soft clip
                if _mean_clip_qual(rec.query_qualities, 0, len0) >= min_clip_q:
                    featured = True
                    sr_pos.append(pos)
                    sr_side.append(sr_left)
                    sr_mapq.append(mapq)
                    sr_cliplen.append(min(len0, 65535))
                    seq = rec.query_sequence
                    if seq:
                        sr_blob += seq[:len0].encode()
                    sr_end.append(len(sr_blob))
            # CIGAR walk over reads of 3+ operations (an indel has
            # aligned bases on both sides).
            # Large deletions (op 2 = D): nearby D ops within one read are
            # merged into one run — aligners often fragment one
            # VNTR-contraction deletion into several gaps. A D joins the
            # run when it starts at most merge_gap reference bases after
            # the run's end. Per run: start, sum of D (svlen), reference
            # end (after its last D) and net length = sum of D minus the
            # I bases between its first and its last D (an I after the
            # last D is not in the run).
            # Large insertions (op 1 = I): each I op >= min_cigar_ins on
            # its own (no merging), at the reference position of the next
            # reference base, with its inserted bases.
            if len(cigar) > 2:
                ref_cursor = pos
                qry_cursor = 0              # index in query_sequence
                run_start, run_len, run_end = -1, 0, -1
                run_ins = 0                 # I bases inside the current run
                gap_ins = 0                 # I bases since the run's last D
                for op, oplen in cigar:
                    if op == 2:  # D
                        if run_start >= 0 and ref_cursor - run_end <= merge_gap:
                            run_len += oplen
                            run_ins += gap_ins
                        else:
                            if run_len >= min_cigar:
                                featured = True
                                cig_pos.append(run_start)
                                cig_len.append(run_len)
                                cig_end.append(run_end)
                                cig_net.append(run_len - run_ins)
                            run_start, run_len, run_ins = ref_cursor, oplen, 0
                        gap_ins = 0
                        ref_cursor += oplen
                        run_end = ref_cursor
                    elif op == 1:  # I: query only
                        gap_ins += oplen
                        if oplen >= min_ins:
                            featured = True
                            ins_pos.append(ref_cursor)
                            ins_len.append(oplen)
                            seq = rec.query_sequence
                            if seq:
                                ins_blob += seq[qry_cursor : qry_cursor + oplen].encode()
                            ins_end.append(len(ins_blob))
                        qry_cursor += oplen
                    elif op in (0, 7, 8):  # M, =, X: reference and query
                        ref_cursor += oplen
                        qry_cursor += oplen
                    elif op == 3:  # N: reference only
                        ref_cursor += oplen
                    elif op == 4:  # S: query only (H, P: neither)
                        qry_cursor += oplen
                if run_len >= min_cigar:
                    featured = True
                    cig_pos.append(run_start)
                    cig_len.append(run_len)
                    cig_end.append(run_end)
                    cig_net.append(run_len - run_ins)
            opn, lenn = cigar[-1]
            if opn == 4 and lenn >= min_clip:  # trailing soft clip
                qlen = rec.query_length
                if (
                    _mean_clip_qual(rec.query_qualities, qlen - lenn, qlen)
                    >= min_clip_q
                ):
                    featured = True
                    sr_pos.append(rec.reference_end)
                    sr_side.append(sr_right)
                    sr_mapq.append(mapq)
                    sr_cliplen.append(min(lenn, 65535))
                    seq = rec.query_sequence
                    if seq:
                        sr_blob += seq[qlen - lenn :].encode()
                    sr_end.append(len(sr_blob))
            # supplementary alignment (aux only): one row per primary
            # read with an SA tag and a soft clip >= min_clip (no base
            # quality test), keyed by its longer clip (left on a tie):
            # side and junction position as in sr/
            if aux:
                left = len0 if op0 == 4 else 0
                right = lenn if opn == 4 else 0
                if max(left, right) >= min_clip and rec.has_tag("SA"):
                    stid, spos, sstrand, smapq = _first_sa(rec.get_tag("SA"), tids)
                    if left >= right:
                        sa_pos.append(pos)
                        sa_side.append(sr_left)
                    else:
                        sa_pos.append(rec.reference_end)
                        sa_side.append(sr_right)
                    sa_tid.append(stid)
                    sa_apos.append(spos)
                    sa_strand.append(sstrand)
                    sa_mapq.append(smapq)

        # ---- reference reads (ref/span): the aligned blocks of a read without a
        # recorded feature; read_end (its reference end) for ref/gap, -1 = not counted
        read_end = -1
        if cs and not featured:
            if cs[-1] == "M" and cs[:-1].isdigit():   # one M operation: one block
                read_end = pos + int(cs[:-1])
                if read_end - pos >= span_min_block:
                    lo = -(-(pos + span_anchor) // span_stride)
                    hi = min((read_end - 1 - span_anchor) // span_stride + 1, n_span)
                    if lo < hi:
                        buf_span_lo.append(lo)
                        buf_span_hi.append(hi)
            else:
                if cigar is None:
                    cigar = rec.cigartuples
                ref_cursor = pos
                block_start = block_end = -1
                for op, oplen in cigar:
                    if op == 0 or op == 7 or op == 8:   # M, =, X
                        if block_start < 0:
                            block_start = ref_cursor
                        ref_cursor += oplen
                        block_end = ref_cursor
                        continue
                    if op == 2 or op == 3:              # D, N
                        ends = oplen >= min_cigar
                        ref_cursor += oplen
                    elif op == 1:                       # I
                        ends = oplen >= min_ins
                    else:                               # S, H, P, B
                        continue
                    if ends and block_start >= 0:
                        if block_end - block_start >= span_min_block:
                            lo = -(-(block_start + span_anchor) // span_stride)
                            hi = min((block_end - 1 - span_anchor) // span_stride + 1, n_span)
                            if lo < hi:
                                buf_span_lo.append(lo)
                                buf_span_hi.append(hi)
                        block_start = -1
                if block_start >= 0 and block_end - block_start >= span_min_block:
                    lo = -(-(block_start + span_anchor) // span_stride)
                    hi = min((block_end - 1 - span_anchor) // span_stride + 1, n_span)
                    if lo < hi:
                        buf_span_lo.append(lo)
                        buf_span_hi.append(hi)
                read_end = ref_cursor
            if len(buf_span_lo) >= _DEPTH_FLUSH:
                _flush_grid_buffers()

        # ---- local insert-size track (proper pairs, leftmost read)
        if (flag & proper) == proper:
            tlen = rec.template_length
            if 0 < tlen < 100_000:
                buf_mid.append(pos + tlen // 2)
                buf_tlen.append(tlen)
                if len(buf_mid) >= _INSERT_FLUSH:
                    _flush_insert_buffer()

        # ---- one end anchored: paired, mate unmapped (this read passed
        # every filter of the discordant pairs above)
        if (flag & paired_mate_mapped) == paired_mate_mapped:
            oea_pos.append(pos)
            oea_strand.append((flag >> 4) & 1)
            oea_mapq.append(mapq)
            continue

        # ---- discordant pairs (record once, from the leftmost read)
        if (flag & paired_mate_mapped) != _PAIRED:
            continue
        mate_tid = rec.next_reference_id
        mate_pos = rec.next_reference_start
        if mate_tid != tid:
            if tid < mate_tid:  # record the pair once, from the lower tid
                pe_pos1.append(pos)
                pe_pos2.append(mate_pos)
                pe_mate_tid.append(mate_tid)
                pe_orient.append(p.pe_inter)
                pe_mapq.append(mapq)
                pe_strand.append((flag >> 4) & 3)   # 0x10 -> bit 0, 0x20 -> bit 1
                if aux:
                    pe_mate_mapq.append(_mate_mapq(rec))
            continue
        if pos > mate_pos or (pos == mate_pos and flag & _REVERSE):
            continue  # rightmost read of the pair: already recorded
        # ---- reference pairs (ref/gap): a concordant FR pair, from its leftmost read
        if (
            read_end >= 0
            and (flag & (_REVERSE | _MATE_REVERSE)) == _MATE_REVERSE
            and abs(rec.template_length - gap_mu) <= gap_max_dev
        ):
            if mate_rule_mc:
                mate_ok = _mate_mapq(rec) >= min_mapq_ev
                if mate_ok:
                    mate_feature = _mate_cigar_feature(rec, p)
                    if mate_feature < 0:     # no usable MC tag: the span rule
                        mate_ok = pos + rec.template_length - mate_pos > mate_min_span
                    else:
                        mate_ok = mate_feature == 0
            else:
                mate_ok = pos + rec.template_length - mate_pos > mate_min_span
            if mate_ok:
                lo = -(-read_end // gap_stride)
                hi = min(-(-mate_pos // gap_stride), n_gap)
                if lo < hi:
                    buf_gap_lo.append(lo)
                    buf_gap_hi.append(hi)
                    if len(buf_gap_lo) >= _DEPTH_FLUSH:
                        _flush_grid_buffers()
        span = mate_pos - pos
        if span > max_span:
            continue
        self_rev = bool(flag & _REVERSE)
        mate_rev = bool(flag & _MATE_REVERSE)
        if self_rev == mate_rev:
            orient = p.pe_inv
        elif self_rev and not mate_rev:
            orient = p.pe_dup  # everted: leftmost read is reverse (tandem dup)
        else:
            # normal orientation, stretched: the fragment (TLEN, what the insert model
            # is fitted on; the start-to-start span when TLEN is 0) beyond the model
            if (abs(rec.template_length) or span) <= max_insert:
                continue  # concordant
            orient = p.pe_del
        pe_pos1.append(pos)
        pe_pos2.append(mate_pos)
        pe_mate_tid.append(mate_tid)
        pe_orient.append(orient)
        pe_mapq.append(mapq)
        pe_strand.append((flag >> 4) & 3)
        if aux:
            pe_mate_mapq.append(_mate_mapq(rec))

    _flush_depth_buffer()
    _flush_allmq_buffer()
    _flush_insert_buffer()
    _flush_grid_buffers()
    return n_reads


def _np(values: array, dtype) -> np.ndarray:
    """A typed array's values as numpy (the same values np.asarray(list, dtype) gives)."""
    return np.frombuffer(values, dtype=dtype) if len(values) else np.zeros(0, dtype)


def write_contig_evidence(writer: EvidenceStoreWriter, ev: ContigEvidence) -> None:
    """One contig's junction evidence into its store group."""
    writer.write_pe(ev.contig, **ev.pe)
    writer.write_sr(ev.contig, **ev.sr, seqs=ev.sr_seq)
    writer.write_cig(ev.contig, **ev.cig)
    if ev.ins:
        writer.write_ins(ev.contig, **ev.ins)
    if ev.oea is not None:
        writer.write_oea(ev.contig, **ev.oea)
    if ev.cig_ins is not None:
        writer.write_cig_ins(ev.contig, **ev.cig_ins, seqs=ev.cig_ins_seq)
    if ev.sa is not None:
        writer.write_sa(ev.contig, **ev.sa)
    if ev.ref is not None:
        writer.write_ref(ev.contig, **ev.ref)


def _scan_worker(args) -> ContigEvidence:
    cram, fasta, contig, length, insert, config, count_depth, count_allmq, store = args
    ev = scan_contig(cram, fasta, contig, length, insert, config, count_depth,
                     count_allmq=count_allmq)
    if store is None:
        return ev
    # the worker writes its contig's evidence and hands back the depths only:
    # the parent never holds every contig's evidence at once
    write_contig_evidence(EvidenceStoreWriter.append(store), ev)
    return ContigEvidence(contig=contig, depth=ev.depth, depth_allmq=ev.depth_allmq,
                          n_reads=ev.n_reads)


def scan_cram(
    cram: str,
    fasta: str,
    contigs: dict[str, int],
    config: ExtractConfig,
    threads: int = 8,
    count_depth: bool = True,
    store: str | None = None,
    count_allmq: bool = True,
) -> tuple[InsertModel, dict[str, ContigEvidence]]:
    """Fit the insert model, then scan all contigs (in parallel).
    ``count_depth=False``: no read-start depth (the depth comes from a bedgraph).
    ``count_allmq=False``: no all-MAPQ read starts (they come from a bedgraph).
    ``store``: an evidence store (root group already created) each worker
    writes its contig's junction evidence to; the results then hold the
    depth and read counts only."""
    fit_contigs = {c: n for c, n in contigs.items() if c not in ("chrY", "chrM")} or contigs
    insert = fit_insert_model(cram, fasta, fit_contigs, config)

    # longest contigs first: chr1 submitted last would finish alone, long
    # after the small ones (results keep the contigs' order)
    order = sorted(contigs, key=lambda c: -contigs[c])
    jobs = [
        (cram, fasta, contig, contigs[contig], insert, config, count_depth, count_allmq, store)
        for contig in order
    ]
    results: dict[str, ContigEvidence] = {}
    if threads <= 1 or len(jobs) == 1:
        for job in jobs:
            ev = _scan_worker(job)
            results[ev.contig] = ev
            logger.info("scan %s: %d reads", ev.contig, ev.n_reads)
    else:
        # ProcessPoolExecutor, not multiprocessing.Pool: when a worker is
        # OOM-killed, Pool.imap_unordered blocks forever on the result queue
        # (observed: 6h at 0% CPU on a deep genome), while the executor raises
        # BrokenProcessPool so the task fails fast and SLURM retries with more
        # memory. spawn context: htslib handles must not cross fork.
        from concurrent.futures import ProcessPoolExecutor, as_completed

        ctx = get_context("spawn")
        with ProcessPoolExecutor(
            max_workers=min(threads, len(jobs)), mp_context=ctx
        ) as pool:
            futures = [pool.submit(_scan_worker, job) for job in jobs]
            for fut in as_completed(futures):
                ev = fut.result()
                results[ev.contig] = ev
                logger.info("scan %s: %d reads", ev.contig, ev.n_reads)
    return insert, {c: results[c] for c in contigs}
