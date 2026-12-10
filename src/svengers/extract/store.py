"""The per-sample evidence store.

One Zarr group per sample holding everything downstream stages need, so that
filtering and cohort re-genotyping NEVER re-read the CRAM:

    /                      attrs: schema, sample, reference_id, bin_size,
                                  insert_mu, insert_sigma, mean_depth, ...,
                                  read_length, complete (0.8)
    <contig>/depth_raw     float32[n_bins]   raw binned depth
    <contig>/depth_corr    float32[n_bins]   GC-corrected depth (same units)
    <contig>/depth_gc      float32[n_bins]   GC-corrected depth before the PoN (only
                                             when a PoN was applied: depth_corr is then
                                             PoN-normalised)
    <contig>/mask          bool[n_bins]      bins excluded from depth modeling
    <contig>/baf/{pos,vaf,dp}                B-allele fraction at het-callable sites
    <contig>/pe/{pos1,pos2,mate_tid,orient,mapq}   discordant pairs, sorted by pos1
    <contig>/sr/{pos,side,mapq,cliplen,seq_offset,seq_blob}
                                                   clipped reads, sorted by pos
    <contig>/cig/{pos,svlen}                       merged CIGAR deletion runs
    <contig>/ins/{sum,n}                           binned insert-size track

Schema 0.8 adds, every one optional for readers (absent on older stores and
on a re-call from one; the aux ones also without extract.aux_evidence):

    <contig>/pe/strand     uint8   bit 0 the pos1 read is reverse, bit 1 its mate
    <contig>/pe/mate_mapq  uint8   the MQ tag, 255 = absent                 (aux)
    <contig>/cig/end       uint32  reference end of the run (after its last D)
    <contig>/cig/net       int32   sum of D minus the I inside the run
    <contig>/oea/{pos uint32, strand uint8, mapq uint8}
                                   one-end-anchored reads (mate unmapped)
    <contig>/cig_ins/{pos uint32, len uint32, seq_offset uint64, seq_blob uint8}
                                   CIGAR insertions >= extract.min_cigar_ins
    <contig>/sa/{pos uint32, side uint8, sa_tid int32, sa_pos uint32,
                 sa_strand uint8, sa_mapq uint8}                            (aux)
                                   first SA alignment of clipped primary reads
    <contig>/ref/span      uint8[ceil(L / ref_span_stride)]   reads spanning grid
                           point g = ref_span_stride * j by ref_span_anchor bp on
                           each side (MAPQ >= ref_span_min_mapq, no recorded clip,
                           CIGAR deletion or insertion), saturating at 255
    <contig>/ref/gap       uint8[ceil(L / ref_gap_stride)]    concordant FR pairs
                           (|TLEN - mu| <= ref_gap_z sigma, no junction feature on
                           either mate, ref_gap_mate_rule) whose unsequenced gap
                           covers g, saturating at 255
    <contig>/depth_allmq   float32[n_bins]   depth at every MAPQ, the store's bins:
                           read starts counted by the scan (depth_allmq_source
                           "cram" or "scan-fallback"), or the median coverage of a
                           mosdepth -Q 0 bedgraph ("bedgraph:<file name>")

Readers find the reference tracks from the root attrs (ref_span_stride, ...;
ref_* written with the arrays), the all-MAPQ depth from depth_allmq_source;
the arrays definitions are in svengers.extract.scan._scan_records_py and the
README (store layout).

Every table is sorted by its first position (stable: scan order on ties).

PE orientation codes: 0 = DEL-like (+/- long insert), 1 = DUP-like everted (-/+),
2 = INV-like (same strand), 3 = inter-contig. SR side: 0 = clip on the left of
pos (junction ends here), 1 = clip on the right of pos (junction starts here).

Estimated size: 80-120 MB per 35x genome at 100 bp bins -> ~1 TB for 10k samples.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import zarr

logger = logging.getLogger(__name__)

SCHEMA_VERSION = "0.8"
# 0.2 adds optional sr clip sequences; 0.3 adds large CIGAR deletions (cig/);
# 0.4 adds wave QC meta (wave_score, wave_by_contig — absent on older stores)
# 0.5: wave_score is measured before the PoN; wave_score_pon (after it) and
# pon (the panel's path) are added — None without a PoN
# 0.6: baf_source attr (vaf-bedgraph, vcf:<name> ...); a BAF rewritten from a
# VCF (`svengers baf`) keeps the previous arrays as <contig>/baf_track/
# 0.7: optional <contig>/pon_sd (per-bin relative population spread, PoN
# variance mode), read by the genotypers, <contig>/pon_refminor (bins where
# GRCh38 carries the minor allele, read against the reference); pon_mode attr
# 0.8: more scan evidence, all optional for readers: pe/strand, oea/,
# cig_ins/, cig/end and cig/net; pe/mate_mapq and sa/ with
# extract.aux_evidence; attrs read_length and complete (true once the call
# finished); ref/span and ref/gap (reference-allele tracks) and depth_allmq
# (all-MAPQ depth), with their attrs ref_* and depth_allmq_*
# (3.0, no schema change) attr wave_coeffs: the genome's coefficients on the
# panel's wave basis, divided out of depth_corr before the panel (None without a
# basis); depth_gc is the depth before both
SUPPORTED_SCHEMAS = {"0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7", "0.8"}

PE_DEL, PE_DUP, PE_INV, PE_INTER = 0, 1, 2, 3
# pe/strand bits (schema 0.8): the recorded read (pos1) is reverse / its mate is
PE_STRAND_REVERSE, PE_STRAND_MATE_REVERSE = 1, 2
# pe arrays a store may lack: absent before 0.8; mate_mapq with extract.aux_evidence only
PE_OPTIONAL = ("strand", "mate_mapq")
MATE_MAPQ_ABSENT = 255          # pe/mate_mapq of a read without an MQ tag
SA_FIELDS = ("pos", "side", "sa_tid", "sa_pos", "sa_strand", "sa_mapq")
CIG_OPTIONAL = ("end", "net")   # cig arrays a store may lack (absent before 0.8)
SR_LEFT_CLIP, SR_RIGHT_CLIP = 0, 1
# root attributes defining the reference-allele tracks (ref/, schema 0.8)
REF_ATTRS = ("ref_span_stride", "ref_span_anchor", "ref_span_min_mapq", "ref_gap_stride",
             "ref_gap_z", "ref_gap_mate_rule")
# root attributes of the all-MAPQ depth (depth_allmq, schema 0.8)
DEPTH_ALLMQ_ATTRS = ("depth_allmq_source", "depth_allmq_min_mapq")

_DEPTH_CHUNK = 262_144   # bins per chunk (~26 Mb of genome at 100 bp bins)
_EVENT_CHUNK = 1_048_576
_REF_CHUNK = 1_048_576   # grid points per chunk of ref/ (~26 Mb at the 25 bp grid)


def _create_array(group: zarr.Group, name: str, data: np.ndarray, chunk: int) -> None:
    """Zarr v2/v3 compatible array creation (chunked along the last axis)."""
    chunks = data.shape[:-1] + (min(chunk, max(data.shape[-1], 1)),) if data.ndim else (1,)
    if hasattr(group, "create_array"):  # zarr >= 3
        arr = group.create_array(name, shape=data.shape, dtype=data.dtype, chunks=chunks)
        if len(data):
            arr[:] = data
    else:  # zarr 2.x
        group.create_dataset(name, data=data, chunks=chunks)


class PackedSeqs:
    """Clip sequences as one byte blob and their offsets (sequence i is
    ``blob[offsets[i]:offsets[i + 1]]``), the store's own layout: no Python
    object per clip. Indexing gives bytes, as a list of sequences would."""

    __slots__ = ("offsets", "blob")

    def __init__(self, offsets: np.ndarray, blob: np.ndarray):
        self.offsets = offsets   # uint64[n + 1], offsets[0] == 0
        self.blob = blob         # uint8

    @classmethod
    def from_list(cls, seqs: list[bytes]) -> PackedSeqs:
        offsets = np.zeros(len(seqs) + 1, dtype=np.uint64)
        np.cumsum([len(s) for s in seqs], out=offsets[1:])
        return cls(offsets, np.frombuffer(b"".join(seqs), dtype=np.uint8))

    def __len__(self) -> int:
        return len(self.offsets) - 1

    def __getitem__(self, i) -> bytes:
        return self.blob[int(self.offsets[i]) : int(self.offsets[i + 1])].tobytes()

    def __iter__(self):
        for i in range(len(self)):
            yield self[i]

    def take(self, order: np.ndarray, chunk: int = 65_536) -> PackedSeqs:
        """The sequences in ``order``, packed again (one output copy, gathered
        a chunk of sequences at a time)."""
        starts = self.offsets[:-1].astype(np.int64)[order]
        lens = np.diff(self.offsets).astype(np.int64)[order]
        offsets = np.zeros(len(order) + 1, dtype=np.uint64)
        np.cumsum(lens, out=offsets[1:])
        blob = np.empty(int(offsets[-1]), dtype=np.uint8)
        for a in range(0, len(order), chunk):
            b = min(a + chunk, len(order))
            o0, o1 = int(offsets[a]), int(offsets[b])
            if o1 == o0:
                continue
            # byte j of the output chunk comes from its sequence's start + rank
            local = offsets[a:b].astype(np.int64) - o0
            src = np.repeat(starts[a:b] - local, lens[a:b]) + np.arange(o1 - o0)
            blob[o0:o1] = self.blob[src]
        return PackedSeqs(offsets, blob)


@dataclass
class InsertModel:
    mu: float
    sigma: float
    n_pairs: int
    read_length: float = 150.0

    def discordant_threshold(self, z: float) -> float:
        return self.mu + z * self.sigma


def write_baf_group(contig_group: zarr.Group, pos: np.ndarray, vaf: np.ndarray,
                    dp: np.ndarray) -> None:
    """<contig>/baf/{pos,vaf,dp}, sorted by position."""
    order = np.argsort(pos, kind="stable")
    g = contig_group.create_group("baf")
    _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
    _create_array(g, "vaf", vaf[order].astype(np.float32), _EVENT_CHUNK)
    _create_array(g, "dp", dp[order].astype(np.uint16), _EVENT_CHUNK)


def _write_seqs(group: zarr.Group, seqs: list[bytes] | PackedSeqs | None,
                order: np.ndarray) -> None:
    """seq_offset/seq_blob of a table's sequences, in the table's sorted
    order (nothing when there are none, or not one per row)."""
    if seqs is not None and len(seqs) == len(order):
        if not isinstance(seqs, PackedSeqs):
            seqs = PackedSeqs.from_list(seqs)
        ordered = seqs.take(order)
        _create_array(group, "seq_offset", ordered.offsets, _EVENT_CHUNK)
        _create_array(group, "seq_blob", ordered.blob, _EVENT_CHUNK * 8)


class EvidenceStoreWriter:
    @classmethod
    def append(cls, path: str | Path) -> EvidenceStoreWriter:
        """A writer on an existing store, attributes untouched: a CRAM-scan
        worker adding its own contig's group (one writer per contig group; the
        root group and its attributes are the parent's)."""
        self = cls.__new__(cls)
        self.path = Path(path)
        self.root = zarr.open_group(str(self.path), mode="r+")
        return self

    def __init__(self, path: str | Path, sample: str, reference_id: str, bin_size: int):
        self.path = Path(path)
        # zarr format 3, as production writes it (zarr >= 3 still reads older v2 stores)
        self.root = zarr.open_group(str(self.path), mode="w", zarr_format=3)
        self.root.attrs.update(
            schema_version=SCHEMA_VERSION,
            sample=sample,
            reference_id=reference_id,
            bin_size=bin_size,
            created=time.strftime("%Y-%m-%dT%H:%M:%S"),
            # set to true as the last step of a successful call (schema 0.8)
            complete=False,
        )

    def set_meta(self, **kwargs: Any) -> None:
        self.root.attrs.update(**kwargs)

    def _contig(self, contig: str) -> zarr.Group:
        try:
            return self.root[contig]
        except KeyError:
            return self.root.create_group(contig)

    def write_depth(
        self, contig: str, raw: np.ndarray, corrected: np.ndarray, mask: np.ndarray
    ) -> None:
        g = self._contig(contig)
        _create_array(g, "depth_raw", raw.astype(np.float32), _DEPTH_CHUNK)
        _create_array(g, "depth_corr", corrected.astype(np.float32), _DEPTH_CHUNK)
        _create_array(g, "mask", mask.astype(bool), _DEPTH_CHUNK)

    def write_depth_gc(self, contig: str, gc_corrected: np.ndarray) -> None:
        """<contig>/depth_gc: the GC-corrected depth before the panel of normals
        (written by a call with a PoN, whose depth_corr is PoN-normalised)."""
        _create_array(self._contig(contig), "depth_gc", gc_corrected.astype(np.float32),
                      _DEPTH_CHUNK)

    def write_pon_sd(self, contig: str, sd: np.ndarray) -> None:
        _create_array(self._contig(contig), "pon_sd", sd.astype(np.float32), _DEPTH_CHUNK)

    def write_refminor(self, contig: str, flag: np.ndarray) -> None:
        _create_array(self._contig(contig), "pon_refminor", flag.astype(bool), _DEPTH_CHUNK)

    def write_baf(self, contig: str, pos: np.ndarray, vaf: np.ndarray, dp: np.ndarray) -> None:
        write_baf_group(self._contig(contig), pos, vaf, dp)

    def write_pe(
        self,
        contig: str,
        pos1: np.ndarray,
        pos2: np.ndarray,
        mate_tid: np.ndarray,
        orient: np.ndarray,
        mapq: np.ndarray,
        strand: np.ndarray | None = None,
        mate_mapq: np.ndarray | None = None,
    ) -> None:
        """Schema 0.8, optional (not written when None: a re-call from an
        older store, or a scan without extract.aux_evidence): ``strand``, bit
        0 the recorded read is reverse, bit 1 its mate is; ``mate_mapq``, the
        MQ tag, 255 when absent."""
        order = np.argsort(pos1, kind="stable")
        g = self._contig(contig).create_group("pe")
        _create_array(g, "pos1", pos1[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "pos2", pos2[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "mate_tid", mate_tid[order].astype(np.int32), _EVENT_CHUNK)
        _create_array(g, "orient", orient[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "mapq", mapq[order].astype(np.uint8), _EVENT_CHUNK)
        if strand is not None:
            _create_array(g, "strand", strand[order].astype(np.uint8), _EVENT_CHUNK)
        if mate_mapq is not None:
            _create_array(g, "mate_mapq", mate_mapq[order].astype(np.uint8), _EVENT_CHUNK)

    def write_sa(
        self,
        contig: str,
        pos: np.ndarray,
        side: np.ndarray,
        sa_tid: np.ndarray,
        sa_pos: np.ndarray,
        sa_strand: np.ndarray,
        sa_mapq: np.ndarray,
    ) -> None:
        """<contig>/sa/ (schema 0.8, extract.aux_evidence): per primary read
        with an SA tag and a soft clip >= min_clip_len, its clip (``pos``,
        ``side``: as in sr/, the longer clip) and the first alignment of its
        SA (contig index, 0-based position, strand 1 = '-', MAPQ). Sorted by
        pos."""
        order = np.argsort(pos, kind="stable")
        g = self._contig(contig).create_group("sa")
        _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "side", side[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "sa_tid", sa_tid[order].astype(np.int32), _EVENT_CHUNK)
        _create_array(g, "sa_pos", sa_pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "sa_strand", sa_strand[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "sa_mapq", sa_mapq[order].astype(np.uint8), _EVENT_CHUNK)

    def write_oea(self, contig: str, pos: np.ndarray, strand: np.ndarray,
                  mapq: np.ndarray) -> None:
        """<contig>/oea/{pos,strand,mapq} (schema 0.8): one-end-anchored
        reads, sorted by position."""
        order = np.argsort(pos, kind="stable")
        g = self._contig(contig).create_group("oea")
        _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "strand", strand[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "mapq", mapq[order].astype(np.uint8), _EVENT_CHUNK)

    def write_ref(self, contig: str, span: np.ndarray, gap: np.ndarray) -> None:
        """<contig>/ref/{span,gap} (schema 0.8): the reference-allele tracks, uint8 on
        their grids (root attrs ref_span_stride, ref_gap_stride, ...)."""
        g = self._contig(contig).create_group("ref")
        _create_array(g, "span", span.astype(np.uint8), _REF_CHUNK)
        _create_array(g, "gap", gap.astype(np.uint8), _REF_CHUNK)

    def write_depth_allmq(self, contig: str, values: np.ndarray) -> None:
        """<contig>/depth_allmq (schema 0.8): depth at every MAPQ, in the store's bins
        (root attrs depth_allmq_source, depth_allmq_min_mapq)."""
        _create_array(self._contig(contig), "depth_allmq", values.astype(np.float32),
                      _DEPTH_CHUNK)

    def write_ins(self, contig: str, sum: np.ndarray, n: np.ndarray) -> None:  # noqa: A002
        g = self._contig(contig).create_group("ins")
        _create_array(g, "sum", sum.astype(np.float32), _DEPTH_CHUNK)
        _create_array(g, "n", n.astype(np.uint32), _DEPTH_CHUNK)

    def write_cig(self, contig: str, pos: np.ndarray, svlen: np.ndarray,
                  end: np.ndarray | None = None, net: np.ndarray | None = None) -> None:
        """Merged CIGAR deletion runs: start and sum of D (``svlen``);
        ``end`` (reference end) and ``net`` (D minus the I inside the run),
        schema 0.8, written when given."""
        order = np.argsort(pos, kind="stable")
        g = self._contig(contig).create_group("cig")
        _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "svlen", svlen[order].astype(np.uint32), _EVENT_CHUNK)
        if end is not None:
            _create_array(g, "end", end[order].astype(np.uint32), _EVENT_CHUNK)
        if net is not None:
            _create_array(g, "net", net[order].astype(np.int32), _EVENT_CHUNK)

    def write_cig_ins(
        self,
        contig: str,
        pos: np.ndarray,
        len: np.ndarray,  # noqa: A002 (the array's name)
        seqs: list[bytes] | PackedSeqs | None = None,
    ) -> None:
        """<contig>/cig_ins/{pos,len,seq_offset,seq_blob} (schema 0.8):
        large CIGAR insertions and their inserted bases, sorted by position
        (packed as the clip sequences of sr/)."""
        order = np.argsort(pos, kind="stable")
        g = self._contig(contig).create_group("cig_ins")
        _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "len", len[order].astype(np.uint32), _EVENT_CHUNK)
        _write_seqs(g, seqs, order)

    def write_sr(
        self,
        contig: str,
        pos: np.ndarray,
        side: np.ndarray,
        mapq: np.ndarray,
        cliplen: np.ndarray,
        seqs: list[bytes] | PackedSeqs | None = None,
    ) -> None:
        order = np.argsort(pos, kind="stable")
        g = self._contig(contig).create_group("sr")
        _create_array(g, "pos", pos[order].astype(np.uint32), _EVENT_CHUNK)
        _create_array(g, "side", side[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "mapq", mapq[order].astype(np.uint8), _EVENT_CHUNK)
        _create_array(g, "cliplen", cliplen[order].astype(np.uint16), _EVENT_CHUNK)
        _write_seqs(g, seqs, order)


_WARNED_INCOMPLETE: set[str] = set()


class EvidenceStore:
    """Read-side API — the contract used by filter and cohort stages.

    ``check_complete``: log a warning (once per store and process) when the
    store is not marked complete; the call reading its own store while
    writing it turns it off. Every array of schema 0.8 is optional here:
    its reader returns None, or leaves it out, on a store without it."""

    def __init__(self, path: str | Path, check_complete: bool = True):
        self.path = Path(path)
        self.root = zarr.open_group(str(self.path), mode="r")
        self.meta: dict[str, Any] = dict(self.root.attrs)
        if self.meta.get("schema_version") not in SUPPORTED_SCHEMAS:
            raise ValueError(
                f"{path}: evidence store schema "
                f"{self.meta.get('schema_version')!r} not in supported {sorted(SUPPORTED_SCHEMAS)}"
            )
        self.bin_size: int = int(self.meta["bin_size"])
        if check_complete and not self.complete and str(self.path) not in _WARNED_INCOMPLETE:
            _WARNED_INCOMPLETE.add(str(self.path))
            if "complete" in self.meta:
                logger.warning("%s: evidence store not marked complete: the call writing "
                               "it did not finish (or is still running)", path)
            else:
                logger.warning("%s: evidence store without a completion flag (schema %s, "
                               "before 0.8): read as it is", path,
                               self.meta.get("schema_version"))

    @property
    def complete(self) -> bool:
        """True once the call that wrote the store finished (attribute
        ``complete``, schema 0.8); False when unset, as on every older store."""
        return self.meta.get("complete") is True

    @property
    def read_length(self) -> float | None:
        """Median read length measured by the insert-size fit (schema 0.8),
        or None (older store, or a call without a CRAM)."""
        rl = self.meta.get("read_length")
        return float(rl) if rl is not None else None

    @property
    def sample(self) -> str:
        return self.meta["sample"]

    @property
    def contigs(self) -> list[str]:
        return sorted(self.root.group_keys()) if hasattr(self.root, "group_keys") else sorted(self.root)

    def insert_model(self) -> InsertModel:
        return InsertModel(
            mu=float(self.meta["insert_mu"]),
            sigma=float(self.meta["insert_sigma"]),
            n_pairs=int(self.meta.get("insert_n_pairs", 0)),
        )

    def has_contig(self, contig: str) -> bool:
        try:
            self.root[contig]
            return True
        except KeyError:
            return False

    def depth(
        self, contig: str, start: int | None = None, end: int | None = None
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(raw, corrected, mask) for bins overlapping [start, end) — whole contig if None."""
        g = self.root[contig]
        if start is None:
            sl = slice(None)
        else:
            sl = slice(start // self.bin_size, -(-(end) // self.bin_size))
        return g["depth_raw"][sl], g["depth_corr"][sl], g["mask"][sl]

    def depth_gc(
        self, contig: str, start: int | None = None, end: int | None = None
    ) -> np.ndarray | None:
        """GC-corrected depth before the PoN for bins overlapping [start, end), or
        None when the store has no depth_gc (a call without a PoN, whose depth_corr
        is that depth, or a store written before the array existed)."""
        try:
            arr = self.root[contig]["depth_gc"]
        except KeyError:
            return None
        if start is None:
            return arr[:]
        return arr[start // self.bin_size : -(-(end) // self.bin_size)]

    def depth_allmq(
        self, contig: str, start: int | None = None, end: int | None = None
    ) -> np.ndarray | None:
        """All-MAPQ depth (schema 0.8) for the bins overlapping [start, end), whole
        contig if None; None when the store has none (attribute ``depth_allmq_source``
        absent: an older store, or a re-call that had no source for it). Its units
        follow ``depth_allmq_source``: read starts per bin ("cram", "scan-fallback") or
        median coverage ("bedgraph:<file>")."""
        if self.meta.get("depth_allmq_source") is None:
            return None
        try:
            arr = self.root[contig]["depth_allmq"]
        except KeyError:
            return None
        if start is None:
            return arr[:]
        return arr[start // self.bin_size : -(-(end) // self.bin_size)]

    def ref_tracks_meta(self) -> dict[str, Any] | None:
        """The definition of the reference-allele tracks (attributes ``ref_*``: strides,
        anchor, MAPQ, TLEN window, mate rule), or None on a store without them."""
        if self.meta.get("ref_span_stride") is None:
            return None
        return {k: self.meta.get(k) for k in REF_ATTRS}

    def _ref_track(self, contig: str, name: str, stride_attr: str, start: int | None,
                   end: int | None) -> dict[str, np.ndarray] | None:
        stride = self.meta.get(stride_attr)
        if stride is None:   # attributes first: a partly written store is not "no reads"
            return None
        try:
            arr = self.root[contig]["ref"][name]
        except KeyError:
            return None
        stride = int(stride)
        n = arr.shape[0]
        j0 = 0 if start is None else min(max(-(-start // stride), 0), n)
        j1 = n if end is None else min(max(-(-end // stride), j0), n)
        return {"pos": (np.arange(j0, j1, dtype=np.int64) * stride).astype(np.uint32),
                "count": arr[j0:j1]}

    def ref_span(self, contig: str, start: int | None = None,
                 end: int | None = None) -> dict[str, np.ndarray] | None:
        """Reference reads (schema 0.8): ``pos`` (uint32, the grid points in [start, end),
        multiples of ``ref_span_stride``; whole contig if None) and ``count`` (uint8,
        reads spanning each by ``ref_span_anchor`` bp on both sides, without a recorded
        clip, deletion or insertion; 255 = 255 or more). None on a store without them."""
        return self._ref_track(contig, "span", "ref_span_stride", start, end)

    def ref_gap(self, contig: str, start: int | None = None,
                end: int | None = None) -> dict[str, np.ndarray] | None:
        """Reference pairs (schema 0.8): ``pos`` (uint32, the grid points in [start, end),
        multiples of ``ref_gap_stride``) and ``count`` (uint8, concordant pairs whose
        unsequenced gap covers each; 255 = 255 or more). None on a store without them."""
        return self._ref_track(contig, "gap", "ref_gap_stride", start, end)

    def _ranged(self, group: zarr.Group, pos_name: str, start: int, end: int) -> slice:
        pos = group[pos_name][:]
        return slice(
            int(np.searchsorted(pos, start, side="left")),
            int(np.searchsorted(pos, end, side="right")),
        )

    def pon_sd(self, contig: str) -> np.ndarray | None:
        """Per-bin relative population spread (PoN variance mode), or None."""
        try:
            return self.root[contig]["pon_sd"][:]
        except KeyError:
            return None

    def pon_refminor(self, contig: str) -> np.ndarray | None:
        """Bins read against the reference where GRCh38 carries the minor allele, or None."""
        try:
            return self.root[contig]["pon_refminor"][:]
        except KeyError:
            return None

    def has_junction_evidence(self, contig: str) -> bool:
        """True if this store recorded PE/SR arrays for the contig (CRAM scan ran)."""
        try:
            self.root[contig]["pe"]
            return True
        except KeyError:
            return False

    def baf(self, contig: str, start: int, end: int,
            original: bool = False) -> dict[str, np.ndarray]:
        """BAF sites in [start, end). ``original``: the arrays the store was
        built with, kept as ``baf_track`` when ``svengers baf`` rewrote them
        (the same as the default on a store never rewritten)."""
        g = self.root[contig]
        try:
            baf = g["baf_track"] if original and "baf_track" in g else g["baf"]
        except KeyError:
            return {"pos": np.array([], np.uint32), "vaf": np.array([], np.float32), "dp": np.array([], np.uint16)}
        sl = self._ranged(baf, "pos", start, end)
        return {name: baf[name][sl] for name in ("pos", "vaf", "dp")}

    def pe(self, contig: str, start: int, end: int,
           extra: bool = False) -> dict[str, np.ndarray]:
        """Discordant pairs whose LEFT anchor falls in [start, end).
        ``extra``: the optional arrays too (``strand``, schema 0.8), when the
        store has them."""
        g = self.root[contig]
        try:
            pe = g["pe"]
        except KeyError:
            return {k: np.array([]) for k in ("pos1", "pos2", "mate_tid", "orient", "mapq")}
        sl = self._ranged(pe, "pos1", start, end)
        names = ["pos1", "pos2", "mate_tid", "orient", "mapq"]
        if extra:
            names += [k for k in PE_OPTIONAL if k in pe]
        return {name: pe[name][sl] for name in names}

    def _optional_group(self, contig: str, name: str) -> zarr.Group | None:
        try:
            return self.root[contig][name]
        except KeyError:
            return None

    def oea(self, contig: str, start: int, end: int) -> dict[str, np.ndarray] | None:
        """One-end-anchored reads at [start, end), or None when the store
        has none recorded (before schema 0.8, or a re-call from such a store)."""
        g = self._optional_group(contig, "oea")
        if g is None:
            return None
        sl = self._ranged(g, "pos", start, end)
        return {name: g[name][sl] for name in ("pos", "strand", "mapq")}

    def sa(self, contig: str, start: int, end: int) -> dict[str, np.ndarray] | None:
        """Supplementary alignments of clipped reads at [start, end), or
        None when the store has none recorded (before 0.8, or a scan without
        extract.aux_evidence)."""
        g = self._optional_group(contig, "sa")
        if g is None:
            return None
        sl = self._ranged(g, "pos", start, end)
        return {name: g[name][sl] for name in SA_FIELDS}

    def ins(self, contig: str) -> dict[str, np.ndarray] | None:
        """Binned insert-size track (sum, n) for the whole contig, or None."""
        try:
            g = self.root[contig]["ins"]
        except KeyError:
            return None
        return {"sum": g["sum"][:], "n": g["n"][:]}

    def cig(self, contig: str, start: int, end: int,
            extra: bool = False) -> dict[str, np.ndarray]:
        """Large CIGAR deletions whose start falls in [start, end).
        ``extra``: ``end`` and ``net`` too (schema 0.8), when the store has them."""
        g = self.root[contig]
        try:
            cig = g["cig"]
        except KeyError:  # schema <= 0.2 store
            return {"pos": np.array([], np.uint32), "svlen": np.array([], np.uint32)}
        sl = self._ranged(cig, "pos", start, end)
        names = ["pos", "svlen"]
        if extra:
            names += [k for k in CIG_OPTIONAL if k in cig]
        return {name: cig[name][sl] for name in names}

    def cig_ins(self, contig: str, start: int, end: int) -> dict[str, np.ndarray] | None:
        """Large CIGAR insertions at [start, end), or None when the store
        has none recorded (before schema 0.8)."""
        g = self._optional_group(contig, "cig_ins")
        if g is None:
            return None
        sl = self._ranged(g, "pos", start, end)
        return {name: g[name][sl] for name in ("pos", "len")}

    def cig_ins_seqs(self, contig: str, start: int, end: int) -> PackedSeqs | None:
        """The inserted bases of ``cig_ins(contig, start, end)``, packed."""
        g = self._optional_group(contig, "cig_ins")
        if g is None:
            return None
        return self._packed_seqs(g, self._ranged(g, "pos", start, end))

    def sr(
        self, contig: str, start: int, end: int, with_seq: bool = False
    ) -> dict[str, np.ndarray | list[bytes]]:
        g = self.root[contig]
        try:
            sr = g["sr"]
        except KeyError:
            out = {k: np.array([]) for k in ("pos", "side", "mapq", "cliplen")}
            if with_seq:
                out["seq"] = []
            return out
        sl = self._ranged(sr, "pos", start, end)
        out: dict = {name: sr[name][sl] for name in ("pos", "side", "mapq", "cliplen")}
        if with_seq:
            out["seq"] = list(self._packed_seqs(sr, sl))
        return out

    def sr_seqs(self, contig: str, start: int, end: int) -> PackedSeqs:
        """The clip sequences of ``sr(contig, start, end)``, packed (empty
        sequences on a schema 0.1 store, which recorded none)."""
        try:
            sr = self.root[contig]["sr"]
        except KeyError:
            return PackedSeqs(np.zeros(1, np.uint64), np.zeros(0, np.uint8))
        return self._packed_seqs(sr, self._ranged(sr, "pos", start, end))

    @staticmethod
    def _packed_seqs(sr: zarr.Group, sl: slice) -> PackedSeqs:
        try:
            offsets = sr["seq_offset"][sl.start : sl.stop + 1]
        except KeyError:  # schema 0.1 store: no sequences recorded
            return PackedSeqs(np.zeros(sl.stop - sl.start + 1, np.uint64), np.zeros(0, np.uint8))
        blob = sr["seq_blob"][int(offsets[0]) : int(offsets[-1])]
        return PackedSeqs((offsets - offsets[0]).astype(np.uint64), blob)
