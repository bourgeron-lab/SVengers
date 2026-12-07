"""The CRAM scan's evidence (schema 0.8 additions) on small synthetic BAMs:
each test writes a handful of records by hand, scans the contig and checks
the arrays, then their round trip through the evidence store."""

from __future__ import annotations

import numpy as np
import pysam
import pytest

from svengers.config import ExtractConfig
from svengers.extract.scan import scan_contig, write_contig_evidence
from svengers.extract.store import (
    PE_DEL,
    PE_DUP,
    PE_INTER,
    PE_INV,
    EvidenceStore,
    EvidenceStoreWriter,
    InsertModel,
)

CONTIGS = {"chr1": 20_000, "chr2": 10_000}
INSERT = InsertModel(mu=400.0, sigma=40.0, n_pairs=100_000, read_length=100.0)
RL = 100


def _fasta(tmp_path):
    rng = np.random.default_rng(3)
    fa = tmp_path / "ref.fa"
    with open(fa, "w") as fh:
        for name, length in CONTIGS.items():
            fh.write(f">{name}\n{''.join(rng.choice(list('ACGT'), length))}\n")
    pysam.faidx(str(fa))
    return str(fa)


def _read(header, pos, cigar="100M", flag=0x1 | 0x40, mapq=60, tid=0, mate_tid=0,
          mate_pos=None, seq=None, tags=(), tlen=0):
    """One aligned record; ``flag`` as given (paired by default)."""
    a = pysam.AlignedSegment(header)
    a.query_name = f"r{pos}_{flag}_{cigar}"
    a.flag = flag
    a.reference_id = tid
    a.reference_start = pos
    a.mapping_quality = mapq
    if cigar is None:   # unmapped
        qlen = RL
    else:
        a.cigarstring = cigar
        qlen = sum(n for op, n in a.cigartuples if op in (0, 1, 4, 7, 8))
    a.next_reference_id = mate_tid
    a.next_reference_start = pos if mate_pos is None else mate_pos
    a.template_length = tlen
    a.query_sequence = seq if seq is not None else ("ACGT" * qlen)[:qlen]
    a.query_qualities = pysam.qualitystring_to_array("I" * qlen)
    for t, v in tags:
        a.set_tag(t, v)
    return a


def _bam(tmp_path, build):
    """A sorted, indexed BAM of the records ``build(header)`` returns."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": n, "LN": length} for n, length in CONTIGS.items()]}
    )
    recs = sorted(build(header), key=lambda a: (a.reference_id, a.reference_start))
    path = tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for a in recs:
            out.write(a)
    pysam.index(str(path))
    return str(path)


def _scan(tmp_path, build, contig="chr1", **cfg):
    fa = _fasta(tmp_path)
    bam = _bam(tmp_path, build)
    return scan_contig(bam, fa, contig, CONTIGS[contig], INSERT, ExtractConfig(**cfg))


def _store(tmp_path, ev):
    w = EvidenceStoreWriter(tmp_path / "S.evidence.zarr", "S", "ref", 100)
    write_contig_evidence(w, ev)
    return EvidenceStore(tmp_path / "S.evidence.zarr")


P, R1, REV, MREV = 0x1, 0x40, 0x10, 0x20
UNMAPPED, MATE_UNMAPPED, SECONDARY, QCFAIL, DUP, SUPPL = 0x4, 0x8, 0x100, 0x200, 0x400, 0x800


def test_discordant_pairs_keep_both_strands(tmp_path):
    """pe/strand: bit 0 the recorded (leftmost) read is reverse, bit 1 its
    mate is. PE_INV lumps ++ and -- pairs; the strand tells them apart, and
    orients the inter-contig pairs, which kept no strand before."""
    def build(h):
        return [
            _read(h, 1000, flag=P | R1 | MREV, mate_pos=3000),          # DEL +/-
            _read(h, 3000, flag=P | REV, mate_pos=1000),                # its mate (not recorded again)
            _read(h, 2000, flag=P | R1 | REV, mate_pos=2300),           # DUP -/+
            _read(h, 5000, flag=P | R1, mate_pos=7000),                 # INV ++
            _read(h, 6000, flag=P | R1 | REV | MREV, mate_pos=8000),    # INV --
            _read(h, 9000, flag=P | R1 | REV, mate_tid=1, mate_pos=500),  # chr1 -> chr2, -/+
            _read(h, 9500, flag=P | R1 | MREV, mate_pos=9800),          # concordant: none
        ]

    ev = _scan(tmp_path, build)
    assert ev.pe["pos1"].tolist() == [1000, 2000, 5000, 6000, 9000]
    assert ev.pe["orient"].tolist() == [PE_DEL, PE_DUP, PE_INV, PE_INV, PE_INTER]
    assert ev.pe["strand"].tolist() == [0b10, 0b01, 0b00, 0b11, 0b01]
    assert ev.pe["strand"].dtype == np.uint8

    st = _store(tmp_path, ev)
    pe = st.pe("chr1", 0, 20_000, extra=True)
    assert pe["strand"].tolist() == [2, 1, 0, 3, 1]
    assert "strand" not in st.pe("chr1", 0, 20_000)   # callers read what they read before


@pytest.mark.parametrize("engine", ["python", "cython"])
def test_deletion_pairs_are_tested_on_the_fragment(tmp_path, engine):
    """A pair is DEL-like when its fragment (TLEN, what the insert model is fitted on)
    is beyond mu + 4 sigma (560 here), not its start-to-start span, which is shorter by
    the mate's aligned length (review C6: deletions of ~250-400 bp lost their pairs).
    Without a TLEN (0) the span stands in."""
    def build(h):
        return [
            _read(h, 10_000, flag=P | R1 | MREV, mate_pos=10_480, tlen=580),   # span 480: DEL
            _read(h, 10_480, flag=P | REV, mate_pos=10_000, tlen=-580),
            _read(h, 12_000, flag=P | R1 | MREV, mate_pos=12_420, tlen=520),   # concordant
            _read(h, 12_420, flag=P | REV, mate_pos=12_000, tlen=-520),
            _read(h, 14_000, flag=P | R1 | MREV, mate_pos=14_600),             # no TLEN, span 600
            _read(h, 16_000, flag=P | R1 | MREV, mate_pos=16_500),             # no TLEN, span 500
        ]

    ev = _scan(tmp_path, build, scan_engine=engine)
    assert ev.pe["pos1"].tolist() == [10_000, 14_000]
    assert ev.pe["orient"].tolist() == [PE_DEL, PE_DEL]


def test_older_store_has_no_strand(tmp_path):
    """A store written without the strand array (before 0.8): readers get
    the five arrays they always got, and no ``strand``."""
    w = EvidenceStoreWriter(tmp_path / "old.zarr", "S", "ref", 100)
    w.write_pe("chr1", np.array([5, 1]), np.array([900, 800]), np.zeros(2), np.zeros(2),
               np.full(2, 60))
    pe = EvidenceStore(tmp_path / "old.zarr").pe("chr1", 0, 1000, extra=True)
    assert sorted(pe) == ["mapq", "mate_tid", "orient", "pos1", "pos2"]
    assert pe["pos1"].tolist() == [1, 5]


@pytest.mark.parametrize("fmt", ["bam", "cram"])
def test_strand_same_on_cram(tmp_path, fmt):
    """The CRAM decoding options (no aux tags) keep the flags the strand comes from."""
    def build(h):
        return [_read(h, 1000, flag=P | R1 | REV | MREV, mate_pos=3000)]

    fa = _fasta(tmp_path)
    bam = _bam(tmp_path, build)
    path = bam
    if fmt == "cram":
        path = str(tmp_path / "reads.cram")
        pysam.view("-C", "-T", fa, "-o", path, bam, catch_stdout=False)
        pysam.index(path)
    ev = scan_contig(path, fa, "chr1", CONTIGS["chr1"], INSERT, ExtractConfig())
    assert ev.pe["strand"].tolist() == [3]


def test_one_end_anchored_reads(tmp_path):
    """oea/: a mapped read whose mate is unmapped, with its strand and MAPQ,
    under the filters of the discordant pairs (primary, not duplicate, not
    QC-fail, MAPQ >= min_mapq_evidence); its unmapped mate is no evidence."""
    oea = P | R1 | MATE_UNMAPPED

    def build(h):
        return [
            _read(h, 1000, flag=oea),                                  # kept, +
            _read(h, 1000, cigar=None, flag=P | UNMAPPED, mapq=0),     # its unmapped mate
            _read(h, 1500, flag=oea | REV, mapq=30),                   # kept, -
            _read(h, 2000, flag=oea, mapq=9),                          # MAPQ < 10
            _read(h, 2100, flag=oea | DUP),
            _read(h, 2200, flag=oea | SECONDARY),
            _read(h, 2300, flag=oea | SUPPL),
            _read(h, 2400, flag=oea | QCFAIL),
            _read(h, 2500, flag=MATE_UNMAPPED),                        # not paired
            _read(h, 2600, flag=P | R1 | MREV, mate_pos=2900),         # concordant pair
        ]

    ev = _scan(tmp_path, build)
    assert ev.oea["pos"].tolist() == [1000, 1500]
    assert ev.oea["strand"].tolist() == [0, 1]
    assert ev.oea["mapq"].tolist() == [60, 30]
    assert len(ev.pe["pos1"]) == 0          # nothing else moved
    st = _store(tmp_path, ev)
    got = st.oea("chr1", 1200, 20_000)
    assert got["pos"].tolist() == [1500] and got["strand"].dtype == np.uint8
    assert st.oea("chr2", 0, 10_000) is None    # never written: absent, not empty


def _seq(n, seed):
    return "".join(np.random.default_rng(seed).choice(list("ACGT"), n))


def test_cigar_insertions_and_deletion_runs(tmp_path):
    """cig_ins/: every I op >= min_cigar_ins (20) on its own, at the
    reference position of the next reference base, with its bases (the
    soft clip before it shifts the query, not the reference). cig/: each
    merged D run keeps pos and svlen (sum of D) as before, and gains its
    reference end and net length (D minus the I between its first and last D)."""
    s1, s2 = _seq(100, 1), _seq(110, 2)

    def build(h):
        return [
            _read(h, 1000, "40M25I35M", seq=s1),                 # insertion 25 at 1040
            _read(h, 1100, "10S30M22I38M", seq=s1),              # insertion 22 at 1130, query 40:62
            _read(h, 1200, "50M19I31M"),                         # 19 < 20: none
            _read(h, 1300, "20I80M"),                            # 2 ops: no walk
            _read(h, 2000, "30M40D5M10I5M20D60M", seq=s2),       # one run: 40 + 20, 10 I inside
            _read(h, 3000, "30M40D10M25I45M", seq=s2),           # I after the run: not inside
            _read(h, 4000, "20M35D40M31D50M"),                   # gap 40 > 30: two runs
            _read(h, 5000, "30M45D20M30I50M", mapq=5),            # MAPQ < 10: nothing
        ]

    ev = _scan(tmp_path, build)
    assert ev.cig_ins["pos"].tolist() == [1040, 1130, 3080]
    assert ev.cig_ins["len"].tolist() == [25, 22, 25]
    assert list(ev.cig_ins_seq) == [s1[40:65].encode(), s1[40:62].encode(), s2[40:65].encode()]
    assert ev.cig["pos"].tolist() == [2030, 3030, 4020, 4095]
    assert ev.cig["svlen"].tolist() == [60, 40, 35, 31]
    assert ev.cig["end"].tolist() == [2100, 3070, 4055, 4126]
    assert ev.cig["net"].tolist() == [50, 40, 35, 31]
    assert ev.cig["net"].dtype == np.int32

    st = _store(tmp_path, ev)
    assert sorted(st.cig("chr1", 0, 20_000)) == ["pos", "svlen"]
    cig = st.cig("chr1", 0, 20_000, extra=True)
    assert cig["end"].tolist() == [2100, 3070, 4055, 4126] and cig["net"].tolist() == [50, 40, 35, 31]
    ins = st.cig_ins("chr1", 1100, 4000)
    assert ins["pos"].tolist() == [1130, 3080]
    assert list(st.cig_ins_seqs("chr1", 1100, 4000)) == [s1[40:62].encode(), s2[40:65].encode()]
    assert st.cig_ins("chr2", 0, 10_000) is None


def test_net_length_can_be_negative(tmp_path):
    """A run with more inserted than deleted bases has a negative net length;
    min_cigar_ins is the extract config's."""
    def build(h):
        return [_read(h, 1000, "20M30D10M45I10M5D40M", seq=_seq(125, 4))]

    ev = _scan(tmp_path, build, min_cigar_ins=50)
    assert ev.cig["svlen"].tolist() == [35] and ev.cig["net"].tolist() == [-10]
    assert ev.cig["end"].tolist() == [1075]
    assert len(ev.cig_ins["pos"]) == 0          # 45 < 50
    assert len(ev.cig_ins_seq) == 0


def _aux_reads(h):
    """Three discordant pairs, and unpaired clipped reads with SA tags."""
    sa1 = "chr2,501,-,30M70S,40,0;chr1,9001,+,30M70S,20,1;"
    return [
        _read(h, 1000, flag=P | R1 | MREV, mate_pos=3000, tags=[("MQ", 37)]),   # DEL pair
        _read(h, 2000, flag=P | R1 | REV, mate_pos=2300),                     # DUP, no MQ
        _read(h, 9000, flag=P | R1, mate_tid=1, mate_pos=500, tags=[("MQ", 0)]),
        _read(h, 4000, "30S70M", flag=0, tags=[("SA", sa1)]),                 # left clip
        _read(h, 5000, "60M40S", flag=0, tags=[("SA", "chr1,12001,+,60S40M,60,1;")]),
        _read(h, 6000, "20S50M30S", flag=0, tags=[("SA", "chr2,11,+,70S30M,3,0;")]),  # right is longer
        _read(h, 7000, "25S50M25S", flag=0, tags=[("SA", "chrUn,11,-,75S25M,9,0;")]),  # tie: left
        _read(h, 8000, "10S90M", flag=0, tags=[("SA", "chr2,11,+,10M90S,60,0;")]),   # clip < 15
        _read(h, 8500, "30S70M", flag=0),                                            # no SA
        _read(h, 8700, "30S70M", flag=SUPPL, tags=[("SA", "chr2,11,+,30M70S,60,0;")]),
    ]


def test_aux_evidence_is_off_by_default(tmp_path):
    """Without extract.aux_evidence the tags are not decoded: no mate MAPQ,
    no sa/ (absent from the store, not empty)."""
    ev = _scan(tmp_path, _aux_reads)
    assert "mate_mapq" not in ev.pe and ev.sa is None
    st = _store(tmp_path, ev)
    assert "mate_mapq" not in st.pe("chr1", 0, 20_000, extra=True)
    assert st.sa("chr1", 0, 20_000) is None


@pytest.mark.parametrize("fmt", ["bam", "cram"])
def test_aux_evidence_mate_mapq_and_supplementary(tmp_path, fmt):
    """extract.aux_evidence: pe/mate_mapq from the MQ tag (255 when absent);
    sa/ holds, per primary read with an SA tag and a soft clip >= 15 bp, the
    longer clip's side and junction position (as in sr/; left on a tie) and
    the first SA alignment: contig index (-1 unknown), 0-based position,
    strand (1 = '-'), MAPQ. Same arrays from a CRAM."""
    fa = _fasta(tmp_path)
    path = _bam(tmp_path, _aux_reads)
    if fmt == "cram":
        cram = str(tmp_path / "reads.cram")
        pysam.view("-C", "-T", fa, "-o", cram, path, catch_stdout=False)
        pysam.index(cram)
        path = cram
    ev = scan_contig(path, fa, "chr1", CONTIGS["chr1"], INSERT, ExtractConfig(aux_evidence=True))
    assert ev.pe["pos1"].tolist() == [1000, 2000, 9000]
    assert ev.pe["mate_mapq"].tolist() == [37, 255, 0]
    assert ev.sa["pos"].tolist() == [4000, 5060, 6050, 7000]
    assert ev.sa["side"].tolist() == [0, 1, 1, 0]
    assert ev.sa["sa_tid"].tolist() == [1, 0, 1, -1]
    assert ev.sa["sa_pos"].tolist() == [500, 12000, 10, 10]
    assert ev.sa["sa_strand"].tolist() == [1, 0, 0, 1]
    assert ev.sa["sa_mapq"].tolist() == [40, 60, 3, 9]

    st = _store(tmp_path, ev)
    assert st.pe("chr1", 0, 20_000, extra=True)["mate_mapq"].tolist() == [37, 255, 0]
    sa = st.sa("chr1", 5000, 6999)
    assert sa["pos"].tolist() == [5060, 6050] and sa["sa_tid"].dtype == np.int32


def test_store_completion_flag(tmp_path, caplog):
    """A store is complete once its call's last step marks it; readers warn
    (once per store), never fail, on one that is not marked, or that predates
    the flag (schema < 0.8); the call reading its own store does not warn."""
    import zarr

    w = EvidenceStoreWriter(tmp_path / "a.zarr", "S", "ref", 100)
    w.set_meta(read_length=151.0)
    with caplog.at_level("WARNING"):
        st = EvidenceStore(tmp_path / "a.zarr")
        EvidenceStore(tmp_path / "a.zarr")
    assert not st.complete and st.read_length == 151.0
    assert sum("not marked complete" in r.message for r in caplog.records) == 1

    caplog.clear()
    w.set_meta(complete=True)
    with caplog.at_level("WARNING"):
        st = EvidenceStore(tmp_path / "a.zarr")
    assert st.complete and not caplog.records

    old = zarr.open_group(str(tmp_path / "b.zarr"), mode="w")
    old.attrs.update(schema_version="0.7", sample="S", reference_id="ref", bin_size=100)
    with caplog.at_level("WARNING"):
        st = EvidenceStore(tmp_path / "b.zarr")
    assert not st.complete and st.read_length is None
    assert any("without a completion flag" in r.message for r in caplog.records)

    caplog.clear()
    w2 = EvidenceStoreWriter(tmp_path / "c.zarr", "S", "ref", 100)
    with caplog.at_level("WARNING"):
        EvidenceStore(w2.path, check_complete=False)
    assert not caplog.records
