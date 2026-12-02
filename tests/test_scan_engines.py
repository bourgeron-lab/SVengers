"""The compiled scan loop (extract.scan_engine = "cython", _cscan.scan_records) against
the Python loop it replaces (scan_engine = "python", scan._scan_records_py), bit for
bit: every array of ContigEvidence (values and dtype), the packed clip and insertion
sequences, the depth, the all-MAPQ depth, the reference tracks (ref/span, ref/gap), the
insert-size track and n_reads, on synthetic BAM and CRAM files written with pysam, with
the aux tags off and on (the ref/gap mate test by aligned span, and by MC/MQ tags), with
and without the read-start depth. Hand-written records reach each branch; randomized records (several seeds) mix
flags, CIGARs (S H I D N P = X, and B on BAM), qualities, sequences and tags. Inputs
the Python loop refuses must fail in the compiled loop too, with the same exception."""

from __future__ import annotations

import dataclasses
import random
import re

import numpy as np
import pysam
import pytest

from svengers.config import ExtractConfig
from svengers.extract import scan
from svengers.extract.scan import scan_contig
from svengers.extract.store import InsertModel

CONTIGS = {"chr1": 150_000, "chr2": 50_000, "chr3": 20_000}
NAMES = list(CONTIGS)
INSERT = InsertModel(mu=400.0, sigma=40.0, n_pairs=100_000, read_length=100.0)

# the thresholds' defaults, and a second set that moves every one of them (odd bin
# sizes, MAPQ 0 accepted, a narrow merge gap, a fractional clip quality)
CONFIGS = {
    "default": {},
    "tight": dict(
        bin_size=37, insert_bin_size=53, min_mapq_depth=0, min_mapq_evidence=0,
        min_clip_len=10, min_clip_baseq=20.5, min_cigar_sv=10, cigar_merge_gap=0,
        min_cigar_ins=5, max_discordant_insert=5_000, insert_z_discordant=2.5,
        fast_bin_size=333, ref_span_stride=7, ref_span_anchor=3, ref_gap_stride=31,
        ref_gap_z=1.5,
    ),
}

P, PROPER, UNMAPPED, MATE_UNMAPPED = 0x1, 0x2, 0x4, 0x8
REV, MREV, R1, R2 = 0x10, 0x20, 0x40, 0x80
SECONDARY, QCFAIL, DUP, SUPPL = 0x100, 0x200, 0x400, 0x800


# ---------------------------------------------------------------------------------------
# records and files


def _qlen(cigar: str | None) -> int:
    if not cigar:
        return 100
    n, total = "", 0
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            if c in "MIS=X":
                total += int(n)
            n = ""
    return total


def _read(header, pos, cigar="100M", flag=P | R1, mapq=60, tid=0, mate_tid=None,
          mate_pos=None, tlen=0, seq="auto", qual="auto", tags=(), name=None):
    """One record. ``seq``: "auto" (bases matching the CIGAR), None (no sequence) or a
    string; ``qual``: "auto" (40 on every base), None (missing: 0xff) or a list."""
    a = pysam.AlignedSegment(header)
    a.query_name = name or f"r{pos}_{flag}_{cigar}"
    a.flag = flag
    a.reference_id = tid
    a.reference_start = pos
    a.mapping_quality = mapq
    if cigar:
        a.cigarstring = cigar
    a.next_reference_id = tid if mate_tid is None else mate_tid
    a.next_reference_start = pos if mate_pos is None else mate_pos
    a.template_length = tlen
    n = _qlen(cigar)
    if seq == "auto":
        seq = "".join("ACGTN"[(pos + 3 * i) % 5] for i in range(n))
    if seq is not None:
        a.query_sequence = seq
        if qual == "auto":
            qual = [40] * len(seq)
        if qual is not None:
            a.query_qualities = qual
    for tag, value, value_type in tags:
        a.set_tag(tag, value, value_type=value_type)
    return a


def _header():
    return pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": n, "LN": length} for n, length in CONTIGS.items()]}
    )


def _fasta(directory):
    rng = np.random.default_rng(5)
    fa = directory / "ref.fa"
    with open(fa, "w") as fh:
        for name, length in CONTIGS.items():
            fh.write(f">{name}\n{''.join(rng.choice(list('ACGT'), length))}\n")
    pysam.faidx(str(fa))
    return str(fa)


def _write(directory, name, records, fasta, kinds=("bam", "cram")):
    """The records, sorted, as an indexed BAM and/or CRAM: {kind: path}."""
    header = _header()
    recs = sorted(
        records,
        key=lambda a: (a.reference_id if a.reference_id >= 0 else 1 << 30, a.reference_start),
    )
    paths = {}
    for kind in kinds:
        path = directory / f"{name}.{kind}"
        with pysam.AlignmentFile(
            str(path), "wb" if kind == "bam" else "wc", header=header, reference_filename=fasta
        ) as out:
            for a in recs:
                out.write(a)
        pysam.index(str(path))
        paths[kind] = str(path)
    return paths


def _scan_both(path, fasta, contig, config, count_depth):
    out = {}
    for engine in ("python", "cython"):
        out[engine] = scan_contig(
            path, fasta, contig, CONTIGS[contig], INSERT, config, count_depth, engine=engine
        )
    return out["python"], out["cython"]


def _arrays(ev) -> dict:
    """Every output of a ContigEvidence, by name (None for a group not collected)."""
    out = {"depth": ev.depth, "depth_allmq": ev.depth_allmq, "n_reads": ev.n_reads,
           "contig": ev.contig}
    for group in ("pe", "sr", "cig", "ins", "oea", "cig_ins", "sa", "ref"):
        values = getattr(ev, group)
        if values is None:
            out[group] = None
            continue
        out[group] = sorted(values)
        for key, array in values.items():
            out[f"{group}/{key}"] = array
    for group in ("sr_seq", "cig_ins_seq"):
        seqs = getattr(ev, group)
        out[f"{group}/offsets"] = seqs.offsets
        out[f"{group}/blob"] = seqs.blob
    return out


def assert_same(ev_py, ev_cy):
    a, b = _arrays(ev_py), _arrays(ev_cy)
    assert a.keys() == b.keys()
    for key in a:
        x, y = a[key], b[key]
        if isinstance(x, np.ndarray):
            assert isinstance(y, np.ndarray), key
            assert x.dtype == y.dtype, (key, x.dtype, y.dtype)
            assert x.shape == y.shape, (key, x.shape, y.shape)
            assert x.tobytes() == y.tobytes(), key      # bit for bit (float32 included)
            assert np.array_equal(x, y), key
        else:
            assert x == y, (key, x, y)


def _config(name, aux, rule="span"):
    return ExtractConfig(**CONFIGS[name], aux_evidence=aux, ref_gap_mate_rule=rule)


# the aux tags and the ref/gap mate rule: no tags; tags, mate by aligned span; tags,
# mate by MC and MQ
AUX = [(False, "span"), (True, "span"), (True, "mc")]
AUX_IDS = ["noaux", "aux", "aux_mc"]


# ---------------------------------------------------------------------------------------
# hand-written records


SA_FORMS = [
    "chr1,101,+,50M50S,60,0;",                     # the common form
    "chr2,5,-,50S50M,0,1;chr1,9,+,10M,3,0;",       # several alignments: the first
    "chrUn,1,-,10M,255,0;",                        # a contig the header lacks: -1
    "chr3,0100,+,1M,007,0;",                       # leading zeros
    "chr1,100,+,1M,1000,0;",                       # MAPQ above 255: 255
    "chr1,4294967296,+,1M,5,0;",                   # pos - 1 = the largest uint32
    "chr1,100,-,1M,5",                             # exactly five fields, no ';'
    "chr1,100,--,1M,5,0;",                         # strand other than '-': 0
    ",100,+,1M,5,0;",                              # empty name
    "chr1, 100,+,1M,5,0;",                         # what int() reads but the C parser
    "chr1,+100,+,1M, 5 ,0;",                       # leaves to Python: spaces, signs,
    "chr1,1_000,+,1M,5,0;",                        # underscores, more than 10 digits
    "chr1,100,+,1M,99999999999,0;",
    "chr2,77,+,1M,12,0;;;",
]

MC_FORMS = [
    ("100M", "Z"), ("20S80M", "Z"), ("80M20S", "Z"), ("14S86M", "Z"), ("40M40D60M", "Z"),
    ("40M10D10M25D50M", "Z"), ("30M25I45M", "Z"), ("30M19I51M", "Z"), ("50M30D", "Z"),
    ("5H15S80M", "Z"), ("10=1X89=", "Z"), ("50M100N50M", "Z"), ("*", "Z"), ("10M5", "Z"),
    ("1234567890M", "Z"), ("0123456789M", "Z"), ("10B90M", "Z"), ("1\u00e90M", "Z"),
    ("100m", "Z"), (100, "i"), ("M", "A"),
]

MQ_FORMS = [
    (0, "C"), (255, "C"), (60, "c"), (300, "s"), (254, "S"), (70_000, "i"),
    (4_000_000_000, "I"), (60.7, "f"), ("42", "Z"), ("7", "A"),
]


def _hand_records(h, bam_only: bool):
    t = 0  # chr1
    recs = []
    add = recs.append

    # filters: skipped flags (not counted), supplementary (counted, nothing else)
    for i, flag in enumerate((DUP, SECONDARY, QCFAIL, SUPPL, SUPPL | REV)):
        add(_read(h, 200 + i, "20S80M", flag=P | R1 | flag, mate_pos=5000,
                  tags=[("SA", "chr1,500,+,20M80S,60,0;", "Z"), ("MQ", 60, "C")]))
    add(_read(h, 210, "20S80M", flag=P | R1 | UNMAPPED, mate_pos=5000))
    # MAPQ around the depth (1, 0 in "tight") and evidence (10, 0) thresholds
    for i, mapq in enumerate((0, 1, 9, 10, 11, 255)):
        add(_read(h, 300 + 7 * i, "16S68M16S", flag=P | R1 | MREV, mapq=mapq,
                  mate_pos=3000 + i, tags=[("MQ", mapq, "C")]))

    # soft clips around min_clip_len (15; 10 in "tight"), hard clips outside them
    for i, cigar in enumerate((
        "9S91M", "10S90M", "11S89M", "14S86M", "15S85M", "16S84M", "86M14S", "85M15S",
        "84M16S", "5H15S80M", "80M15S5H", "5H20S60M20S5H", "20S60M20S", "100S",
        "15S", "30S70N70M", "40M30N30M30S", "15S85=", "85X15S", "3S5H90M", "90M5H3S",
    )):
        add(_read(h, 1000 + 50 * i, cigar, flag=P | R1 | MREV, mate_pos=1300 + 50 * i,
                  tlen=400))
    # clip base quality around min_clip_baseq (10.0; 20.5 in "tight")
    q_at = [10] * 15                  # mean exactly 10.0: kept
    q_below = [10] * 14 + [9]          # 149 / 15: dropped
    q_half = [20] * 7 + [21] * 8       # 20.533: kept in "tight"
    q_low_half = [20] * 8 + [21] * 7   # 20.467: dropped in "tight"
    for i, q in enumerate((q_at, q_below, q_half, q_low_half)):
        add(_read(h, 2500 + 20 * i, "15S85M", qual=q + [40] * 85))
        add(_read(h, 2510 + 20 * i, "85M15S", qual=[40] * 85 + q))
        add(_read(h, 2600 + 20 * i, "15S70M15S", qual=q + [2] * 70 + q[::-1]))
    # missing qualities (40), missing sequence (empty clip, no inserted bases)
    add(_read(h, 2700, "20S80M", qual=None))
    add(_read(h, 2710, "80M20S", seq=None))
    add(_read(h, 2720, "20S30M25I30M20S", seq=None))
    add(_read(h, 2730, "20S30M25I30M20S", qual=None))
    # a clip longer than the uint16 cliplen
    add(_read(h, 2800, "70000S100M"))
    add(_read(h, 2900, "100M66000S"))

    # CIGAR deletions (min_cigar_sv 30, merge gap 30) and insertions (min_cigar_ins 20)
    for i, cigar in enumerate((
        "40M35D60M", "40M29D60M", "40M30D60M", "40M10D5M10D5M20D40M",
        "30M31D31M31D30M", "20M20D2I3M15D50M", "20M40D10M5I50M", "10M30N20M40D20M",
        "10=1X10=35D50=", "20M25I60M", "20M19I61M", "20M20I60M", "10S20M30I20M5D20M10S",
        "5H10M2P3M31D50M5H", "50M50D", "10M50D10M", "50I50M", "10M50I", "3M1D3M",
        "25I25D25I25D50M", "10M5D1I1I1I5D10M", "15S10M40D10M15S", "1M100D1M100I1M",
        "20M10D30M10D40M", "20M10D31M10D40M", "20M15D30I15D40M",
    )):
        add(_read(h, 4000 + 200 * i, cigar, flag=P | R1 | MREV, mate_pos=4300 + 200 * i,
                  tlen=500))

    # pairs: DEL, concordant, INV ++ and --, DUP (everted), span beyond the limits
    add(_read(h, 10_000, flag=P | R1 | MREV, mate_pos=12_000, tlen=2100))
    add(_read(h, 12_000, flag=P | R2 | REV, mate_pos=10_000, tlen=-2100))
    add(_read(h, 10_100, flag=P | PROPER | R1 | MREV, mate_pos=10_400, tlen=400))
    add(_read(h, 10_200, flag=P | R1, mate_pos=13_000))
    add(_read(h, 10_300, flag=P | R1 | REV | MREV, mate_pos=13_000))
    add(_read(h, 10_400, flag=P | R1 | REV, mate_pos=10_700))
    add(_read(h, 10_500, flag=P | R1 | MREV, mate_pos=10_500 + 559))   # below 560
    add(_read(h, 10_600, flag=P | R1 | MREV, mate_pos=10_600 + 561))   # above
    add(_read(h, 10_700, flag=P | R1 | MREV, mate_pos=10_700 + 560))   # at the threshold
    add(_read(h, 10_800, flag=P | R1 | MREV, mate_pos=17_000))         # beyond 5 kb ("tight")
    # the same position: the forward read records the pair, the reverse one does not
    add(_read(h, 11_000, flag=P | R1 | MREV, mate_pos=11_000, tags=[("MQ", 33, "C")]))
    add(_read(h, 11_000, flag=P | R2 | REV, mate_pos=11_000, tags=[("MQ", 34, "C")]))
    add(_read(h, 11_100, flag=P | R1, mate_pos=11_100))
    add(_read(h, 11_100, flag=P | R2 | REV | MREV, mate_pos=11_100))
    # mates on other contigs: recorded from the lower tid; a mate without contig (-1)
    add(_read(h, 11_200, flag=P | R1 | MREV, mate_tid=1, mate_pos=100))
    add(_read(h, 11_300, flag=P | R1 | REV, mate_tid=2, mate_pos=200,
              tags=[("MQ", 17, "C")]))
    add(_read(h, 11_400, flag=P | R1, mate_tid=-1, mate_pos=-1))
    add(_read(h, 300, flag=P | R2 | REV, tid=1, mate_tid=0, mate_pos=11_200))
    add(_read(h, 400, flag=P | R2, tid=1, mate_tid=2, mate_pos=300))
    add(_read(h, 500, flag=P | R2 | MREV, tid=2, mate_tid=1, mate_pos=400))
    # one end anchored (both strands), unpaired reads with mate fields
    add(_read(h, 11_500, flag=P | R1 | MATE_UNMAPPED))
    add(_read(h, 11_510, flag=P | R1 | MATE_UNMAPPED | REV | MREV, mapq=9))
    add(_read(h, 11_520, flag=P | PROPER | R1 | MATE_UNMAPPED, tlen=300))
    add(_read(h, 11_520, "100M", flag=P | R2 | UNMAPPED, mapq=0))
    add(_read(h, 11_600, flag=0, mate_pos=20_000))
    add(_read(h, 11_610, flag=REV | MREV | MATE_UNMAPPED, mate_pos=20_000))

    # insert-size track: template lengths at the limits, both contig ends
    for i, tlen in enumerate((0, 1, 2, 99_999, 100_000, -300, 401, 99_998)):
        add(_read(h, 12_500 + 10 * i, flag=P | PROPER | R1 | MREV, mate_pos=12_600, tlen=tlen))
    add(_read(h, 0, "1M", flag=P | PROPER | R1 | MREV, mate_pos=0, tlen=1))
    add(_read(h, 0, "30S70M", flag=P | PROPER | R1 | MREV, mate_pos=0, tlen=99))
    add(_read(h, CONTIGS["chr1"] - 1, "1M", flag=P | PROPER | R1, tlen=1))
    add(_read(h, CONTIGS["chr1"] - 60, "60M40S", flag=P | PROPER | R1, tlen=101))
    add(_read(h, CONTIGS["chr1"] - 50, "100M", flag=P | R1 | MREV,
              mate_pos=CONTIGS["chr1"] - 1))

    # aux: MQ in every form, SA in its forms, on clipped reads (left, right, tie)
    for i, (value, value_type) in enumerate(MQ_FORMS):
        add(_read(h, 13_000 + 10 * i, flag=P | R1 | MREV, mate_pos=15_000,
                  tags=[("XA", "chr2,+1,100M,0;", "Z"), ("MQ", value, value_type)]))
        add(_read(h, 13_005 + 10 * i, flag=P | R1 | MATE_UNMAPPED,
                  tags=[("MQ", value, value_type)]))
    add(_read(h, 13_200, flag=P | R1 | REV, mate_pos=13_500))   # no MQ: 255
    for i, sa in enumerate(SA_FORMS):
        for j, cigar in enumerate(("30S70M", "70M30S", "20S60M20S", "16S70M14S", "100M",
                                   "10S80M10S")):
            # tags of every type before the SA: the C reader walks past them
            tags = [("AS", 77, "i"), ("XB", [1, -2, 3], None), ("XF", 1.5, "f"),
                    ("XC", "q", "A"), ("XH", "1AE3", "H"), ("XS", [300, 2], None)]
            if bam_only:
                tags.append(("XD", 2.25, "d"))
            add(_read(h, 14_000 + 100 * i + 10 * j, cigar, flag=P | R1 | MREV,
                      mate_pos=14_000 + 100 * i + 10 * j + 300,
                      tags=[*tags, ("SA", sa, "Z"), ("MQ", 60, "C")]))
    add(_read(h, 16_000, "30S70M", tags=[("SA", "chr1,100,+,30S70M,60,0;", "Z")], seq=None))
    add(_read(h, 16_010, "30S70M", flag=SUPPL, tags=[("SA", "chr1,1,+,1M,60,0;", "Z")]))

    # concordant FR pairs for ref/gap: TLEN around 400 +- 3 x 40 (and 1.5 x 40 in
    # "tight"), the mate's aligned span around 100 - 15 (- 10), MC and MQ in their forms
    for i, tlen in enumerate((279, 280, 339, 340, 400, 460, 461, 520, 521)):
        for j, mate_span in enumerate((84, 85, 86, 89, 90, 91, 100)):
            pos = 18_000 + 1_000 * i + 100 * j
            add(_read(h, pos, flag=P | R1 | MREV, mate_pos=pos + tlen - mate_span, tlen=tlen,
                      tags=[
                            ("MC", *MC_FORMS[(i + j) % len(MC_FORMS)]),
                            ("MQ", *MQ_FORMS[(i * 7 + j) % 5])]))
    for i, (value, value_type) in enumerate(MC_FORMS):
        pos = 28_000 + 400 * i
        add(_read(h, pos, flag=P | PROPER | R1 | MREV, mate_pos=pos + 250, tlen=350,
                  tags=[("MC", value, value_type)]))
        add(_read(h, pos + 250, flag=P | PROPER | R2 | REV, mate_pos=pos, tlen=-350,
                  tags=[("MC", "100M", "Z")]))
    # reads spanning grid points, in blocks split by long D, N and I operations, at the
    # contig's ends; a stack saturating ref/span and ref/gap
    for i, cigar in enumerate(("41M", "40M", "47M", "20M29D21M", "20M30N21M", "20M19I21M",
                               "20M20I21M", "10M5I10M5I10M", "5S41M5S", "3=1X40=",
                               "41M1P2M", "2H41M2H")):
        add(_read(h, 37_000 + 77 * i, cigar, flag=0))
    add(_read(h, 0, "100M", flag=P | R1 | MREV, mate_pos=200, tlen=300))
    add(_read(h, CONTIGS["chr1"] - 100, "100M", flag=0))
    add(_read(h, CONTIGS["chr1"] - 300, "100M", flag=P | R1 | MREV,
              mate_pos=CONTIGS["chr1"] - 100, tlen=300))
    for i in range(300):
        add(_read(h, 39_000, flag=P | PROPER | R1 | MREV, mate_pos=39_300, tlen=400,
                  name=f"stack{i}"))

    if bam_only:
        # what the CRAM writer refuses: a mapped record without CIGAR, a B operation
        add(_read(h, 17_000, None, flag=P | R1 | MREV, mate_pos=17_300))
        add(_read(h, 17_010, "20S10M2B10M20S", flag=P | R1 | MREV, mate_pos=17_300))
        add(_read(h, 17_020, "10M40D10M2B30M", flag=P | R1 | MREV, mate_pos=17_300))
    for a in recs:
        if a.reference_id == t and a.reference_start >= CONTIGS["chr1"]:
            raise AssertionError("a hand-written record outside chr1")
    return recs


@pytest.fixture(scope="module")
def hand_files(tmp_path_factory):
    d = tmp_path_factory.mktemp("engines_hand")
    fasta = _fasta(d)
    h = _header()
    paths = _write(d, "hand", _hand_records(h, bam_only=True), fasta, kinds=("bam",))
    paths.update(_write(d, "hand", _hand_records(h, bam_only=False), fasta, kinds=("cram",)))
    return paths, fasta


@pytest.mark.parametrize("contig", NAMES)
@pytest.mark.parametrize("config", sorted(CONFIGS))
@pytest.mark.parametrize("aux, rule", AUX, ids=AUX_IDS)
@pytest.mark.parametrize("count_depth", [True, False], ids=["cram_path", "fast_path"])
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_hand_written_records(hand_files, kind, count_depth, aux, rule, config, contig):
    paths, fasta = hand_files
    ev_py, ev_cy = _scan_both(paths[kind], fasta, contig, _config(config, aux, rule),
                              count_depth)
    assert_same(ev_py, ev_cy)
    if contig == "chr1" and config == "default":
        # the branches the records are meant to reach did produce rows
        assert ev_py.n_reads > 200
        for group, key in (("pe", "pos1"), ("sr", "pos"), ("cig", "pos"), ("oea", "pos"),
                           ("cig_ins", "pos")):
            assert len(getattr(ev_py, group)[key]) > 0, group
        assert set(ev_py.pe["orient"].tolist()) == {0, 1, 2, 3}
        assert ev_py.sr["cliplen"].max() == 65535
        assert ev_py.ref["span"].max() == 255 and ev_py.ref["gap"].max() == 255
        assert ev_py.depth_allmq.sum() > ev_py.n_reads / 2
        assert (ev_py.ins["n"] > 0).sum() > 3
        if count_depth:
            assert ev_py.depth.sum() > 0
        else:
            assert len(ev_py.depth) == 0
        if aux:
            assert len(ev_py.sa["pos"]) > 50
            assert -1 in ev_py.sa["sa_tid"].tolist()
            assert {255, 60, 42, 7}.issubset(set(ev_py.pe["mate_mapq"].tolist()))
        else:
            assert ev_py.sa is None and "mate_mapq" not in ev_py.pe


def test_flushes_of_the_python_buffers(hand_files, monkeypatch):
    """The Python loop bins read starts and template midpoints by batches; flushing
    after every few records changes nothing, and the compiled loop has no batches."""
    paths, fasta = hand_files
    config = _config("default", True, "mc")
    reference = scan_contig(paths["bam"], fasta, "chr1", CONTIGS["chr1"], INSERT, config,
                            engine="cython")
    monkeypatch.setattr(scan, "_DEPTH_FLUSH", 3)
    monkeypatch.setattr(scan, "_INSERT_FLUSH", 2)
    flushed = scan_contig(paths["bam"], fasta, "chr1", CONTIGS["chr1"], INSERT, config,
                          engine="python")
    assert_same(flushed, reference)


# ---------------------------------------------------------------------------------------
# randomized records

OPS_ALL = "MIDNSHP=X"


def _random_cigar(rng: random.Random, allow_b: bool) -> str | None:
    ops = OPS_ALL + ("B" if allow_b else "")
    n = rng.choice([1, 2, 3, 3, 4, 5, 6, 8, 12])
    lengths = [1, 2, 5, 9, 10, 11, 14, 15, 16, 19, 20, 21, 29, 30, 31, 45, 60]
    parts = []
    for i in range(n):
        if i in (0, n - 1) and rng.random() < 0.35:
            op = "S"
        else:
            op = rng.choice(ops)
        parts.append(f"{rng.choice(lengths)}{op}")
    if rng.random() < 0.15:
        parts.insert(0, f"{rng.choice((1, 5))}H")
    if rng.random() < 0.15:
        parts.append(f"{rng.choice((1, 5))}H")
    cigar = "".join(parts)
    if _qlen(cigar) == 0:        # a record needs a query base to carry a sequence
        cigar += "1M"
    return cigar


def _random_tags(rng: random.Random, bam: bool):
    tags = []
    pool = [("AS", rng.randrange(0, 200), "i"), ("XA", "chr2,+5,10M,0;", "Z"),
            ("XB", [rng.randrange(-5, 5) for _ in range(rng.randrange(0, 4))] or [0], None),
            ("XF", rng.random(), "f"), ("XC", "z", "A"), ("XH", "BEEF", "H")]
    if bam:
        pool.append(("XD", rng.random(), "d"))
    rng.shuffle(pool)
    tags.extend(pool[: rng.randrange(0, len(pool) + 1)])
    if rng.random() < 0.7:
        value, value_type = rng.choice(MQ_FORMS)
        tags.insert(rng.randrange(0, len(tags) + 1), ("MQ", value, value_type))
    if rng.random() < 0.5:
        tags.insert(rng.randrange(0, len(tags) + 1), ("SA", rng.choice(SA_FORMS), "Z"))
    if rng.random() < 0.7:
        if rng.random() < 0.5:
            mc = rng.choice(MC_FORMS)
        else:
            mc = (_random_cigar(rng, allow_b=False), "Z")
        tags.insert(rng.randrange(0, len(tags) + 1), ("MC", *mc))
    return tags


def _random_records(seed: int, n: int, bam: bool):
    rng = random.Random(seed)
    h = _header()
    recs = []
    for i in range(n):
        tid = rng.choice((0, 0, 0, 1, 2))
        length = CONTIGS[NAMES[tid]]
        pos = rng.choice((0, 1, length - 1, length - 2)) if rng.random() < 0.02 \
            else rng.randrange(0, length)
        flag = 0
        if rng.random() < 0.85:
            flag |= P
            flag |= PROPER if rng.random() < 0.5 else 0
            flag |= MATE_UNMAPPED if rng.random() < 0.08 else 0
            flag |= MREV if rng.random() < 0.5 else 0
            flag |= R1 if rng.random() < 0.5 else R2
        flag |= REV if rng.random() < 0.5 else 0
        for bit, p in ((UNMAPPED, 0.03), (SECONDARY, 0.04), (QCFAIL, 0.03), (DUP, 0.05),
                       (SUPPL, 0.05)):
            flag |= bit if rng.random() < p else 0
        cigar = _random_cigar(rng, allow_b=bam)
        if bam and rng.random() < 0.02:
            cigar = None
        mate_tid = rng.choice((tid, tid, tid, 0, 1, 2, -1))
        if mate_tid == -1:
            mate_pos = -1
        elif rng.random() < 0.1:
            mate_pos = pos
        else:
            mate_pos = rng.randrange(0, CONTIGS[NAMES[mate_tid]])
        tlen = rng.choice((0, 1, 2, -1, -400, 99_999, 100_000, 100_001, 350, 400, 450,
                           279, 280, 339, 340, 460, 461, 520, 521,
                           rng.randrange(-100_000, 100_000)))
        if 0 < tlen < 100_000:
            tlen = min(tlen, 2 * (length - 1 - pos))   # midpoint within the contig
        if mate_tid == tid and rng.random() < 0.3:
            # a mate where TLEN puts it, its aligned span around the ref/gap span rule
            mate_pos = max(0, pos + tlen - rng.choice((84, 85, 86, 89, 90, 91, 100, 150)))
        mode = rng.random()
        seq = "auto" if mode < 0.9 else None
        qual = "auto"
        if mode < 0.5:
            qual = [rng.randrange(0, 42) for _ in range(_qlen(cigar))]
        elif mode < 0.6:
            qual = None
        recs.append(_read(
            h, pos, cigar, flag=flag, mapq=rng.choice((0, 1, 5, 9, 10, 11, 20, 60, 254, 255)),
            tid=tid, mate_tid=mate_tid, mate_pos=mate_pos, tlen=tlen, seq=seq, qual=qual,
            tags=_random_tags(rng, bam), name=f"q{seed}_{i}",
        ))
    for i in range(20):  # unplaced unmapped reads, at the end of the file
        a = pysam.AlignedSegment(h)
        a.query_name = f"u{seed}_{i}"
        a.flag = P | UNMAPPED | MATE_UNMAPPED
        a.reference_id = a.next_reference_id = -1
        a.reference_start = a.next_reference_start = -1
        a.query_sequence = "ACGT" * 25
        recs.append(a)
    return recs


SEEDS = [1, 2, 3, 4, 5]


@pytest.fixture(scope="module")
def random_files(tmp_path_factory):
    d = tmp_path_factory.mktemp("engines_random")
    fasta = _fasta(d)
    files = {}
    for seed in SEEDS:
        files[seed] = _write(d, f"bam{seed}", _random_records(seed, 8_000, bam=True), fasta,
                             kinds=("bam",))
        files[seed].update(_write(d, f"cram{seed}", _random_records(seed, 8_000, bam=False),
                                  fasta, kinds=("cram",)))
    return files, fasta


@pytest.mark.parametrize("seed", SEEDS)
@pytest.mark.parametrize("aux, rule", AUX, ids=AUX_IDS)
@pytest.mark.parametrize("count_depth", [True, False], ids=["cram_path", "fast_path"])
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_random_records(random_files, kind, count_depth, aux, rule, seed):
    files, fasta = random_files
    config = _config("tight" if seed % 2 else "default", aux, rule)
    for contig in NAMES:
        ev_py, ev_cy = _scan_both(files[seed][kind], fasta, contig, config, count_depth)
        assert_same(ev_py, ev_cy)
        if contig == "chr1":
            assert ev_py.n_reads > 3_000
            assert len(ev_py.sr["pos"]) > 100 and len(ev_py.cig["pos"]) > 10
            if aux:
                assert len(ev_py.sa["pos"]) > 50


# ---------------------------------------------------------------------------------------
# inputs the Python loop refuses


def _one_file(tmp_path, records, kind="bam"):
    fasta = _fasta(tmp_path)
    return _write(tmp_path, "one", records, fasta, kinds=(kind,))[kind], fasta


def _same_failure(path, fasta, contig, config, contig_length=None):
    errors = {}
    for engine in ("python", "cython"):
        with pytest.raises(Exception) as info:
            scan_contig(path, fasta, contig, contig_length or CONTIGS[contig], INSERT,
                        config, engine=engine)
        errors[engine] = info.type
    assert errors["python"] is errors["cython"], errors
    return errors["python"]


@pytest.mark.parametrize(
    "tags, expected",
    [
        ([("MQ", -3, "c")], OverflowError),          # array('B') refuses a negative MAPQ
        ([("MQ", float("nan"), "f")], ValueError),   # int(nan)
        ([("MQ", "abc", "Z")], ValueError),
        ([("MQ", [1, 2], None)], ValueError),        # int(array) reads its bytes
    ],
)
def test_bad_mate_mapq_fails_in_both(tmp_path, tags, expected):
    h = _header()
    path, fasta = _one_file(tmp_path, [_read(h, 100, flag=P | R1, mate_pos=5000, tags=tags)])
    assert _same_failure(path, fasta, "chr1", ExtractConfig(aux_evidence=True)) is expected


@pytest.mark.parametrize(
    "tags, expected",
    [
        ([("MQ", float("nan"), "f")], ValueError),
        ([("MQ", "abc", "Z")], ValueError),
        ([("MQ", [1, 2], None)], ValueError),
    ],
)
def test_bad_mate_mapq_of_a_reference_pair_fails_in_both(tmp_path, tags, expected):
    """The MC rule of ref/gap reads the MQ tag of concordant pairs too."""
    h = _header()
    path, fasta = _one_file(tmp_path, [_read(h, 100, flag=P | R1 | MREV, mate_pos=400,
                                             tlen=400, tags=tags)])
    config = ExtractConfig(aux_evidence=True, ref_gap_mate_rule="mc")
    assert _same_failure(path, fasta, "chr1", config) is expected


def test_odd_mate_mapq_of_a_reference_pair(tmp_path):
    """MQ forms the C reader leaves to Python (negative, float, string) give the same
    ref/gap in both engines."""
    h = _header()
    recs = [_read(h, 100 + 1_000 * i, flag=P | R1 | MREV, mate_pos=400 + 1_000 * i, tlen=400,
                  tags=[("MQ", value, value_type), ("MC", "100M", "Z")])
            for i, (value, value_type) in enumerate(
                [(-3, "c"), (9.9, "f"), (10.5, "f"), ("10", "Z"), ("9", "A"), (-70_000, "i")])]
    path, fasta = _one_file(tmp_path, recs)
    config = ExtractConfig(aux_evidence=True, ref_gap_mate_rule="mc")
    ev_py, ev_cy = _scan_both(path, fasta, "chr1", config, True)
    assert_same(ev_py, ev_cy)
    assert ev_py.ref["gap"].sum() == 4    # MQ 10 (10.5 and "10") over two grid points each


@pytest.mark.parametrize(
    "sa, expected",
    [
        ("chr1,100,+", ValueError),                     # fewer than five fields
        ("chr1,100,+,1M", ValueError),
        ("chr1,0,+,1M,5,0;", OverflowError),            # pos - 1 = -1 into array('I')
        ("chr1,x,+,1M,5,0;", ValueError),
        ("chr1,100,+,1M,-5,0;", OverflowError),         # negative MAPQ into array('B')
        ("chr1,4294967298,+,1M,5,0;", OverflowError),
        ("ch;r1,100,+,1M,5,0;", ValueError),
    ],
)
def test_bad_sa_fails_in_both(tmp_path, sa, expected):
    h = _header()
    path, fasta = _one_file(tmp_path, [_read(h, 100, "30S70M", tags=[("SA", sa, "Z")])])
    assert _same_failure(path, fasta, "chr1", ExtractConfig(aux_evidence=True)) is expected


def test_read_outside_the_depth_bins_fails_in_both(tmp_path):
    h = _header()
    path, fasta = _one_file(tmp_path, [_read(h, 30_000)])
    assert _same_failure(path, fasta, "chr1", ExtractConfig(), contig_length=20_000) \
        is ValueError


def test_template_midpoint_outside_the_track_fails_in_both(tmp_path):
    h = _header()
    pos = CONTIGS["chr1"] - 100
    path, fasta = _one_file(tmp_path, [_read(h, pos, flag=P | PROPER | R1, tlen=5_000)])
    assert _same_failure(path, fasta, "chr1", ExtractConfig()) is IndexError


# ---------------------------------------------------------------------------------------
# the switch


def test_default_engine_is_cython(hand_files, monkeypatch):
    paths, fasta = hand_files
    assert ExtractConfig().scan_engine == "cython"
    calls = []
    original = scan.cscan.scan_records

    def spy(*args):
        calls.append(args[1])
        return original(*args)

    monkeypatch.setattr(scan.cscan, "scan_records", spy)
    ev = scan_contig(paths["bam"], fasta, "chr3", CONTIGS["chr3"], INSERT, ExtractConfig())
    assert calls == ["chr3"]
    python = scan_contig(paths["bam"], fasta, "chr3", CONTIGS["chr3"], INSERT,
                         ExtractConfig(scan_engine="python"))
    assert calls == ["chr3"]   # the Python engine does not call the compiled loop
    assert_same(python, ev)


def test_engine_names_are_checked():
    with pytest.raises(ValueError, match="scan_engine"):
        ExtractConfig(scan_engine="rust")
    config = dataclasses.replace(ExtractConfig(), aux_evidence=True)
    with pytest.raises(ValueError, match="scan_engine"):
        scan_contig("unused.bam", "unused.fa", "chr1", 1000, INSERT, config, engine="C")


def test_engine_from_toml_and_cli(tmp_path):
    from typer.testing import CliRunner

    from svengers.cli import app
    from svengers.config import load_config

    toml = tmp_path / "s.toml"
    toml.write_text('[extract]\nscan_engine = "python"\n')
    assert load_config(toml).extract.scan_engine == "python"
    # plain, wide output: on CI (GitHub Actions) typer's rich formatting adds colour codes
    # and a narrow box that split the option name
    env = {"NO_COLOR": "1", "TERM": "dumb", "COLUMNS": "200", "_TYPER_FORCE_DISABLE_TERMINAL": "1"}
    result = CliRunner().invoke(app, ["call", "--sample", "S", "--out-dir", str(tmp_path / "o"),
                                      "--scan-engine", "fortran"], env=env)
    assert result.exit_code != 0
    output = re.sub(r"\x1b\[[0-9;]*m", "", result.output)
    assert "--scan-engine" in output
