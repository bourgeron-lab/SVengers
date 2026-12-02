"""Reference-allele tracks (``ref/span``, ``ref/gap``) and all-MAPQ depth
(``depth_allmq``) of store schema 0.8: the brute-force reference
(tests/ref_tracks_bruteforce.py) checked by hand, then on simulated reads (BAM and CRAM
written with pysam): a heterozygous deletion read through clips, a short homozygous
deletion read through CIGAR deletions, an insertion, adapter clips of every length and
quality around the thresholds, clipped mates, MAPQ around 10, duplicates, QC-fail,
secondary and supplementary records, pairs across contigs, mates unmapped, contig ends,
MC/MQ tags present, absent and malformed, and a stack of reads saturating the uint8."""

from __future__ import annotations

import dataclasses
import random

import numpy as np
import pysam
import pytest
from ref_tracks_bruteforce import parse_cigar_string, ref_tracks

from svengers.config import ExtractConfig
from svengers.extract import scan
from svengers.extract.scan import scan_contig
from svengers.extract.store import InsertModel

P, PROPER, UNMAPPED, MATE_UNMAPPED = 0x1, 0x2, 0x4, 0x8
REV, MREV, R1, R2 = 0x10, 0x20, 0x40, 0x80
SECONDARY, QCFAIL, DUP, SUPPL = 0x100, 0x200, 0x400, 0x800


def _qlen(cigar: str) -> int:
    n, total = "", 0
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            if c in "MIS=X":
                total += int(n)
            n = ""
    return total


def _header(contigs: dict[str, int]) -> pysam.AlignmentHeader:
    return pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": n, "LN": length} for n, length in contigs.items()]})


def _record(h, pos, cigar="100M", flag=0, mapq=60, tid=0, mate_tid=None, mate_pos=None,
            tlen=0, qual=None, tags=(), name=None):
    a = pysam.AlignedSegment(h)
    a.query_name = name or f"r{tid}_{pos}_{flag}_{cigar}"
    a.flag = flag
    a.reference_id = tid
    a.reference_start = pos
    a.mapping_quality = mapq
    a.cigarstring = cigar
    a.next_reference_id = tid if mate_tid is None else mate_tid
    a.next_reference_start = pos if mate_pos is None else mate_pos
    a.template_length = tlen
    n = _qlen(cigar)
    a.query_sequence = "".join("ACGT"[(pos + 7 * i) % 4] for i in range(n))
    a.query_qualities = qual if qual is not None else [30] * n
    for tag, value, value_type in tags:
        a.set_tag(tag, value, value_type=value_type)
    return a


def _fasta(directory, contigs: dict[str, int], seed: int = 3) -> str:
    rng = np.random.default_rng(seed)
    fa = directory / "ref.fa"
    with open(fa, "w") as fh:
        for name, length in contigs.items():
            fh.write(f">{name}\n{''.join(rng.choice(list('ACGT'), length))}\n")
    pysam.faidx(str(fa))
    return str(fa)


def _write(directory, name, header, records, fasta, kinds=("bam", "cram")) -> dict[str, str]:
    recs = sorted(records, key=lambda a: (a.reference_id, a.reference_start))
    paths = {}
    for kind in kinds:
        path = directory / f"{name}.{kind}"
        with pysam.AlignmentFile(str(path), "wb" if kind == "bam" else "wc", header=header,
                                 reference_filename=fasta) as out:
            for a in recs:
                out.write(a)
        pysam.index(str(path))
        paths[kind] = str(path)
    return paths


def _expected(n: int, values: dict[int, int]) -> np.ndarray:
    out = np.zeros(n, np.uint8)
    for j, v in values.items():
        out[j] = v
    return out


# ---------------------------------------------------------------------------------------
# the brute force, by hand

HAND_CONTIGS = {"chr1": 10_000, "chr2": 5_000}
HAND_INSERT = InsertModel(mu=350.0, sigma=30.0, n_pairs=100_000, read_length=100.0)


def _hand_records(h):
    """Each record with what it gives (default thresholds; TLEN window 350 +- 90; a
    mate counts as clipped by the span rule at an aligned span <= 100 - 15)."""
    fr, rf = P | R1 | MREV, P | R2 | REV
    low_clip = [5] * 20 + [30] * 80
    return [
        # a concordant pair: span 1025-1075 and 1275-1325, gap 1100 and 1200
        _record(h, 1000, flag=fr, mate_pos=1250, tlen=350, tags=[("MC", "100M", "Z")]),
        _record(h, 1250, flag=rf, mate_pos=1000, tlen=-350, tags=[("MC", "100M", "Z")]),
        # a read clipped (recorded): nothing; its mate: span 2325-2375
        _record(h, 2000, "80M20S", flag=fr, mate_pos=2300, tlen=400),
        _record(h, 2300, flag=rf, mate_pos=2000, tlen=-400),
        # a clipped mate (aligned span 80): span 3025-3075, no gap
        _record(h, 3000, flag=fr, mate_pos=3270, tlen=350, tags=[("MC", "20S80M", "Z")]),
        _record(h, 3270, "20S80M", flag=rf, mate_pos=3000, tlen=-350),
        # a mate with a recorded deletion (MC only): span 3525-3575, gap 3600 and 3700
        # with the span rule, none with the MC rule
        _record(h, 3500, flag=fr, mate_pos=3750, tlen=350, tags=[("MC", "50M40D50M", "Z")]),
        # MAPQ 9: nothing; MAPQ 10: span 4525-4575, gap 4600 and 4700 (span rule; the
        # MC rule leaves it out: its mate's MQ is 5)
        _record(h, 4000, flag=fr, mapq=9, mate_pos=4250, tlen=350),
        _record(h, 4500, flag=fr, mapq=10, mate_pos=4750, tlen=350,
                tags=[("MC", "100M", "Z"), ("MQ", 5, "C")]),
        # duplicate, QC-fail, secondary, supplementary: nothing, not in depth_allmq
        _record(h, 5000, flag=fr | DUP, mate_pos=5250, tlen=350),
        _record(h, 5100, flag=fr | QCFAIL, mate_pos=5350, tlen=350),
        _record(h, 5200, flag=fr | SECONDARY, mate_pos=5450, tlen=350),
        _record(h, 5300, flag=fr | SUPPL, mate_pos=5550, tlen=350),
        # no MC: the span rule in both; span 5525-5575, gap 5600 and 5700
        _record(h, 5500, flag=fr, mate_pos=5750, tlen=350, tags=[("MQ", 60, "C")]),
        # a malformed MC: the span rule (aligned span 80: left out); span 5825-5875
        _record(h, 5800, flag=fr, mate_pos=6070, tlen=350, tags=[("MC", "*", "Z")]),
        # a deletion of 40 (recorded): nothing; of 10 (not): one block, span 6225-6275
        _record(h, 6000, "40M40D60M"),
        _record(h, 6200, "45M10D55M"),
        # an intron of 100: two blocks of 50, span 6525 and 6675
        _record(h, 6500, "50M100N50M"),
        # mate on chr2: span 7025-7075, no gap; its mate there: span 125-175 on chr2
        _record(h, 7000, flag=fr, mate_tid=1, mate_pos=100),
        _record(h, 100, flag=rf, tid=1, mate_tid=0, mate_pos=7000),
        # both forward: span 7525-7575, no gap
        _record(h, 7500, flag=P | R1, mate_pos=7750, tlen=350),
        # TLEN 500, beyond 350 + 3 x 30: span 8025-8075, no gap
        _record(h, 8000, flag=fr, mate_pos=8400, tlen=500),
        # an insertion of 25 (recorded): nothing
        _record(h, 8500, "30M25I45M"),
        # a clip of low quality (not recorded): counted, its block 8700-8780: span 8725, 8750
        _record(h, 8700, "20S80M", qual=low_clip),
        # blocks of 30 and 41 bases: none, and one grid point (9125)
        _record(h, 9000, "30M"),
        _record(h, 9105, "41M"),
        # the contig's last and first bases: span 9925-9975, and 25-75 (never 0)
        _record(h, 9900),
        _record(h, 0),
    ]


HAND_SPAN = {
    "chr1": {41: 1, 42: 1, 43: 1, 51: 1, 52: 1, 53: 1, 93: 1, 94: 1, 95: 1, 121: 1, 122: 1,
             123: 1, 141: 1, 142: 1, 143: 1, 181: 1, 182: 1, 183: 1, 221: 1, 222: 1, 223: 1,
             233: 1, 234: 1, 235: 1, 249: 1, 250: 1, 251: 1, 261: 1, 267: 1, 281: 1, 282: 1,
             283: 1, 301: 1, 302: 1, 303: 1, 321: 1, 322: 1, 323: 1, 349: 1, 350: 1, 365: 1,
             397: 1, 398: 1, 399: 1, 1: 1, 2: 1, 3: 1},
    "chr2": {5: 1, 6: 1, 7: 1},
}
HAND_GAP = {
    "span": {"chr1": {11: 1, 12: 1, 36: 1, 37: 1, 46: 1, 47: 1, 56: 1, 57: 1}, "chr2": {}},
    "mc": {"chr1": {11: 1, 12: 1, 56: 1, 57: 1}, "chr2": {}},
}
HAND_STARTS = {   # read starts counted in depth_allmq
    "chr1": [0, 1000, 1250, 2000, 2300, 3000, 3270, 3500, 4000, 4500, 5500, 5800, 6000,
             6200, 6500, 7000, 7500, 8000, 8500, 8700, 9000, 9105, 9900],
    "chr2": [100],
}


@pytest.fixture(scope="module")
def hand_files(tmp_path_factory):
    d = tmp_path_factory.mktemp("ref_tracks_hand")
    fasta = _fasta(d, HAND_CONTIGS)
    h = _header(HAND_CONTIGS)
    return _write(d, "hand", h, _hand_records(h), fasta), fasta


@pytest.mark.parametrize("rule", ["span", "mc"])
@pytest.mark.parametrize("count_depth", [True, False], ids=["cram_path", "fast_path"])
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_bruteforce_by_hand(hand_files, kind, count_depth, rule):
    paths, fasta = hand_files
    config = ExtractConfig(aux_evidence=rule == "mc", ref_gap_mate_rule=rule)
    for contig, length in HAND_CONTIGS.items():
        got = ref_tracks(paths[kind], fasta, contig, length, HAND_INSERT, config, count_depth)
        assert np.array_equal(got["span"], _expected(length // 25, HAND_SPAN[contig]))
        assert np.array_equal(got["gap"], _expected(length // 100, HAND_GAP[rule][contig]))
        bin_size = 100 if count_depth else 1000
        want = np.bincount(np.asarray(HAND_STARTS[contig]) // bin_size,
                           minlength=length // bin_size).astype(np.float32)
        assert got["depth_allmq"].dtype == np.float32
        assert np.array_equal(got["depth_allmq"], want)


def test_cigar_strings_of_the_mc_tag():
    assert parse_cigar_string("20S80M") == [(4, 20), (0, 80)]
    assert parse_cigar_string("5H10=1X3P2N") == [(5, 5), (7, 10), (8, 1), (6, 3), (3, 2)]
    for bad in ("", "*", "100", "M", "10M5", "1O0M", "10B", "1234567890M", "10m", "10M "):
        assert parse_cigar_string(bad) is None, bad
    assert parse_cigar_string("123456789M") == [(0, 123456789)]


def test_mc_rule_needs_the_aux_tags():
    with pytest.raises(ValueError, match="aux_evidence"):
        ExtractConfig(ref_gap_mate_rule="mc")
    with pytest.raises(ValueError, match="ref_gap_mate_rule"):
        ExtractConfig(ref_gap_mate_rule="tags", aux_evidence=True)
    for key, value in (("ref_span_stride", 0), ("ref_gap_stride", -1), ("ref_span_anchor", -1),
                       ("ref_span_stride", 2.5), ("ref_gap_z", -0.5)):
        with pytest.raises(ValueError, match=key):
            ExtractConfig(**{key: value})
    defaults = ExtractConfig()
    assert (defaults.ref_span_stride, defaults.ref_span_anchor, defaults.ref_gap_stride,
            defaults.ref_gap_z, defaults.ref_gap_mate_rule) == (25, 20, 100, 3.0, "span")


# ---------------------------------------------------------------------------------------
# simulated reads

SIM_CONTIGS = {"chr1": 60_000, "chr2": 20_000, "chr3": 6_000}
SIM_INSERT = InsertModel(mu=400.0, sigma=40.0, n_pairs=100_000, read_length=150.0)
READ = 150
# per contig and haplotype: a deletion ("del", start, end) or an insertion ("ins", pos, n)
EVENTS = {
    ("chr1", 0): ("del", 20_000, 21_000),       # het, read through clips
    ("chr1", 1): ("ins", 30_000, 60),           # het
    ("chr2", 0): ("del", 8_000, 8_040),         # hom, read through CIGAR deletions
    ("chr2", 1): ("del", 8_000, 8_040),
}
# the stack: identical pairs on chr3, enough to saturate both tracks
STACK = 300
STACK_POS, STACK_TLEN = 1_000, 400


def _hap_length(contig: str, hap: int) -> int:
    ev = EVENTS.get((contig, hap))
    if ev is None:
        return SIM_CONTIGS[contig]
    return SIM_CONTIGS[contig] - (ev[2] - ev[1]) if ev[0] == "del" else SIM_CONTIGS[contig] + ev[2]


def _align(contig: str, hap: int, a: int) -> tuple[int, str] | None:
    """(position, CIGAR) of the haplotype interval [a, a + READ), None when it lies inside
    an insertion."""
    b = a + READ
    ev = EVENTS.get((contig, hap))
    if ev is None:
        return a, f"{READ}M"
    if ev[0] == "del":
        _, b1, b2 = ev
        size = b2 - b1
        if b <= b1:
            return a, f"{READ}M"
        if a >= b1:
            return a + size, f"{READ}M"
        left, right = b1 - a, b - b1
        if size <= 100 and left >= 10 and right >= 10:
            return a, f"{left}M{size}D{right}M"
        return (a, f"{left}M{right}S") if left >= right else (b2, f"{left}S{right}M")
    _, at, n = ev
    if b <= at:
        return a, f"{READ}M"
    if a >= at + n:
        return a - n, f"{READ}M"
    left = max(0, at - a)
    right = max(0, b - (at + n))
    if left == 0 and right == 0:
        return None
    if left >= 10 and right >= 10:
        return a, f"{left}M{READ - left - right}I{right}M"
    return (a, f"{left}M{READ - left}S") if left >= right else (at, f"{READ - right}S{right}M")


def _ref_end(pos: int, cigar: str) -> int:
    n, total = "", 0
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            if c in "MDN=X":
                total += int(n)
            n = ""
    return pos + total


def _decorate(rng: random.Random, pos: int, cigar: str) -> tuple[int, str, list[int]]:
    """An unclipped full-length read gets, now and then, an adapter clip (lengths around
    min_clip_len, low-quality ones too), a small or large indel, an intron, =/X
    operations or a hard clip. Returns (position, CIGAR, qualities)."""
    qual = [30] * _qlen(cigar)
    if cigar != f"{READ}M":
        return pos, cigar, qual
    u = rng.random()
    if u < 0.06:
        c = rng.choice((5, 14, 15, 16, 25))
        q = [rng.choice((5, 9, 10, 30))] * c
        if rng.random() < 0.5:
            return pos + c, f"{c}S{READ - c}M", q + [30] * (READ - c)
        return pos, f"{READ - c}M{c}S", [30] * (READ - c) + q
    if u < 0.09:
        cigar = rng.choice(("70M3D80M", "60M2I88M", "50M100N100M", "50M25D100M", "50M30D100M",
                            "40M10D10M25D100M", "60M19I71M", "60M20I70M", "75=1X74=",
                            "10H140M", "140M10H", "50M10N50M30N50M"))
        return pos, cigar, [30] * _qlen(cigar)
    return pos, cigar, qual


def _mc_tag(rng: random.Random, mate_cigar: str) -> list:
    u = rng.random()
    if u < 0.85:
        return [("MC", mate_cigar, "Z")]
    if u < 0.93:
        return []
    if u < 0.97:
        return [("MC", rng.choice(("*", "150", "10M5", "1O0M", "150M ")), "Z")]
    return [("MC", 150, "i")]


def _simulated_records(seed: int = 11) -> list[pysam.AlignedSegment]:
    rng = random.Random(seed)
    h = _header(SIM_CONTIGS)
    tids = {name: i for i, name in enumerate(SIM_CONTIGS)}
    recs: list[pysam.AlignedSegment] = []
    k = 0
    for contig in SIM_CONTIGS:
        tid = tids[contig]
        for hap in (0, 1):
            hap_len = _hap_length(contig, hap)
            for _ in range(int(8 * hap_len / (2 * READ))):     # 16x in all
                k += 1
                u = rng.random()
                tlen = rng.choice((150, 260, 1_000)) if u < 0.03 else int(rng.gauss(400, 40))
                tlen = max(tlen, READ)
                if rng.random() < 0.02:                         # the contig ends
                    a = rng.choice((0, hap_len - tlen))
                else:
                    a = rng.randrange(0, hap_len - tlen + 1)
                ends = [_align(contig, hap, a), _align(contig, hap, a + tlen - READ)]
                mapqs = [60 if rng.random() < 0.85 else rng.choice((0, 5, 9, 10, 11, 30))
                         for _ in range(2)]
                extra = DUP if rng.random() < 0.04 else 0
                other = None                                    # a chimeric mate
                if rng.random() < 0.015:
                    other = rng.choice([t for t in range(len(SIM_CONTIGS)) if t != tid])
                reads = []
                for i, al in enumerate(ends):
                    if al is None:
                        reads.append(None)
                        continue
                    pos, cigar, qual = _decorate(rng, *al)
                    rtid = tid
                    if i == 1 and other is not None:
                        rtid = other
                        pos = rng.randrange(0, list(SIM_CONTIGS.values())[other] - READ)
                    reads.append((rtid, pos, cigar, qual))
                if reads[0] is None and reads[1] is None:
                    continue
                for i in (0, 1):
                    me, mate = reads[i], reads[1 - i]
                    if me is None:
                        continue
                    rtid, pos, cigar, qual = me
                    flag = P | (R1 if i == 0 else R2) | (REV if i == 1 else 0) | extra
                    if mate is None:
                        flag |= MATE_UNMAPPED
                        mtid, mpos, tl = rtid, pos, 0
                    else:
                        flag |= MREV if i == 0 else 0
                        mtid, mpos = mate[0], mate[1]
                        tl = 0
                        if mtid == rtid:
                            left = min(pos, mpos)
                            right = max(_ref_end(pos, cigar), _ref_end(mpos, mate[2]))
                            leftmost = pos < mpos or (pos == mpos and i == 0)
                            tl = (right - left) if leftmost else -(right - left)
                    if rng.random() < 0.01:
                        flag |= QCFAIL
                    tags = []
                    if mate is not None:
                        tags += _mc_tag(rng, mate[2])
                        if rng.random() < 0.85:
                            tags.append(("MQ", mapqs[1 - i], "C"))
                    recs.append(_record(h, pos, cigar, flag=flag, mapq=mapqs[i], tid=rtid,
                                        mate_tid=mtid, mate_pos=mpos, tlen=tl, qual=qual,
                                        tags=tags, name=f"s{k}"))
                    if rng.random() < 0.01:                     # a secondary copy
                        recs.append(_record(h, rng.randrange(0, SIM_CONTIGS[contig] - READ),
                                            f"{READ}M", flag=flag | SECONDARY, mapq=0, tid=tid,
                                            mate_tid=mtid, mate_pos=mpos, name=f"s{k}"))
                    if "S" in cigar and rng.random() < 0.5:     # a supplementary piece
                        recs.append(_record(h, rng.randrange(0, SIM_CONTIGS[contig] - READ),
                                            "100M50H", flag=flag | SUPPL, mapq=mapqs[i],
                                            tid=tid, mate_tid=mtid, mate_pos=mpos,
                                            name=f"s{k}"))
                if reads[0] is None or reads[1] is None:        # the unmapped read, placed
                    i = 0 if reads[0] is None else 1
                    rtid, pos = reads[1 - i][0], reads[1 - i][1]
                    flag = P | UNMAPPED | (R1 if i == 0 else R2)
                    a_ = _record(h, pos, f"{READ}M", flag=flag, mapq=0, tid=rtid,
                                 mate_pos=pos, name=f"s{k}")
                    a_.cigarstring = None
                    recs.append(a_)
    stack_tid = tids["chr3"]
    for i in range(STACK):
        mate = STACK_POS + STACK_TLEN - READ
        recs.append(_record(h, STACK_POS, flag=P | PROPER | R1 | MREV, tid=stack_tid,
                            mate_pos=mate, tlen=STACK_TLEN, tags=[("MC", f"{READ}M", "Z")],
                            name=f"stack{i}", cigar=f"{READ}M"))
        recs.append(_record(h, mate, flag=P | PROPER | R2 | REV, tid=stack_tid,
                            mate_pos=STACK_POS, tlen=-STACK_TLEN, name=f"stack{i}",
                            cigar=f"{READ}M"))
    return recs


SIM_CONFIGS = {
    "default": {},
    "mc": dict(aux_evidence=True, ref_gap_mate_rule="mc"),
    # every threshold moved, odd strides, MAPQ 0 counted
    "tight": dict(bin_size=37, fast_bin_size=333, min_mapq_evidence=0, min_clip_len=10,
                  min_clip_baseq=20.5, min_cigar_sv=10, cigar_merge_gap=0, min_cigar_ins=5,
                  ref_span_stride=7, ref_span_anchor=3, ref_gap_stride=31, ref_gap_z=1.5),
}


def sim_config(name: str) -> ExtractConfig:
    return dataclasses.replace(ExtractConfig(), **SIM_CONFIGS[name])


@pytest.fixture(scope="module")
def sim_files(tmp_path_factory):
    d = tmp_path_factory.mktemp("ref_tracks_sim")
    fasta = _fasta(d, SIM_CONTIGS)
    return _write(d, "sim", _header(SIM_CONTIGS), _simulated_records(), fasta), fasta


@pytest.fixture(scope="module")
def sim_bruteforce(sim_files):
    """The brute-force tracks of the simulated reads: {(kind, config, count_depth, contig)}."""
    paths, fasta = sim_files
    out = {}
    for kind in ("bam", "cram"):
        for name in SIM_CONFIGS:
            for count_depth in (True, False):
                for contig, length in SIM_CONTIGS.items():
                    out[kind, name, count_depth, contig] = ref_tracks(
                        paths[kind], fasta, contig, length, SIM_INSERT, sim_config(name),
                        count_depth)
    return out


def test_bruteforce_on_simulated_reads(sim_bruteforce):
    bf = sim_bruteforce
    for (kind, name, count_depth, contig), tracks in bf.items():
        # the CRAM holds the same records as the BAM
        other = bf["bam", name, count_depth, contig]
        for key in ("span", "gap", "depth_allmq"):
            assert np.array_equal(tracks[key], other[key]), (kind, name, contig, key)
    default = bf["bam", "default", True, "chr1"]
    span, gap = default["span"].astype(int), default["gap"].astype(int)
    # ~16x of 150 bp reads, about 16 x 110 / 150 = 11.7 reads span a grid point; the
    # heterozygous deletion halves them at its breakpoints, and its alt pairs (TLEN
    # ~1,400) leave the pair track there too
    assert 9 < np.median(span[100:-100]) < 14
    assert np.median(gap[10:-10]) >= 3
    assert span[20_000 // 25 : 21_000 // 25 + 1].mean() < np.median(span[100:-100]) * 0.7
    inside = gap[20_100 // 100 : 20_900 // 100]
    assert inside.mean() < np.median(gap[10:-10]) * 0.8
    # the stack saturates both tracks on chr3; nothing spans grid point 0
    stack = bf["bam", "default", True, "chr3"]
    assert stack["span"][(STACK_POS + 50) // 25] == 255
    assert stack["gap"][(STACK_POS + READ + 50) // 100] == 255
    for name in SIM_CONFIGS:
        for contig in SIM_CONTIGS:
            assert bf["bam", name, True, contig]["span"][0] == 0
    # the rules differ: the MC rule leaves out mates with a recorded deletion or insertion
    # and mates of MAPQ < 10, which the span rule does not see
    assert not np.array_equal(bf["bam", "mc", True, "chr1"]["gap"], default["gap"])
    # the all-MAPQ depth counts the MAPQ 0 reads too: more than read starts at MAPQ >= 10
    assert default["depth_allmq"].sum() > 0
    tight = bf["bam", "tight", False, "chr1"]
    assert len(tight["depth_allmq"]) == -(-SIM_CONTIGS["chr1"] // 333)
    assert len(tight["span"]) == -(-SIM_CONTIGS["chr1"] // 7)


# ---------------------------------------------------------------------------------------
# the scan against the brute force

ENGINES = ["python", "cython"]


def _scan_tracks(path, fasta, contig, length, insert, config, count_depth, engine):
    ev = scan_contig(path, fasta, contig, length, insert, config, count_depth, engine=engine)
    return {"span": ev.ref["span"], "gap": ev.ref["gap"], "depth_allmq": ev.depth_allmq}


def assert_tracks_equal(got: dict, want: dict, where) -> None:
    for key in ("span", "gap", "depth_allmq"):
        assert got[key].dtype == want[key].dtype, (where, key)
        assert got[key].shape == want[key].shape, (where, key)
        assert np.array_equal(got[key], want[key]), (where, key)


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("rule", ["span", "mc"])
@pytest.mark.parametrize("count_depth", [True, False], ids=["cram_path", "fast_path"])
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_scan_by_hand(hand_files, kind, count_depth, rule, engine):
    paths, fasta = hand_files
    config = ExtractConfig(aux_evidence=rule == "mc", ref_gap_mate_rule=rule)
    for contig, length in HAND_CONTIGS.items():
        got = _scan_tracks(paths[kind], fasta, contig, length, HAND_INSERT, config,
                           count_depth, engine)
        want = ref_tracks(paths[kind], fasta, contig, length, HAND_INSERT, config, count_depth)
        assert_tracks_equal(got, want, contig)


@pytest.mark.parametrize("engine", ENGINES)
@pytest.mark.parametrize("config", sorted(SIM_CONFIGS))
@pytest.mark.parametrize("count_depth", [True, False], ids=["cram_path", "fast_path"])
@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_scan_equals_bruteforce(sim_files, sim_bruteforce, kind, count_depth, config, engine):
    paths, fasta = sim_files
    for contig, length in SIM_CONTIGS.items():
        got = _scan_tracks(paths[kind], fasta, contig, length, SIM_INSERT, sim_config(config),
                           count_depth, engine)
        assert_tracks_equal(got, sim_bruteforce[kind, config, count_depth, contig],
                            (kind, config, contig))


def test_python_flushes(sim_files, sim_bruteforce, monkeypatch):
    """The Python loop bins by batches: flushing every few records changes nothing."""
    paths, fasta = sim_files
    monkeypatch.setattr(scan, "_DEPTH_FLUSH", 3)
    for contig, length in SIM_CONTIGS.items():
        got = _scan_tracks(paths["bam"], fasta, contig, length, SIM_INSERT,
                           sim_config("mc"), True, "python")
        assert_tracks_equal(got, sim_bruteforce["bam", "mc", True, contig], contig)


@pytest.mark.parametrize("engine", ENGINES)
def test_no_allmq_without_count_allmq(sim_files, engine):
    paths, fasta = sim_files
    ev = scan_contig(paths["bam"], fasta, "chr3", SIM_CONTIGS["chr3"], SIM_INSERT,
                     ExtractConfig(), False, engine=engine, count_allmq=False)
    assert ev.depth_allmq is None and ev.ref["span"].shape == (6_000 // 25,)


@pytest.mark.parametrize("text, expected", [
    ("150M", 0), ("15S135M", 1), ("14S136M", 0), ("135M15S", 1), ("5H15S130M", 0),
    ("50M29D100M", 0), ("50M30D100M", 1), ("50M30D", 0), ("30D50M", 0),
    ("40M10D10M25D100M", 1), ("40M10D31M25D100M", 0), ("60M20I70M", 1), ("60M19I71M", 0),
    ("60M20I", 0), ("50M100N100M", 0), ("10M15D2I3M15D100M", 1),
    ("*", -1), ("", -1), ("10M5", -1), ("1234567890M", -1), ("10B", -1), ("M", -1),
])
def test_mate_cigar_feature(text, expected):
    """The MC rule with the default thresholds (clip 15, deletion run 30 merged within
    30 bp, insertion 20), the same answer as the brute force's."""
    from ref_tracks_bruteforce import cigar_has_feature

    from svengers.extract.scan import _cigar_string_feature

    assert _cigar_string_feature(text, 15, 30, 30, 20) == expected
    cigar = parse_cigar_string(text)
    assert (-1 if cigar is None else int(cigar_has_feature(cigar, ExtractConfig()))) == expected


def test_tracks_written_to_the_store(sim_files, sim_bruteforce, tmp_path):
    """A scan worker writes ref/ with its contig's evidence; depth_allmq goes back to
    the parent with the depth."""
    import zarr

    from svengers.extract.scan import _scan_worker
    from svengers.extract.store import EvidenceStoreWriter

    paths, fasta = sim_files
    store = tmp_path / "s.zarr"
    EvidenceStoreWriter(store, "S", "ref", 100)
    ev = _scan_worker((paths["cram"], fasta, "chr1", SIM_CONTIGS["chr1"], SIM_INSERT,
                       ExtractConfig(scan_engine="python"), True, True, str(store)))
    want = sim_bruteforce["cram", "default", True, "chr1"]
    assert ev.ref is None and np.array_equal(ev.depth_allmq, want["depth_allmq"])
    g = zarr.open_group(str(store), mode="r")["chr1"]["ref"]
    for key in ("span", "gap"):
        assert g[key].dtype == np.uint8 and np.array_equal(g[key][:], want[key])


# ---------------------------------------------------------------------------------------
# the all-MAPQ bedgraph of the fast path: manifest column, call option


def test_manifest_all_mapq_bedgraph(tmp_path):
    """`manifest discover` finds <ID>.by1000.q0.bedgraph.gz beside the depth bedgraph
    (column depth_allmq_bedgraph, optional: older manifests read as before)."""
    from svengers.manifest import Manifest, discover_ghfc

    for sid, with_q0 in (("SAMPLE01", True), ("SAMPLE02", False)):
        seq = tmp_path / "samples" / sid[-1] / sid[-2] / sid / "sequences"
        seq.mkdir(parents=True)
        (seq / f"{sid}.GRCh38_GIABv3.cram").write_bytes(b"")
        (seq / f"{sid}.by1000.bedgraph.gz").write_bytes(b"")
        if with_q0:
            (seq / f"{sid}.by1000.q0.bedgraph.gz").write_bytes(b"")
    m = discover_ghfc(tmp_path / "samples")
    s1, s2 = m.samples["SAMPLE01"], m.samples["SAMPLE02"]
    assert s1.depth_allmq_bedgraph.endswith("SAMPLE01.by1000.q0.bedgraph.gz")
    assert s2.depth_allmq_bedgraph == "" and s2.depth_bedgraph.endswith(".by1000.bedgraph.gz")
    m.write(tmp_path / "m.tsv")
    header = (tmp_path / "m.tsv").read_text().splitlines()[0].split("\t")
    assert header[-1] == "depth_allmq_bedgraph"
    assert Manifest.read(tmp_path / "m.tsv").samples == m.samples
    (tmp_path / "old.tsv").write_text("sample_id\tcram\tdepth_bedgraph\nS1\tS1.cram\tS1.bg.gz\n")
    assert Manifest.read(tmp_path / "old.tsv").samples["S1"].depth_allmq_bedgraph == ""


def test_all_mapq_bedgraph_needs_the_fast_path(tmp_path):
    from svengers.call import run_call
    from svengers.config import load_config

    config = load_config(reference={"fasta": str(tmp_path / "ref.fa")})
    with pytest.raises(ValueError, match="depth-allmq-bedgraph"):
        run_call("S", tmp_path / "out", config, tmp_path / "res", cram="x.cram",
                 depth_allmq_bedgraph="x.q0.bedgraph.gz")
