"""Insertion calling from the evidence store (svengers.ins)."""

import gzip

import numpy as np
import pysam

from svengers import ins
from svengers.cohort.genotyper import InsGenotyper
from svengers.cohort.merge import MemberCall, cluster_calls, read_sample_calls, run_merge
from svengers.extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP, EvidenceStore, EvidenceStoreWriter
from svengers.genotype.clipverify import encode
from svengers.reference import Contig
from svengers.vcfout import info_one, span, sv_record

CONTIG, LENGTH = "chrT", 20_000
P, SIZE = 10_000, 300            # SIZE novel bases inserted before ref[P]
STRIDE = 25


def _seq(n, seed):
    rng = np.random.default_rng(seed)
    return rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), n).tobytes()


def _ref():
    return _seq(LENGTH, 7)


def _clips(ref, inserted, p=P, n=6, tsd=0, noise=False):
    """Reads across an insertion: left-flank reads end at p + tsd clipped on their right (the clip starts
    with the inserted bases), right-flank reads start at p clipped on their left (the clip ends with them).
    ``noise``: unrelated clip sequences instead."""
    out = []
    for k in range(n):
        L = 30 + 12 * k
        r = _seq(L, 100 + k) if noise else (inserted + ref[p:])[:L]
        lft = _seq(L, 200 + k) if noise else (ref[:p + tsd] + inserted)[-L:]
        out.append((p + tsd, SR_RIGHT_CLIP, r))
        out.append((p, SR_LEFT_CLIP, lft))
    return out


def _store(tmp_path, clips=(), span_reads=10, name="S", ref_tracks=True):
    w = EvidenceStoreWriter(tmp_path / f"{name}.evidence.zarr", sample=name, reference_id="x", bin_size=1000)
    meta = {"insert_mu": 350.0, "insert_sigma": 50.0, "coverage": 30.0, "read_length": 150.0}
    if ref_tracks:
        meta.update(ref_span_stride=STRIDE, ref_gap_stride=100)
    w.set_meta(**meta)
    clips = sorted(clips, key=lambda c: c[0]) or [(100, SR_LEFT_CLIP, b"ACGT" * 5)]
    w.write_sr(CONTIG, np.array([c[0] for c in clips], dtype=np.int64),
               np.array([c[1] for c in clips], dtype=np.int64), np.full(len(clips), 60),
               np.array([len(c[2]) for c in clips], dtype=np.int64), [c[2] for c in clips])
    if ref_tracks:
        w.write_ref(CONTIG, span=np.full(LENGTH // STRIDE, span_reads), gap=np.full(LENGTH // 100, 10))
    return EvidenceStore(tmp_path / f"{name}.evidence.zarr")


def _fasta(tmp_path, ref):
    fa = tmp_path / "ref.fa"
    fa.write_text(f">{CONTIG}\n{ref.decode()}\n")
    pysam.faidx(str(fa))
    return str(fa)


def test_agreement_and_rejoin():
    ref = _ref()
    inserted = _seq(SIZE, 3)
    same = [ins.kmers(encode(inserted[k:k + 60])) for k in range(0, 40, 10)]
    other = [ins.kmers(encode(_seq(60, s))) for s in range(4)]
    assert ins.agreement(same) == 1.0 and ins.agreement(other) == 0.0
    ref_e = encode(ref)
    idx = ins.kmer_index(ref_e, P - 200, P + 200)
    short = _seq(70, 5)   # a 70 bp insertion: right clips read it, then rejoin ref[P..]
    assert ins.rejoin(encode(short + ref[P:P + 40]), P, idx, True) == 70
    assert ins.rejoin(encode(ref[P - 40:P] + short), P, idx, False) == 70
    assert ins.rejoin(encode(inserted[:100]), P, idx, True) == -1


def test_novel_insertion_is_called_and_passes(tmp_path):
    ref = _ref()
    st = _store(tmp_path, _clips(ref, _seq(SIZE, 3), tsd=8))
    calls = ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG])
    assert len(calls) == 1
    c = calls[0]
    assert c.pos == P and c.gap == 8 and c.n_l == 6 and c.n_r == 6
    assert c.length_min and c.length == 90          # longest clip: SIZE is beyond any read here
    assert not c.filters and c.gt in ("0/1", "1/1")


def test_short_insertion_gets_its_length_from_rejoining_clips(tmp_path):
    ref = _ref()
    st = _store(tmp_path, _clips(ref, _seq(60, 3)))
    calls = ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG])
    assert len(calls) == 1 and not calls[0].length_min and abs(calls[0].length - 60) <= 2


def _rc(s):
    return s.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]


def test_alu_insertion_gets_its_length_from_the_consensus(tmp_path):
    """Clips (<= 90 bp) shorter than the Alu: mapped to the AluY consensus, both orientations, full
    length or 5'-truncated; the length includes the target-site duplication."""
    body = ins.ALUY.rstrip("A").encode()
    ref = _ref()
    for k, (alu, size) in enumerate([
        (body + b"A" * 25, 281 + 25),                 # full length, poly-A 25
        (_rc(body + b"A" * 15), 281 + 15),            # reverse complement, poly-T 15
        (body[100:] + b"A" * 20, 181 + 20),           # 5'-truncated by 100 bp
    ]):
        st = _store(tmp_path, _clips(ref, alu, tsd=12), name=f"S{k}")
        (c,) = ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG])
        assert c.length_alu and not c.length_min and abs(c.length - (size + 12)) <= 3, (k, c.length)


def test_alu_length_needs_the_5prime_end():
    body = ins.ALUY.rstrip("A").encode()
    polya_side = [(encode(body[-60:] + b"A" * 20), 0)]   # left clips: Alu 3' end and poly-A
    novel = [(encode(_seq(80, 9)), 0)]
    assert ins.alu_length(novel, polya_side) == -1      # the right clips do not read the Alu 5' end
    assert ins.alu_length(novel, novel) == -1
    assert ins.alu_length([(encode(body[:80]), 0)], []) == 281 + ins.ALU_POLYA


def test_small_insertion_and_noise_are_not_reported(tmp_path):
    ref = _ref()
    fa = _fasta(tmp_path, ref)
    assert ins.scan_sample(_store(tmp_path, _clips(ref, _seq(20, 3)), name="A"), fa, [CONTIG]) == []
    assert ins.scan_sample(_store(tmp_path, _clips(ref, b"", noise=True), name="B"), fa, [CONTIG]) == []


def test_low_allele_fraction_is_filtered(tmp_path):
    ref = _ref()
    # 12 clipped reads against 25 spanning: AF 12 / 62 = 0.19, kept but not PASS
    st = _store(tmp_path, _clips(ref, _seq(SIZE, 3)), span_reads=25)
    calls = ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG])
    assert len(calls) == 1 and calls[0].filters == ["InsLowAF"]
    # 12 against 40: AF 0.13, not written
    st = _store(tmp_path, _clips(ref, _seq(SIZE, 3)), span_reads=40, name="T")
    assert ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG]) == []


def test_store_without_reference_tracks_uses_the_coverage(tmp_path):
    ref = _ref()
    st = _store(tmp_path, _clips(ref, _seq(SIZE, 3), n=12), ref_tracks=False)
    calls = ins.scan_sample(st, _fasta(tmp_path, ref), [CONTIG])
    assert len(calls) == 1 and calls[0].span == 20.0   # 30x, reads spanning by 25 bp: 30 x 100 / 150


def test_genotype_follows_the_evidence():
    assert ins.genotype({"n_l": 0, "n_r": 1, "span": 20})[0] == "0/0"
    assert ins.genotype({"n_l": 6, "n_r": 6, "span": 12})[0] == "0/1"
    assert ins.genotype({"n_l": 12, "n_r": 12, "span": 1})[0] == "1/1"


def test_rq_is_the_quality_of_the_carrier_status():
    # a well-supported het: unsure between 0/1 and 1/1 (low GQ), sure it is a carrier (high RQ)
    gt, gq, rq, _ = ins.genotype({"n_l": 8, "n_r": 8, "span": 10})
    assert gt == "0/1" and gq < 20 <= rq
    gt, gq, rq, _ = ins.genotype({"n_l": 12, "n_r": 12, "span": 5})
    assert gq < 10 and rq >= 30
    # a 0/0: RQ is the confidence in 0/0, as for the other SV types
    gt, gq, rq, _ = ins.genotype({"n_l": 0, "n_r": 0, "span": 15})
    assert gt == "0/0" and rq == gq >= 30
    # a sample whose own call nominated the site keeps a carrier genotype, with a low RQ
    gt, gq, rq, _ = ins.genotype({"n_l": 0, "n_r": 1, "span": 20}, carrier=True)
    assert gt in ("0/1", "1/1") and rq < 10


def test_vcf_round_trip_merge_and_forced_genotype(tmp_path):
    ref = _ref()
    fa = _fasta(tmp_path, ref)
    paths = []
    for k, name in enumerate(("S1", "S2")):
        d = tmp_path / name
        d.mkdir()
        st = _store(d, _clips(ref, _seq(SIZE, 3), p=P + 3 * k), name=name)
        out = str(d / f"{name}.ins.vcf.gz")
        ins.write_vcf(ins.scan_sample(st, fa, [CONTIG]), name, fa, out)
        paths.append(out)
    with pysam.VariantFile(paths[0]) as vf:
        r = next(iter(vf))
    assert r.info["SVTYPE"] == "INS" and r.pos == P and r.stop == P and info_one(r, "SVLEN") == 90
    assert r.info["INS_LEN_MIN"] and span(r) == (P, P + 1)
    got = read_sample_calls(paths[0])
    assert list(got) == [(CONTIG, "INS")] and got[(CONTIG, "INS")][0].svlen == 90

    sites = str(tmp_path / "sites.vcf.gz")
    assert run_merge(paths, [Contig(CONTIG, LENGTH, "autosome")], sites) == 1
    with pysam.VariantFile(sites) as vf:
        s = next(iter(vf))
    assert s.id == "svengers_ins_site_1" and s.info["NSAMPLES"] == 2 and info_one(s, "SVLEN") == 90
    assert s.stop == s.pos and abs(s.pos - P) <= 3
    with gzip.open(sites.replace(".vcf.gz", ".members.tsv.gz"), "rt") as fh:
        assert sorted(fh.read().split()) == sorted(["svengers_ins_site_1", "S1", "svengers_ins_site_1", "S2"])

    carrier = EvidenceStore(tmp_path / "S1" / "S1.evidence.zarr")
    row = InsGenotyper(carrier).row(s.id, CONTIG, *span(s))
    assert row["svtype"] == "INS" and row["gt"] in ("0/1", "1/1") and row["sr"] == 12
    empty = _store(tmp_path, name="N")
    assert InsGenotyper(empty).row(s.id, CONTIG, *span(s))["gt"] == "0/0"


def test_insertions_cluster_by_position():
    m = [MemberCall("S1", P, P + 1, True, 20, svlen=300), MemberCall("S2", P + 30, P + 31, True, 20, svlen=320),
         MemberCall("S3", P + 200, P + 201, True, 20, svlen=300)]
    d = [MemberCall("S4", P - 500, P + 500, True, 20)]
    cl = cluster_calls(sorted([(x, "INS") for x in m] + [(x, "DEL") for x in d], key=lambda t: t[0].start))
    assert sorted((c.svtype, len(c.members)) for c in cl) == [("DEL", 1), ("INS", 1), ("INS", 2)]


def test_ins_site_record_is_a_point():
    hdr = pysam.VariantHeader()
    hdr.contigs.add(CONTIG, length=LENGTH)
    hdr.add_line('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">')
    hdr.add_line('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">')
    rec = sv_record(hdr, CONTIG, P, P + 1, "INS", svlen=250)
    assert rec.pos == P and rec.stop == P and rec.info["SVLEN"] == 250 and span(rec) == (P, P + 1)


def test_trio_checks_read_rq_at_insertion_sites(tmp_path):
    """Insertion genotypes have GQ < 20 (0/1 against 1/1) but a confident carrier status (RQ): the
    trio gate of cohort-filter and ped-annotate's de novo read RQ there, GQ at the other SV types."""
    import csv

    from svengers.cohort.genotyper import GENOTYPE_COLUMNS
    from svengers.cohort.mendel import _gt_of
    from svengers.cohort.metrics import run_cohort_filter
    from svengers.ped import parse_ped
    from svengers.vcfout import add_coords_line

    fams = range(10)
    (tmp_path / "ped.tsv").write_text("".join(
        f"F{k}\tP{k}\t0\t0\t1\t1\nF{k}\tM{k}\t0\t0\t2\t1\nF{k}\tC{k}\tP{k}\tM{k}\t1\t2\n" for k in fams))
    samples = [f"{r}{k}" for k in fams for r in "PMC"]
    # fathers 0/1, no child carries: LowTransmission when the trios count
    sites = [("I", "chr22", 2_000_000, 2_000_001, "INS"), ("D", "chr22", 3_000_000, 3_005_000, "DUP")]
    hdr = pysam.VariantHeader()
    hdr.contigs.add("chr22", length=50_818_468)
    for t in ("INS", "DUP"):
        hdr.add_line(f'##ALT=<ID={t},Description="{t}">')
    add_coords_line(hdr)
    for k, n, t in (("SVTYPE", "1", "String"), ("SVLEN", "1", "Integer"), ("END", "1", "Integer"),
                    ("NSAMPLES", "1", "Integer")):
        hdr.info.add(k, n, t, k)
    with pysam.VariantFile(str(tmp_path / "sites.vcf.gz"), "wz", header=hdr) as out:
        for sid, contig, start, end, svtype in sites:
            rec = sv_record(out, contig, start, end, svtype, sid, svlen=300 if svtype == "INS" else 0)
            rec.info["NSAMPLES"] = 10
            out.write(rec)
    pysam.tabix_index(str(tmp_path / "sites.vcf.gz"), preset="vcf", force=True)
    gt_paths = []
    for smp in samples:
        path = tmp_path / f"{smp}.gt.tsv"
        c = smp[0] == "P"
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=GENOTYPE_COLUMNS, delimiter="\t")
            w.writeheader()
            for sid, contig, start, end, svtype in sites:
                w.writerow({"site_id": sid, "contig": contig, "start": start, "end": end, "svtype": svtype,
                            "sample": smp, "gt": "0/1" if c else "0/0", "gq": 15,
                            "cn": -1 if svtype == "INS" else (3 if c else 2),
                            "rd": "" if svtype == "INS" else (1.5 if c else 1.0), "pe": 4 if c else 0,
                            "sr": 12 if c else 0, "cig": 0, "baf_n": 0, "own": 0, "rq": 40})
        gt_paths.append(path)
    run_cohort_filter(tmp_path / "sites.vcf.gz", gt_paths, tmp_path / "c.vcf.gz",
                      pedigree=parse_ped(tmp_path / "ped.tsv"))
    out = {r.id: r for r in pysam.VariantFile(str(tmp_path / "c.vcf.gz"))}
    assert list(out["I"].filter.keys()) == ["LowTransmission"] and out["I"].info["TR_OPP"] == 10
    assert list(out["D"].filter.keys()) == ["PASS"] and out["D"].info["TR_OPP"] == 0   # GQ 15 < 20
    assert _gt_of(out["I"], "P0") == ((0, 1), 40) and _gt_of(out["D"], "P0") == ((0, 1), 15)
