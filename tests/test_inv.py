"""Inversion calling from the evidence store (svengers.inv)."""

import numpy as np
import pysam

from svengers import inv
from svengers.cohort.merge import MemberCall, cluster_calls, read_sample_calls
from svengers.extract.store import (
    PE_INV,
    SR_LEFT_CLIP,
    SR_RIGHT_CLIP,
    EvidenceStore,
    EvidenceStoreWriter,
)
from svengers.vcfout import info_one, sv_record

CONTIG, LENGTH = "chrT", 40_000
A, B = 15_000, 17_000            # inverted segment [A, B)


def _ref(seed=7):
    rng = np.random.default_rng(seed)
    return rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), LENGTH).tobytes()


def _clips(ref, a=A, b=B, n=6, j1=True, j2=True):
    """Clips an inversion [a, b) leaves (module doc): J1 = right clips at a and b, J2 = left clips."""
    out = []
    for k in range(n):
        L = 30 + 5 * k
        if j1:
            out.append((a, SR_RIGHT_CLIP, inv.revcomp(ref[b - L:b])))
            out.append((b, SR_RIGHT_CLIP, inv.revcomp(ref[a - L:a])))
        if j2:
            out.append((a, SR_LEFT_CLIP, inv.revcomp(ref[b:b + L])))
            out.append((b, SR_LEFT_CLIP, inv.revcomp(ref[a:a + L])))
    return out


def _pairs(a=A, b=B, n=5, j1=True, j2=True):
    out = []
    for k in range(n):
        if j1:   # ++ pairs, left of both breakpoints
            out.append((a - 300 + 20 * k, b - 300 + 20 * k))
        if j2:   # -- pairs, right of both breakpoints
            out.append((a + 20 + 20 * k, b + 20 + 20 * k))
    return out


def _store(tmp_path, clips=(), pairs=(), coverage=30.0, name="S"):
    w = EvidenceStoreWriter(tmp_path / f"{name}.evidence.zarr", sample=name, reference_id="x", bin_size=1000)
    w.set_meta(insert_mu=350.0, insert_sigma=50.0, coverage=coverage)
    pairs = sorted(pairs) or [(100, 5_000)]
    w.write_pe(CONTIG, np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs]),
               np.zeros(len(pairs), dtype=np.int32), np.full(len(pairs), PE_INV), np.full(len(pairs), 60))
    clips = sorted(clips, key=lambda c: c[0])
    w.write_sr(CONTIG, np.array([c[0] for c in clips], dtype=np.int64), np.array([c[1] for c in clips], dtype=np.int64),
               np.full(len(clips), 60), np.array([len(c[2]) for c in clips], dtype=np.int64), [c[2] for c in clips])
    return EvidenceStore(tmp_path / f"{name}.evidence.zarr")


def test_revcomp():
    assert inv.revcomp(b"AACGTN") == b"NACGTT"


def test_clip_placed_at_its_partner_breakpoint():
    ref = _ref()
    right = inv.revcomp(ref[B - 40:B])
    assert inv._place_clip(right, SR_RIGHT_CLIP, A, ref, A, A + 5_000) == B
    left = inv.revcomp(ref[A:A + 40])
    assert inv._place_clip(left, SR_LEFT_CLIP, B, ref, B - 5_000, B) == A


def test_clip_not_placed_when_it_does_not_match():
    ref = _ref()
    assert inv._place_clip(ref[B - 40:B], SR_RIGHT_CLIP, A, ref, A, A + 5_000) is None   # forward, not revcomp
    bad = bytearray(inv.revcomp(ref[B - 40:B]))
    for k in range(20, 40, 2):      # 10 mismatches past the anchor: > 10 % of the 40 verified bases
        bad[k] = ord("A") if bad[k] != ord("A") else ord("C")
    assert inv._place_clip(bytes(bad), SR_RIGHT_CLIP, A, ref, A, A + 5_000) is None
    assert inv._place_clip(b"ACGT" * 4, SR_RIGHT_CLIP, A, ref, A, A + 5_000) is None   # shorter than MIN_CLIP


def test_reciprocal_inversion_is_called_and_passes(tmp_path):
    ref = _ref()
    st = _store(tmp_path, _clips(ref), _pairs())
    calls = inv.scan_contig(st, CONTIG, ref)
    inv.apply_filters(calls, 30.0)
    passing = [c for c in calls if not c.filters]
    assert len(passing) == 1
    c = passing[0]
    assert (c.start, c.end) == (A, B) and c.precise and c.reciprocal
    assert c.sr_j1 > 0 and c.sr_j2 > 0 and c.pe_j1 == 5 and c.pe_j2 == 5


def test_few_pairs_for_the_coverage_are_filtered(tmp_path):
    """The same 10 pairs pass at 30x and fail at 120x (under MIN_PE_PER_COV x coverage): a heterozygous
    inversion gives PE_HET x coverage pairs, so a fixed count means less the deeper the genome."""
    ref = _ref()
    calls = inv.scan_contig(_store(tmp_path, _clips(ref), _pairs()), CONTIG, ref)
    call = next(c for c in calls if (c.start, c.end) == (A, B))
    inv.apply_filters([call], 30.0)
    assert call.filters == []
    inv.apply_filters([call], 120.0)
    assert call.filters == ["InvLowPairs"]


def test_weak_single_junction_is_filtered(tmp_path):
    """One junction, 4 verified clips and one pair: under SINGLE_SR / SINGLE_PE (a single clip per
    pileup makes no junction at all: JUNCTION_MIN_SR)."""
    ref = _ref()
    assert inv.scan_contig(_store(tmp_path, _clips(ref, n=1, j2=False)), CONTIG, ref) == []
    (tmp_path / "b").mkdir()
    st = _store(tmp_path / "b", _clips(ref, n=2, j2=False), _pairs(n=1, j2=False))
    calls = inv.scan_contig(st, CONTIG, ref)
    inv.apply_filters(calls, 30.0)
    assert calls and all(c.filters for c in calls)
    assert any("InvOneJunction" in c.filters for c in calls)


def test_inverted_insertion_is_not_an_inversion(tmp_path):
    """J1 and J2 sharing only B: an inverted copy of [A, A2) inserted at B."""
    ref = _ref()
    a2 = A + 1_200
    clips = _clips(ref, a=a2, b=B, j2=False) + _clips(ref, a=A, b=B, j1=False)
    calls = inv.scan_contig(_store(tmp_path, clips), CONTIG, ref)
    inv.apply_filters(calls, 30.0)
    assert len(calls) == 2
    assert all("InvInsertion" in c.filters for c in calls)


def test_measure_counts_every_verified_clip(tmp_path):
    ref = _ref()
    st = _store(tmp_path, _clips(ref, n=6), _pairs(n=5))
    ev = inv.measure(st, CONTIG, A, B, ref)
    assert ev == {"sr_j1": 12, "sr_j2": 12, "pe_j1": 5, "pe_j2": 5}
    assert inv.measure(st, CONTIG, A + 3_000, B + 3_000, ref)["sr_j1"] == 0


def test_genotype_follows_the_evidence():
    cov = 30.0
    e = 2 * cov * (150 - inv.MIN_CLIP - 30) / 150
    gt0, gq0, rq0, _ = inv.genotype({"sr_j1": 0, "sr_j2": 0, "pe_j1": 0, "pe_j2": 0}, cov)
    assert gt0 == "0/0" and rq0 >= 40
    het = int(round(inv.HET_FRAC * e))
    gt1, _, rq1, _ = inv.genotype({"sr_j1": het, "sr_j2": 0, "pe_j1": 0, "pe_j2": 0}, cov)
    assert gt1 == "0/1" and rq1 == 0
    hom = int(round(inv.HOM_FRAC * e * 1.2))
    assert inv.genotype({"sr_j1": hom, "sr_j2": 0, "pe_j1": 0, "pe_j2": 0}, cov)[0] == "1/1"
    # imprecise sites count pairs
    assert inv.genotype({"sr_j1": 0, "sr_j2": 0, "pe_j1": 4, "pe_j2": 4}, cov, precise=False)[0] == "0/1"


def test_vcf_round_trip_and_cohort_nomination(tmp_path):
    ref = _ref()
    fa = tmp_path / "ref.fa"
    fa.write_text(f">{CONTIG}\n{ref.decode()}\n")
    pysam.faidx(str(fa))
    st = _store(tmp_path, _clips(ref), _pairs())
    calls = inv.scan_sample(st, str(fa), [CONTIG])
    out = str(tmp_path / "S.inv.vcf.gz")
    inv.write_vcf(calls, "S", str(fa), out)
    with pysam.VariantFile(out) as vf:
        recs = [r for r in vf if "PASS" in r.filter.keys()]
    assert len(recs) == 1
    r = recs[0]
    assert r.info["SVTYPE"] == "INV" and r.pos == A and r.stop == B and info_one(r, "SVLEN") == B - A
    assert r.samples["S"]["GT"] in ((0, 1), (1, 1))
    got = read_sample_calls(out)
    assert list(got) == [(CONTIG, "INV")] and len(got[(CONTIG, "INV")]) == 1


def test_inversion_sites_cluster_on_their_own():
    m = [MemberCall("S1", A, B, True, 20), MemberCall("S2", A + 30, B - 20, True, 20)]
    d = [MemberCall("S3", A, B, True, 20)]
    cl = cluster_calls(sorted([(x, "INV") for x in m] + [(x, "DEL") for x in d], key=lambda t: t[0].start))
    assert sorted((c.svtype, len(c.members)) for c in cl) == [("DEL", 1), ("INV", 2)]


def test_inv_site_record_has_positive_length():
    hdr = pysam.VariantHeader()
    hdr.contigs.add(CONTIG, length=LENGTH)
    hdr.add_line('##INFO=<ID=SVTYPE,Number=1,Type=String,Description="t">')
    hdr.add_line('##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="l">')
    rec = sv_record(hdr, CONTIG, A, B, "INV")
    assert rec.info["SVLEN"] == B - A and rec.stop == B
