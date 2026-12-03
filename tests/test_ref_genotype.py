"""Reference-allele counts at breakpoints and the beta-binomial genotype term."""

import math

import numpy as np

from svengers.config import GenotypeConfig
from svengers.extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP
from svengers.genotype.likelihood import ContigData, Genotyper, alt_fraction
from svengers.genotype.refcounts import RefTrack, breakpoints, junction_arrays, ref_counts
from svengers.variants import CNVCall


def test_track_interpolation():
    t = RefTrack(np.array([0, 10, 20, 40], np.uint8), stride=25)
    assert t.at(25) == 10.0
    assert t.at(37.5) == 15.0                     # halfway between 10 and 20
    assert t.at(75) == 40.0 and t.at(10_000) == 0.0 and t.at(-5) == 0.0


def _junc(right_clips=(), left_clips=(), cig=()):
    pos = list(right_clips) + list(left_clips)
    side = [SR_RIGHT_CLIP] * len(right_clips) + [SR_LEFT_CLIP] * len(left_clips)
    sr = {"pos": np.array(pos, np.int64), "side": np.array(side, np.uint8)}
    cg = {"pos": np.array([c[0] for c in cig], np.int64),
          "svlen": np.array([c[1] for c in cig], np.int64)}
    return junction_arrays(sr, cg)


def test_breakpoints_move_to_the_genomes_pileup():
    # a deletion's left breakpoint: reads clipped on their right; right one: clipped on their left
    junc = _junc(right_clips=(1030, 1031, 1029), left_clips=(1530, 1532))
    assert breakpoints(1000, 1500, "DEL", False, junc) == (1030, 1531, 2)
    # a single clip is no pileup; a precise site keeps its coordinate there
    assert breakpoints(1000, 1500, "DEL", True, _junc(right_clips=(1030,))) == (1000, 1500, 0)
    # imprecise and no pileup on one side: no reference channel
    assert breakpoints(1000, 1500, "DEL", False, _junc(right_clips=(1030, 1031))) is None
    # CIGAR deletions place both breakpoints of a deletion
    junc = _junc(cig=((1010, 495), (1012, 495), (1011, 495)))
    assert breakpoints(1000, 1500, "DEL", False, junc) == (1011, 1506, 2)
    # a tandem duplication's junction: left breakpoint clipped on the left
    junc = _junc(right_clips=(1500, 1501), left_clips=(1000, 1001))
    assert breakpoints(1000, 1500, "DUP", False, junc)[2] == 2


def test_ref_counts_sum_both_breakpoints():
    span = RefTrack(np.full(100, 20, np.uint8), stride=25)
    gap = RefTrack(np.full(30, 8, np.uint8), stride=100)
    rc = ref_counts(span, gap, 1000, 1500, "DEL", True, None)
    assert (rc.reads, rc.pairs) == (40.0, 16.0)
    assert ref_counts(None, gap, 1000, 1500, "DEL", True, None) is None


def test_alt_fraction_by_type_and_ploidy():
    assert alt_fraction(0, 2, "DEL", 0.6, 0.02, 0.1) == 0.02
    assert math.isclose(alt_fraction(1, 2, "DEL", 0.6, 0.02, 0.1), 0.6 / 1.6)
    assert alt_fraction(2, 2, "DEL", 0.6, 0.02, 0.1) == 0.9
    assert alt_fraction(1, 1, "DEL", 0.6, 0.02, 0.1) == 0.9           # hemizygous deletion
    # a tandem duplication keeps its reference junctions: never near 1
    assert math.isclose(alt_fraction(2, 2, "DUP", 0.6, 0.02, 0.1), 1.2 / 3.2)


def _data():
    return ContigData(ratio=np.ones(60, np.float32), mask=np.ones(60, bool), bin_size=1000,
                      sigma0=0.1, mean_depth=40.0, ploidy=2, baf_pos=np.empty(0, np.int64),
                      baf_vaf=np.empty(0, np.float32), pair_min_size=1000)


FLAT = dict(het_prior=1 / 3, hom_prior=1 / 3)


def _gt(alt, ref, size=500, **cfg):
    c = CNVCall(contig="chr1", start=20_000, end=20_000 + size, svtype="DEL", source="JUNCTION",
                sr_support=alt, precise=True, ref_reads=ref, ref_pairs=0.0)
    Genotyper(GenotypeConfig(**FLAT, **cfg)).genotype(c, _data())
    return c.gt


def test_reference_reads_tell_het_from_hom():
    """The same 15 alt reads: with 25 reference reads a het, with 2 a hom."""
    assert _gt(15, 25) == (0, 1)
    assert _gt(15, 2) == (1, 1)
    assert _gt(0, 40) == (0, 0)


def test_without_reference_counts_the_negative_binomial_is_used():
    c = CNVCall(contig="chr1", start=20_000, end=20_500, svtype="DEL", source="JUNCTION",
                sr_support=15)
    assert math.isnan(c.ref_reads)
    Genotyper(GenotypeConfig(**FLAT)).genotype(c, _data())
    off = CNVCall(contig="chr1", start=20_000, end=20_500, svtype="DEL", source="JUNCTION",
                  sr_support=15, ref_reads=2.0, ref_pairs=0.0)
    Genotyper(GenotypeConfig(**FLAT, ref_channel=False)).genotype(off, _data())
    assert c.gt == off.gt                    # ref_channel off: reference counts ignored


def test_supported_carrier_is_not_ref_under_the_real_priors():
    """With the default het prior (1e-4) a carrier with 12 alt and 20 reference
    reads must not come out 0/0: carrier against non-carrier is the alt count's
    (negative binomial); the reference reads only tell 0/1 from 1/1."""
    c = CNVCall(contig="chr1", start=20_000, end=20_500, svtype="DEL", source="JUNCTION",
                sr_support=12, precise=True, ref_reads=20.0, ref_pairs=0.0)
    Genotyper(GenotypeConfig()).genotype(c, _data())
    assert c.gt == (0, 1)
    ref = CNVCall(contig="chr1", start=20_000, end=20_500, svtype="DEL", source="JUNCTION",
                  sr_support=0, precise=True, ref_reads=40.0, ref_pairs=0.0)
    Genotyper(GenotypeConfig()).genotype(ref, _data())
    assert ref.gt == (0, 0)


def test_slide_along_a_tandem_repeat(tmp_path):
    """A deletion of one copy of a tandem repeat can slide along it: no reference
    channel there (the alt reads match the reference at a point breakpoint)."""
    import pysam

    from svengers.genotype.refcounts import Slider, annotate

    unit = "ACGTTGCA"
    seq = "G" * 100 + unit * 6 + "T" * 100 + "ACGATCGGATCCATGACT" * 10 + "C" * 100
    fa = tmp_path / "r.fa"
    fa.write_text(">chr1\n" + seq + "\n")
    pysam.faidx(str(fa))
    sl = Slider(str(fa))
    assert sl.slide("chr1", 100, 108, 50) == 40         # one copy of 6: slides over the other 5
    s2 = 100 + 48 + 100
    assert sl.slide("chr1", s2 + 3, s2 + 13, 50) <= 2    # no repeat: (almost) no slide
    span = RefTrack(np.full(100, 20, np.uint8), stride=25)
    c = CNVCall(contig="chr1", start=100, end=108, svtype="DEL", source="JUNCTION", precise=True)
    annotate(c, span, None, None, sl, 20)
    assert math.isnan(c.ref_reads)
    c2 = CNVCall(contig="chr1", start=s2 + 3, end=s2 + 63, svtype="DEL", source="JUNCTION",
                 precise=True)
    annotate(c2, span, None, None, sl, 20)
    assert c2.ref_reads == 40.0
    c3 = CNVCall(contig="chr1", start=s2 + 3, end=s2 + 63, svtype="DEL", source="JUNCTION",
                 precise=True)
    annotate(c3, span, None, None, None, 20)            # no FASTA: no reference channel
    assert math.isnan(c3.ref_reads)
