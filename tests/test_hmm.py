import numpy as np
import pytest

from svengers.segment import hmm


def _ratio(n, rng, sigma=0.08):
    return rng.normal(1.0, sigma, n).astype(np.float64)


def test_het_del_and_dup_detected():
    rng = np.random.default_rng(42)
    ratio = _ratio(2000, rng)
    ratio[500:600] = rng.normal(0.5, 0.08, 100)   # het DEL
    ratio[1500:1550] = rng.normal(1.5, 0.08, 50)  # het DUP
    mask = np.zeros(2000, dtype=bool)
    segments, path = hmm.segment_contig(ratio, mask, ploidy=2, max_cn=5, transition=1e-6)
    kinds = {(s.cn, s.start_bin, s.end_bin) for s in segments}
    assert any(cn == 1 and abs(s - 500) <= 2 and abs(e - 600) <= 2 for cn, s, e in kinds)
    assert any(cn == 3 and abs(s - 1500) <= 2 and abs(e - 1550) <= 2 for cn, s, e in kinds)
    assert all(s.posterior > 0.9 for s in segments)


def test_hom_del_zero_depth():
    rng = np.random.default_rng(1)
    ratio = _ratio(1000, rng)
    ratio[300:350] = np.abs(rng.normal(0.01, 0.01, 50))
    mask = np.zeros(1000, dtype=bool)
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=2, max_cn=5, transition=1e-6)
    assert any(s.cn == 0 and abs(s.start_bin - 300) <= 2 for s in segments)


def test_masked_gap_does_not_split_segment():
    rng = np.random.default_rng(7)
    ratio = _ratio(1000, rng)
    ratio[400:500] = rng.normal(0.5, 0.08, 100)
    mask = np.zeros(1000, dtype=bool)
    mask[440:460] = True          # masked gap inside the DEL
    ratio[440:460] = 5.0          # garbage values under the mask must be ignored
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=2, max_cn=5, transition=1e-6)
    dels = [s for s in segments if s.cn == 1]
    assert len(dels) == 1
    assert dels[0].start_bin <= 402 and dels[0].end_bin >= 498


def test_flat_genome_no_calls():
    rng = np.random.default_rng(3)
    ratio = _ratio(5000, rng)
    mask = np.zeros(5000, dtype=bool)
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=2, max_cn=5, transition=1e-8)
    assert segments == []


def test_haploid_baseline():
    rng = np.random.default_rng(11)
    ratio = rng.normal(0.5, 0.06, 1000)  # male chrX baseline
    ratio[200:260] = np.abs(rng.normal(0.01, 0.01, 60))  # hemizygous DEL
    mask = np.zeros(1000, dtype=bool)
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=1, max_cn=5, transition=1e-6)
    assert any(s.cn == 0 and abs(s.start_bin - 200) <= 2 for s in segments)
    # baseline CN1 must not be reported as a genome-wide DEL
    assert not any(s.cn == 1 for s in segments)


def test_baf_emissions_shift_ambiguous_dup():
    """Clear 1/3-2/3 het VAFs must push an ambiguous depth ratio toward CN3."""
    rng = np.random.default_rng(5)
    n = 400
    ratio = _ratio(n, rng)
    ratio[100:200] = rng.normal(1.30, 0.10, 100)  # between CN2 (1.0) and CN3 (1.5)
    mask = np.zeros(n, dtype=bool)
    pos = np.arange(100_000, 200_000, 500, dtype=np.uint32)
    vaf = np.where(np.arange(len(pos)) % 2 == 0, 0.33, 0.67).astype(np.float32)
    baf_emit = hmm.baf_log_emissions(pos, vaf, n, 1000, max_cn=5)
    without, _ = hmm.segment_contig(ratio, mask, 2, 5, 1e-6)
    with_baf, _ = hmm.segment_contig(ratio, mask, 2, 5, 1e-6, baf_emit=baf_emit)
    assert any(s.cn == 3 and s.start_bin <= 102 for s in with_baf)


def test_fit_sigma0_hemizygous_contig():
    """A male chrX (baseline 0.5) gives the same CN2-unit sigma0 as an autosome
    of the same sample, and a single noisy bin is not a hemizygous DEL."""
    rng = np.random.default_rng(4)
    sd2 = 0.08
    auto = rng.normal(1.0, sd2, 50_000)
    chrx = rng.normal(0.5, sd2 * np.sqrt(0.5), 50_000)
    mask = np.zeros(50_000, dtype=bool)
    s_auto = hmm.fit_sigma0(auto, mask)
    s_x = hmm.fit_sigma0(chrx, mask, ploidy=1)
    assert s_auto == pytest.approx(sd2, rel=0.05)
    assert s_x == pytest.approx(sd2, rel=0.05)
    assert hmm.fit_sigma0(chrx, mask, ploidy=0) == 0.15
    # no CN change on a hemizygous contig of pure noise
    segments, path = hmm.segment_contig(chrx, mask, ploidy=1, max_cn=5, transition=1e-4)
    assert not segments and set(np.unique(path)) == {1}


def test_fit_sigma0_hemizygous_contig_with_100bp_noise():
    """At the noise of 100 bp bins (sd 0.24 at CN2, 0.17 at 0.5) a window of 30 %
    of a one-copy baseline (0.35-0.65) cut inside the noise and its MAD gave
    ~0.14; the window of 0.3 around 0.5 keeps the sigma0 near the truth, and
    not below the autosome's, whose 0.7-1.3 window is unchanged."""
    rng = np.random.default_rng(5)
    sd2 = 0.24
    auto = rng.normal(1.0, sd2, 100_000)
    chrx = rng.normal(0.5, sd2 * np.sqrt(0.5), 100_000)
    mask = np.zeros(100_000, dtype=bool)
    s_auto, s_x = hmm.fit_sigma0(auto, mask), hmm.fit_sigma0(chrx, mask, ploidy=1)
    assert s_x == pytest.approx(sd2, rel=0.12)
    assert s_x >= s_auto
    # a trisomy keeps its window of 30 % of the baseline (1.05-1.95)
    tri = rng.normal(1.5, sd2 * np.sqrt(1.5), 100_000)
    vals = tri[(tri > 1.05) & (tri < 1.95)]
    mad = np.median(np.abs(vals - np.median(vals))) * 1.4826
    assert hmm.fit_sigma0(tri, mask, ploidy=3) == pytest.approx(mad / np.sqrt(1.5))


# ------------------------------------------------------------- segment bridging


def _broken_het_del(rng, n=3000):
    """A 1,200-bin het DEL interrupted by one outlier bin and a 2-bin CN0."""
    ratio = _ratio(n, rng)
    ratio[1000:2200] = rng.normal(0.5, 0.06, 1200)
    ratio[1400] = 1.35            # one noisy bin (CN3-like)
    ratio[1800:1802] = 0.0        # common deletion on the remaining allele
    return ratio, np.zeros(n, dtype=bool)


def test_outlier_bins_split_large_del_without_bridging():
    rng = np.random.default_rng(21)
    ratio, mask = _broken_het_del(rng)
    segments, _ = hmm.segment_contig(ratio, mask, 2, 5, 1e-8)
    assert len([s for s in segments if s.cn == 1]) == 3


def test_bridging_joins_large_del_and_keeps_nested_segments():
    rng = np.random.default_rng(21)
    ratio, mask = _broken_het_del(rng)
    segments, path = hmm.segment_contig(
        ratio, mask, 2, 5, 1e-8, bridge_max_gap_bins=3
    )
    dels = [s for s in segments if s.cn == 1]
    assert len(dels) == 1
    d = dels[0]
    assert abs(d.start_bin - 1000) <= 2 and abs(d.end_bin - 2200) <= 2
    assert d.n_bins == d.end_bin - d.start_bin
    assert abs(d.mean_ratio - 0.5) < 0.02     # flanks only: the CN0 bins are left out
    assert d.posterior > 0.9
    # the interruptions stay as their own calls, nested in the joined one
    assert any(s.cn == 0 and s.start_bin == 1800 and s.end_bin == 1802 for s in segments)
    assert any(s.cn == 3 and s.start_bin == 1400 for s in segments)
    assert [s.start_bin for s in segments] == sorted(s.start_bin for s in segments)
    # the Viterbi path itself is untouched
    assert path[1800] == 0 and path[1400] == 3


def _seg(start, end, cn, ratio):
    return hmm.Segment(start, end, cn, 0.99, ratio, end - start, 0.0)


def _bridge(segments, n=10_000, **kw):
    ratio = np.full(n, 0.5)
    mask = np.zeros(n, dtype=bool)
    gamma = np.full((n, 6), 1 / 6)
    params = {"max_gap_bins": 3, "max_gap_frac": 0.05, "max_ratio_diff": 0.15} | kw
    return hmm.bridge_segments(segments, ratio, mask, gamma, **params)


def test_bridging_leaves_small_events_apart():
    # 2-bin gap between two 20-bin DELs: 2 > 0.05 * 20
    segs = [_seg(100, 120, 1, 0.5), _seg(122, 142, 1, 0.5)]
    assert _bridge(segs) == segs


def test_bridging_needs_short_gap_same_cn_and_level():
    big = 500
    a = _seg(0, big, 1, 0.5)
    # gap of 4 bins > max_gap_bins
    assert len(_bridge([a, _seg(big + 4, 2 * big, 1, 0.5)])) == 2
    # different CN on the other side
    assert len(_bridge([a, _seg(big + 1, 2 * big, 0, 0.0)])) == 2
    # same CN but depth levels disagree
    assert len(_bridge([a, _seg(big + 1, 2 * big, 1, 0.70)])) == 2
    # a fully masked side has no level: left apart
    assert len(_bridge([a, _seg(big + 1, 2 * big, 1, float("nan"))])) == 2
    # disabled
    assert len(_bridge([a, _seg(big + 1, 2 * big, 1, 0.5)], max_gap_bins=0)) == 2


def test_bridging_chains_across_baseline_and_other_states():
    segs = [
        _seg(0, 300, 1, 0.52),
        _seg(300, 301, 3, 1.4),      # outlier bin
        _seg(301, 600, 1, 0.53),
        # 2 baseline bins (no segment) between 600 and 602
        _seg(602, 900, 1, 0.51),
        _seg(900, 902, 0, 0.0),      # nested hom del
        _seg(902, 1200, 1, 0.50),
        _seg(1210, 1500, 1, 0.50),   # 10-bin gap: a separate call
    ]
    out = _bridge(segs)
    dels = [(s.start_bin, s.end_bin) for s in out if s.cn == 1]
    assert dels == [(0, 1200), (1210, 1500)]
    assert [(s.start_bin, s.cn) for s in out if s.cn != 1] == [(300, 3), (900, 0)]


def test_masked_ends_are_trimmed_and_ignored_by_the_posterior():
    """A deletion run through masked bins on both sides (segmental
    duplications flanking a 16p11.2-like deletion): the segment keeps its
    unmasked core, the trimmed bins are counted for CIPOS/CIEND, and the
    posterior is the mean over informative bins only."""
    from svengers.config import Config
    from svengers.merge_candidates import segment_to_call

    rng = np.random.default_rng(7)
    ratio = _ratio(3000, rng)
    ratio[1000:1600] = rng.normal(0.5, 0.08, 600)
    mask = np.zeros(3000, dtype=bool)
    mask[1000:1150] = True        # masked SD flank, ratio still low
    mask[1550:1600] = True
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=2, max_cn=5, transition=1e-6)
    seg = [s for s in segments if s.cn == 1]
    assert len(seg) == 1
    seg = seg[0]
    assert abs(seg.start_bin - 1150) <= 2 and abs(seg.end_bin - 1550) <= 2
    assert seg.trim_left >= 140 and seg.trim_right >= 40
    assert seg.masked_frac == 0.0 and seg.posterior > 0.9
    call = segment_to_call("chr1", seg, 1000, 2, Config())
    assert call.cipos[0] == -1000 * (1 + seg.trim_left)
    assert call.ciend[1] == 1000 * (1 + seg.trim_right)
    assert "LowPosterior" not in call.filters


def test_fully_masked_segment_is_not_trimmed():
    seg = hmm.Segment(10, 20, 1, 0.5, float("nan"), 10, 1.0)
    mask = np.ones(30, dtype=bool)
    gamma = np.full((30, 6), 1 / 6)
    assert hmm.trim_masked_ends(seg, np.ones(30), mask, gamma) is seg


def test_baseline_track_reads_a_region_at_its_own_copies():
    """A man's chrX with its PAR at two copies (sexes.apply_par): a heterozygous
    deletion there is CN 1 against baseline 2, the one X outside is no event, and
    a deletion of it is CN 0 against baseline 1. Read at one copy throughout, the
    whole PAR was a duplication."""
    from svengers.config import Config
    from svengers.merge_candidates import reconcile

    rng = np.random.default_rng(3)
    ratio = np.r_[rng.normal(1.0, 0.06, 1000), rng.normal(0.5, 0.05, 1000)]
    ratio[300:400] = rng.normal(0.5, 0.05, 100)            # het DEL in the PAR
    ratio[1500:1550] = np.abs(rng.normal(0.01, 0.01, 50))  # the X deleted
    mask = np.zeros(2000, dtype=bool)
    track = np.r_[np.full(1000, 2), np.full(1000, 1)]
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=1, max_cn=5, transition=1e-6,
                                     baseline_track=track)
    got = sorted((s.cn, s.baseline, s.start_bin, s.end_bin) for s in segments)
    assert [(cn, b) for cn, b, *_ in got] == [(0, 1), (1, 2)]
    assert all(abs(s - e0) <= 2 and abs(e - e1) <= 2
               for (_, _, s, e), (e0, e1) in zip(got, [(1500, 1550), (300, 400)], strict=True))
    calls = reconcile("chrX", segments, [], 1000, 1, Config())
    assert sorted((c.svtype, c.cn) for c in calls) == [("DEL", 0), ("DEL", 1)]
    flat, _ = hmm.segment_contig(ratio, mask, ploidy=1, max_cn=5, transition=1e-6)
    assert any(s.cn == 2 and s.n_bins > 500 for s in flat)


def test_baseline_track_adds_no_event_through_masked_bins():
    """A PAR whose bins are all masked: the path carries the one-copy state through
    them, which is no deletion of the PAR."""
    rng = np.random.default_rng(4)
    ratio = rng.normal(0.5, 0.05, 2000)
    mask = np.zeros(2000, dtype=bool)
    mask[:500] = True
    track = np.r_[np.full(500, 2), np.full(1500, 1)]
    segments, _ = hmm.segment_contig(ratio, mask, ploidy=1, max_cn=5, transition=1e-6,
                                     baseline_track=track)
    assert segments == []
