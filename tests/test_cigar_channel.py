import numpy as np

from svengers.breakpoints.cluster import cluster_cigar_dels
from svengers.breakpoints.resolve import merge_junction_sets
from svengers.config import BreakpointConfig


def _cig(entries):
    return {
        "pos": np.array([e[0] for e in entries], np.uint32),
        "svlen": np.array([e[1] for e in entries], np.uint32),
    }


def test_concordant_cigar_dels_form_junction():
    cig = _cig([(10_000, 120)] * 5 + [(10_002, 118)] * 2)
    junctions = cluster_cigar_dels(cig, BreakpointConfig())
    assert len(junctions) == 1
    j = junctions[0]
    assert j.svtype == "DEL" and j.precise
    assert j.cig == 7
    assert abs(j.start - 10_000) <= 2 and abs(j.size - 120) <= 2


def test_below_support_threshold_dropped():
    cig = _cig([(10_000, 120)] * 2)  # min_cigar_support = 3
    assert cluster_cigar_dels(cig, BreakpointConfig()) == []


def test_distinct_dels_not_merged():
    cig = _cig([(10_000, 120)] * 3 + [(10_000, 400)] * 3 + [(50_000, 120)] * 3)
    junctions = cluster_cigar_dels(cig, BreakpointConfig())
    assert len(junctions) == 3
    sizes = sorted(j.size for j in junctions)
    assert sizes[0] == 120 and sizes[-1] == 400


def test_small_dels_below_min_size_dropped():
    cig = _cig([(10_000, 40)] * 5)  # < min_size (50)
    assert cluster_cigar_dels(cig, BreakpointConfig()) == []


def test_dup_junction_only_requires_sr():
    from svengers.breakpoints.cluster import Junction
    from svengers.config import Config
    from svengers.merge_candidates import reconcile

    cfg = Config()
    pe_only_dup = Junction("DUP", 10_000, 10_500, (0, 0), (0, 0), 6, 0, 0, False)
    sr_dup = Junction("DUP", 30_000, 30_500, (0, 0), (0, 0), 4, 3, 3, True)
    pe_only_del = Junction("DEL", 50_000, 50_500, (0, 0), (0, 0), 6, 0, 0, False)
    calls = reconcile("chr1", [], [pe_only_dup, sr_dup, pe_only_del], 1000, 2, cfg)
    kinds = {(c.svtype, c.start) for c in calls}
    assert ("DUP", 30_000) in kinds          # SR-supported DUP kept
    assert ("DUP", 10_000) not in kinds      # everted-only DUP dropped
    assert ("DEL", 50_000) in kinds          # DEL rule unchanged


def test_cig_junction_merges_into_pe_junction():
    from svengers.breakpoints.cluster import Junction

    pe_junc = Junction("DEL", 9_990, 10_115, (-50, 50), (-50, 50), 4, 0, 0, False)
    cig_junc = cluster_cigar_dels(_cig([(10_000, 120)] * 5), BreakpointConfig())
    merged = merge_junction_sets([pe_junc], cig_junc)
    assert len(merged) == 1
    j = merged[0]
    assert j.precise and j.cig == 5 and j.pe == 4
    assert j.start == 10_000 and j.end == 10_120


def test_depth_run_short_of_its_junction_is_reconciled():
    """A mosaic deletion whose depth run stops 8.4 kb short of a 96 kb
    junction (beyond 10 % of the 83 kb run, within 10 % of the junction)."""
    from svengers.breakpoints.cluster import Junction
    from svengers.config import Config
    from svengers.merge_candidates import reconcile
    from svengers.segment.hmm import Segment

    seg = Segment(573, 656, 1, 0.95, 0.66, 83, 0.0)
    junc = Junction("DEL", 568_570, 664_379, (0, 0), (0, 0), 10, 3, 3, True)
    calls = reconcile("chr1", [seg], [junc], 1000, 2, Config())
    assert len(calls) == 1 and calls[0].source == "BOTH"
    assert (calls[0].start, calls[0].end) == (568_570, 664_379)


def _reconcile_matches_loop(seg_calls, junctions, bin_size):
    """The junction each depth call takes, by the scan over every junction
    reconcile replaced (its reference)."""
    from svengers.merge_candidates import _boundary_tolerance

    used, picks = set(), []
    for call in seg_calls:
        trimmed = max(-call.cipos[0], call.ciend[1]) - bin_size
        base_tol = _boundary_tolerance(call.size, bin_size) + trimmed
        best, best_dist = -1, None
        for j, junc in enumerate(junctions):
            if j in used or junc.svtype != call.svtype:
                continue
            dist = max(abs(junc.start - call.start), abs(junc.end - call.end))
            tol = max(base_tol, _boundary_tolerance(junc.size, bin_size))
            if dist <= tol and (best_dist is None or dist < best_dist):
                best, best_dist = j, dist
        if best >= 0:
            used.add(best)
            picks.append((call.start, call.end, junctions[best].start, junctions[best].end))
    return picks


def test_reconcile_picks_the_same_junctions_as_the_loop():
    from svengers.breakpoints.cluster import Junction
    from svengers.config import Config
    from svengers.merge_candidates import reconcile, segment_to_call
    from svengers.segment.hmm import Segment

    rng = np.random.default_rng(9)
    cfg, bin_size = Config(), 1000
    for _ in range(15):
        segs = []
        for _ in range(int(rng.integers(1, 120))):
            s = int(rng.integers(0, 3000))
            n = int(rng.choice([rng.integers(1, 5), rng.integers(5, 400)]))
            segs.append(Segment(s, s + n, int(rng.choice([0, 1, 3])), 0.9, 1.0, n, 0.0,
                                int(rng.integers(0, 3)), int(rng.integers(0, 3))))
        juncs = []
        for g in segs:   # junctions near (and far from) the depth calls' ends
            for _ in range(int(rng.integers(0, 4))):
                jit = int(rng.choice([2_000, 20_000, 120_000]))
                s = g.start_bin * bin_size + int(rng.integers(-jit, jit))
                e = g.end_bin * bin_size + int(rng.integers(-jit, jit))
                juncs.append(Junction(str(rng.choice(["DEL", "DUP"])), s, e, (0, 0), (0, 0),
                                      1, 1, 1, True))
        seg_calls = [segment_to_call("chr1", g, bin_size, 2, cfg) for g in segs if g.cn != 2]
        expected = _reconcile_matches_loop(seg_calls, juncs, bin_size)
        calls = reconcile("chr1", segs, juncs, bin_size, 2, cfg)
        both = sorted((c.start, c.end) for c in calls if c.source == "BOTH")
        assert both == sorted((js, je) for _, _, js, je in expected)
