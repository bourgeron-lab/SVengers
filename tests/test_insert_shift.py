import numpy as np

from svengers.breakpoints.insert_shift import dedupe_against, detect_insert_shift_dels
from svengers.config import BreakpointConfig
from svengers.extract.store import InsertModel
from svengers.variants import CNVCall

INSERT = InsertModel(mu=360.0, sigma=76.0, n_pairs=1_000_000)
BIN = 100


def _track(n_bins, rng, n_per_bin=15):
    n = np.full(n_bins, n_per_bin, dtype=np.uint32)
    means = rng.normal(INSERT.mu, INSERT.sigma / np.sqrt(n_per_bin), n_bins)
    return (means * n).astype(np.float64), n


def test_het_del_detected_with_size_estimate():
    rng = np.random.default_rng(0)
    s, n = _track(2000, rng)
    # het 160bp DEL centered at bin 500: spanning pairs shifted by +80 on average
    s[495:505] += 80 * n[495:505]
    calls = detect_insert_shift_dels("chr1", s, n, BIN, INSERT, BreakpointConfig())
    assert len(calls) == 1
    c = calls[0]
    assert c.svtype == "DEL" and c.source == "INSERT"
    assert 110 <= c.size <= 210          # ~2 x mean shift
    assert abs((c.start + c.end) // 2 - 50_000) <= 300
    assert c.gt == (0, 1) and c.gq > 0 and c.ins_pairs >= 50


def test_flat_track_no_calls():
    rng = np.random.default_rng(1)
    s, n = _track(2000, rng)
    assert detect_insert_shift_dels("chr1", s, n, BIN, INSERT, BreakpointConfig()) == []


def test_low_coverage_run_rejected():
    rng = np.random.default_rng(2)
    s, n = _track(2000, rng, n_per_bin=2)  # below min_n_per_bin
    s[500:510] += 200 * n[500:510]
    assert detect_insert_shift_dels("chr1", s, n, BIN, INSERT, BreakpointConfig()) == []


def test_dedupe_against_existing_del():
    ins = CNVCall("chr1", 49_950, 50_110, "DEL", "INSERT")
    junction_call = CNVCall("chr1", 49_960, 50_120, "DEL", "BOTH")
    unrelated = CNVCall("chr1", 200_000, 200_400, "DEL", "BOTH")
    assert dedupe_against([ins], [junction_call]) == []
    assert dedupe_against([ins], [unrelated]) == [ins]


def _dedupe_loop(calls, existing, min_overlap=0.3):
    """The scan over every existing call dedupe_against replaced: its reference."""
    kept = []
    for c in calls:
        if not any(
            e.svtype == "DEL" and e.contig == c.contig
            and (inter := min(c.end, e.end) - max(c.start, e.start)) > 0
            and inter >= min_overlap * min(c.size, e.size)
            for e in existing
        ):
            kept.append(c)
    return kept


def test_dedupe_against_matches_the_loop():
    rng = np.random.default_rng(4)
    for _ in range(30):
        existing = []
        for _ in range(int(rng.integers(0, 300))):
            s = int(rng.integers(0, 200_000))
            size = int(rng.choice([rng.integers(-5, 60), rng.integers(50, 5000),
                                   rng.integers(5000, 150_000)]))
            existing.append(CNVCall(str(rng.choice(["chr1", "chr2"])), s, s + size,
                                    str(rng.choice(["DEL", "DUP"])), "BOTH"))
        calls = []
        for _ in range(300):
            s = int(rng.integers(0, 200_000))
            calls.append(CNVCall(str(rng.choice(["chr1", "chr2"])), s,
                                 s + int(rng.integers(-10, 800)), "DEL", "INSERT"))
        got = dedupe_against(calls, existing)
        assert [id(c) for c in got] == [id(c) for c in _dedupe_loop(calls, existing)]
