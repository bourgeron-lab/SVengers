import numpy as np
import pytest

from svengers.breakpoints.cluster import Junction
from svengers.breakpoints.resolve import (
    _fit_align,
    homology_span,
    merge_junction_sets,
    microhomology,
    recover_junctions,
)
from svengers.config import BreakpointConfig
from svengers.extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP


@pytest.fixture(scope="module")
def ref():
    rng = np.random.default_rng(123)
    return rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), size=10_000)


def _sr(entries):
    """entries: (pos, side, seq_bytes) — duplicated clips share a pileup."""
    pos = np.array([e[0] for e in entries], np.uint32)
    side = np.array([e[1] for e in entries], np.uint8)
    return (
        {
            "pos": pos,
            "side": side,
            "mapq": np.full(len(entries), 60, np.uint8),
            "cliplen": np.array([len(e[2]) for e in entries], np.uint16),
        },
        [e[2] for e in entries],
    )


def test_fit_align_exact_and_mismatch(ref):
    query = ref[3000:3060].copy()
    score, rs, re_ = _fit_align(query, ref[2000:4000])
    assert (rs, re_) == (1000, 1060)
    assert score == 2 * 60
    query[30] = ord("A") if query[30] != ord("A") else ord("C")
    score2, rs2, re2 = _fit_align(query, ref[2000:4000])
    assert (rs2, re2) == (1000, 1060)
    assert score2 == 2 * 59 - 3


def test_right_clip_downstream_is_del(ref):
    # DEL(2000, 2500): reads clipped at 2000, clip = sequence starting at 2500
    clip = bytes(ref[2500:2545])
    sr, seqs = _sr([(2000, SR_RIGHT_CLIP, clip), (2000, SR_RIGHT_CLIP, clip)])
    junctions = recover_junctions(sr, seqs, ref, BreakpointConfig())
    assert len(junctions) == 1
    j = junctions[0]
    assert (j.svtype, j.start, j.end) == ("DEL", 2000, 2500)
    assert j.precise and j.sr >= 4  # support counted on both breakpoint sides
    # base-precise up to the micro-homology it slides over: CIPOS = CIEND
    assert j.cipos == j.ciend == (-homology_span(ref, 2000, 2500)[0], homology_span(ref, 2000, 2500)[1])
    assert j.cipos[1] - j.cipos[0] == j.homlen


def test_right_clip_upstream_is_tandem_dup(ref):
    # tandem DUP(4000, 4800): read crossing copy1|copy2 junction is clipped at
    # 4800 (dup end) and its clip is the dup START sequence
    clip = bytes(ref[4000:4042])
    sr, seqs = _sr([(4800, SR_RIGHT_CLIP, clip), (4800, SR_RIGHT_CLIP, clip)])
    junctions = recover_junctions(sr, seqs, ref, BreakpointConfig())
    assert len(junctions) == 1
    j = junctions[0]
    assert (j.svtype, j.start, j.end) == ("DUP", 4000, 4800)


def test_left_clip_geometry(ref):
    # DEL seen from the right anchor: LEFT clip at 2500, clip ENDS at 2000
    del_clip = bytes(ref[1955:2000])
    # DUP seen from the left anchor: LEFT clip at 4000, clip ENDS at 4800
    dup_clip = bytes(ref[4755:4800])
    sr, seqs = _sr([
        (2500, SR_LEFT_CLIP, del_clip), (2500, SR_LEFT_CLIP, del_clip),
        (4000, SR_LEFT_CLIP, dup_clip), (4000, SR_LEFT_CLIP, dup_clip),
    ])
    junctions = recover_junctions(sr, seqs, ref, BreakpointConfig())
    kinds = {(j.svtype, j.start, j.end) for j in junctions}
    assert ("DEL", 2000, 2500) in kinds
    assert ("DUP", 4000, 4800) in kinds


def test_noise_clip_no_junction(ref):
    rng = np.random.default_rng(7)
    noise = bytes(rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), size=45))
    sr, seqs = _sr([(3000, SR_RIGHT_CLIP, noise), (3000, SR_RIGHT_CLIP, noise)])
    assert recover_junctions(sr, seqs, ref, BreakpointConfig()) == []


def test_single_clip_below_support_threshold(ref):
    clip = bytes(ref[2500:2545])
    sr, seqs = _sr([(2000, SR_RIGHT_CLIP, clip), (2000, SR_RIGHT_CLIP, b"")])
    # only one usable clip (min support 2, and min_sr pileup needs the pair)
    assert recover_junctions(sr, seqs, ref, BreakpointConfig()) == []


def test_microhomology():
    base = np.frombuffer(b"AAAATTTTCCCCGGGGACGTACGTAAAATTTT", dtype=np.uint8)
    # ref[0:4] == ref[24:28] == AAAA and ref[4:8] == ref[28:32] == TTTT
    assert microhomology(base, 4, 28) == 8  # 4 forward (TTTT) + 4 backward (AAAA)
    assert homology_span(base, 4, 28) == (4, 4)
    assert homology_span(base, 8, 28) == (0, 0)   # ref[7] T != ref[27] A, ref[8] C != ref[28] T
    rng = np.random.default_rng(1)
    rand = rng.choice(np.frombuffer(b"ACGT", dtype=np.uint8), size=1000)
    assert microhomology(rand, 100, 600) <= 4  # random: tiny by chance


def test_merge_junction_sets_refines_and_appends():
    pe_junc = Junction(
        svtype="DUP", start=3990, end=4810, cipos=(-200, 200), ciend=(-200, 200),
        pe=6, sr_start=0, sr_end=0, precise=False,
    )
    resolved = [
        Junction("DUP", 4000, 4800, (-3, 4), (-3, 4), 0, 3, 3, True, homlen=7),
        Junction("DEL", 8000, 8300, (0, 0), (0, 0), 0, 2, 2, True, homlen=2),
    ]
    merged = merge_junction_sets([pe_junc], resolved)
    assert len(merged) == 2
    dup = next(j for j in merged if j.svtype == "DUP")
    assert (dup.start, dup.end, dup.precise, dup.homlen) == (4000, 4800, True, 7)
    assert dup.cipos == dup.ciend == (-3, 4)   # the resolved junction's homology interval
    assert dup.pe == 6  # PE support preserved
    assert any(j.svtype == "DEL" and j.start == 8000 for j in merged)


def test_alignment_budget_keeps_strongest_pileups(ref):
    # one strong pileup (4 clips, capped at resolve_max_clips=3 alignments) +
    # many weak ones (2 clips each); a budget of 3 is exhausted by the strong
    # pileup and every weak pileup is skipped (the check is per pileup: a
    # pileup that starts under budget realigns all its clips)
    clip = bytes(ref[2500:2545])
    entries = [(2000, SR_RIGHT_CLIP, clip)] * 4
    for k in range(20):
        # target within the +/-2kb realignment window of the clip position
        weak = bytes(ref[4200 + 60 * k : 4245 + 60 * k])
        entries += [(3100 + 40 * k, SR_RIGHT_CLIP, weak)] * 2
    sr, seqs = _sr(entries)
    cfg = BreakpointConfig(resolve_max_alignments=3)
    junctions = recover_junctions(sr, seqs, ref, cfg)
    assert [(j.svtype, j.start, j.end) for j in junctions] == [("DEL", 2000, 2500)]
    # no budget: the weak pileups also realign (sanity that the cap did the cut)
    assert len(recover_junctions(sr, seqs, ref, BreakpointConfig())) > 1


def test_sr_index_matches_linear_scan():
    """_SRIndex (binary search) picks the same pileup as the linear scan,
    including the first of equal-support pileups."""
    import random

    from svengers.breakpoints.cluster import (
        SR_LEFT_CLIP,
        SR_RIGHT_CLIP,
        SRBreakpoint,
        _nearest_sr,
        _SRArrayIndex,
        _SRIndex,
    )

    rng = random.Random(3)
    bps = [SRBreakpoint(pos=rng.randrange(0, 50_000), side=rng.choice((SR_LEFT_CLIP, SR_RIGHT_CLIP)),
                        n=rng.randint(2, 6), mean_mapq=60.0, max_cliplen=30) for _ in range(2000)]
    bps.sort(key=lambda b: b.pos)
    idx = _SRIndex(bps)
    arr = _SRArrayIndex({k: np.array([getattr(b, k) for b in bps]) for k in ("pos", "side", "n")})
    for _ in range(3000):
        lo = rng.randrange(0, 50_000)
        hi = lo + rng.randrange(0, 1500)
        side = rng.choice((SR_LEFT_CLIP, SR_RIGHT_CLIP))
        best = _nearest_sr(bps, side, lo, hi)
        assert idx.nearest(side, lo, hi) is best
        assert arr.nearest(side, lo, hi) == (None if best is None else (best.pos, best.n))


def test_may_reach_never_drops_a_passing_alignment():
    """The seed filter in front of _fit_align is exact: whenever it says no,
    the alignment scores below the threshold (clips mutated up to and past
    the edit allowance, near-copies, repeats, Ns)."""
    from svengers.breakpoints.resolve import _MATCH, _may_reach

    rng = np.random.default_rng(5)
    bases = np.frombuffer(b"ACGTN", np.uint8)
    n_pass = n_cut = 0
    for _ in range(4000):
        ref = rng.choice(bases[:4], size=int(rng.integers(60, 600)))
        if rng.random() < 0.3:   # a repeat: two copies of a segment
            a, b, k = (int(x) for x in rng.integers(0, len(ref) // 2, 3))
            ref[b:b + k] = ref[a:a + k][: len(ref[b:b + k])]
        m = int(rng.integers(20, 120))
        s = int(rng.integers(0, max(len(ref) - m, 1)))
        q = bytearray(ref[s:s + m].tobytes() if rng.random() < 0.8 else
                      rng.choice(bases, size=m).tobytes())
        for _ in range(int(rng.integers(0, 12))):   # mismatches, insertions, deletions
            op, k = rng.integers(0, 3), int(rng.integers(0, len(q)))
            if op == 0:
                q[k] = int(rng.choice(bases))
            elif op == 1:
                q.insert(k, int(rng.choice(bases[:4])))
            elif len(q) > 20:
                del q[k]
        q = bytes(q)
        min_score = _MATCH * 0.85 * len(q)
        score = _fit_align(np.frombuffer(q, np.uint8), ref)[0]
        if not _may_reach(q, ref.tobytes(), min_score):
            n_cut += 1
            assert score < min_score
        n_pass += score >= min_score
    assert n_pass > 300 and n_cut > 300   # both sides exercised


def test_merge_junction_sets_matches_the_loop():
    """The indexed merge refines the same junctions as the loop over every
    junction (first in list order, coordinates moved by earlier matches)."""
    import copy

    from svengers.breakpoints.resolve import _merge_junction_sets_loop

    rng = np.random.default_rng(2)
    for _ in range(30):
        def junc():
            s = int(rng.integers(0, 5000))
            return Junction(str(rng.choice(["DEL", "DUP"])), s, s + int(rng.integers(50, 400)),
                            (-9, 9), (-9, 9), int(rng.integers(0, 4)), int(rng.integers(0, 4)),
                            int(rng.integers(0, 4)), False, homlen=int(rng.integers(-1, 3)),
                            cig=int(rng.integers(0, 3)))
        primary = [junc() for _ in range(int(rng.integers(0, 200)))]
        recovered = [junc() for _ in range(int(rng.integers(0, 200)))]
        a = merge_junction_sets(copy.deepcopy(primary), copy.deepcopy(recovered))
        b = _merge_junction_sets_loop(copy.deepcopy(primary), copy.deepcopy(recovered), 50)
        assert a == b
