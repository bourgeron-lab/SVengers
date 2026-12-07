"""PE/SR junction geometry of make_junctions (breakpoints/cluster.py)."""
import numpy as np

from svengers.breakpoints.cluster import make_junctions
from svengers.config import BreakpointConfig
from svengers.extract.store import PE_DEL, PE_DUP, SR_LEFT_CLIP, SR_RIGHT_CLIP, InsertModel

INSERT = InsertModel(mu=342.0, sigma=74.0, n_pairs=1_000_000)


def _pe(pairs, orient):
    return {"pos1": np.array([p[0] for p in pairs], np.uint32), "pos2": np.array([p[1] for p in pairs], np.uint32),
            "mate_tid": np.zeros(len(pairs), np.int32), "orient": np.full(len(pairs), orient, np.uint8),
            "mapq": np.full(len(pairs), 60, np.uint8)}


def _sr(clips):
    clips = sorted(clips)
    return {"pos": np.array([c[0] for c in clips], np.uint32), "side": np.array([c[1] for c in clips], np.uint8),
            "mapq": np.full(len(clips), 60, np.uint8), "cliplen": np.full(len(clips), 40, np.uint16)}


def test_small_tandem_dup_takes_left_clips_at_start_and_right_clips_at_end():
    """A 538 bp tandem DUP [S, E) smaller than the insert (real Platinum case): everted pairs inside the copy,
    LEFT clips at S, RIGHT clips at E, plus a stray clip pileup of each side inside the copy."""
    S, E = 43_696_475, 43_697_013
    pairs = [(S + 5 * k, S + 150 + 15 * k) for k in range(12)]
    clips = [(S, SR_LEFT_CLIP)] * 7 + [(E, SR_RIGHT_CLIP)] * 12 + \
            [(S + 249, SR_RIGHT_CLIP)] * 2 + [(S + 292, SR_LEFT_CLIP)] * 2
    j = [x for x in make_junctions(_pe(pairs, PE_DUP), _sr(clips), INSERT, BreakpointConfig()) if x.svtype == "DUP"]
    assert len(j) == 1
    assert (j[0].start, j[0].end) == (S, E) and j[0].precise
    assert j[0].pe == 12 and j[0].sr_start == 7 and j[0].sr_end == 12


def test_deletion_takes_right_clips_at_start_and_left_clips_at_end():
    S, E = 100_000, 102_000
    pairs = [(S - 300 + 10 * k, E + 50 + 10 * k) for k in range(8)]
    clips = [(S, SR_RIGHT_CLIP)] * 5 + [(E, SR_LEFT_CLIP)] * 6
    j = [x for x in make_junctions(_pe(pairs, PE_DEL), _sr(clips), INSERT, BreakpointConfig()) if x.svtype == "DEL"]
    assert len(j) == 1
    assert (j[0].start, j[0].end) == (S, E) and j[0].pe == 8 and j[0].sr == 11


def test_deletion_end_window_follows_the_read_length():
    """The right breakpoint is searched up to one read length past the first reverse read
    (pos2_lo + read length), the read length of the sample's scan: 150 was hard-coded
    whatever the reads (plan 2.6b). A left-clip pileup 130 bp past pos2_lo is in reach
    of 150 bp reads, not of 100 bp reads."""
    S, E = 100_000, 102_000
    pairs = [(S - 300 + 10 * k, E + 10 * k) for k in range(8)]
    clips = [(S, SR_RIGHT_CLIP)] * 5 + [(E + 130, SR_LEFT_CLIP)] * 6
    for rl, precise in ((150.0, True), (100.0, False)):
        insert = InsertModel(mu=342.0, sigma=74.0, n_pairs=1_000_000, read_length=rl)
        j = [x for x in make_junctions(_pe(pairs, PE_DEL), _sr(clips), insert, BreakpointConfig())
             if x.svtype == "DEL"]
        assert len(j) == 1 and j[0].precise is precise
        assert (j[0].end == E + 130) is precise
