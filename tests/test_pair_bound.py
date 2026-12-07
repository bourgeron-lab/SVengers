"""The per-library bound on deletion-like pairs (breakpoints.cluster.del_pair_bound): the scan stores
every pair beyond mu + 4 sigma of |TLEN|; the caller and the cohort genotyper count those beyond a bound
raised until the insert tail's strays are rare within one PE cluster gap."""
import dataclasses

import numpy as np

from svengers.breakpoints.cluster import (
    del_pair_bound,
    keep_del_pairs,
    make_junctions,
    store_del_pair_bound,
)
from svengers.cohort.genotyper import StoreGenotyper
from svengers.config import BreakpointConfig, Config
from svengers.extract.store import PE_DEL, PE_DUP, EvidenceStore, EvidenceStoreWriter, InsertModel

INSERT = InsertModel(mu=400.0, sigma=100.0, n_pairs=1_000_000, read_length=150.0)
GENOME = 1_400_000          # gap mu + 3 sigma = 700 bp: 0.04 strays per gap = 80 tail pairs at most


def test_bound_stays_at_the_floor_when_strays_are_rare():
    frags = np.linspace(801, 1100, 50)
    assert del_pair_bound(frags, GENOME, INSERT, BreakpointConfig()) == 800.0


def test_bound_rises_until_at_most_the_allowed_strays_exceed_it():
    rng = np.random.default_rng(1)
    tail = rng.uniform(800, 1200, 1_000)
    long = np.full(500, 5_000.0)            # pairs of large deletions: beyond mu + 8 sigma, not weighed
    b = del_pair_bound(np.r_[tail, long], GENOME, INSERT, BreakpointConfig())
    assert (tail > b).sum() == 80 and (tail >= b).sum() == 81
    assert del_pair_bound(tail, GENOME, INSERT, BreakpointConfig()) == b
    # a wider gap, or a larger share allowed per gap, moves the bound the other way
    assert del_pair_bound(tail, GENOME, INSERT, BreakpointConfig(pe_del_stray_per_gap=0.08)) < b
    assert del_pair_bound(tail, 2 * GENOME, INSERT, BreakpointConfig()) < b


def test_zero_rate_is_a_fixed_number_of_sigmas():
    frags = np.full(10_000, 900.0)
    cfg = BreakpointConfig(pe_del_stray_per_gap=0.0, pe_del_min_z=4.5)
    assert del_pair_bound(frags, GENOME, INSERT, cfg) == 850.0


def _pe(pairs, orient=PE_DEL):
    return {"pos1": np.array([p[0] for p in pairs], np.uint32), "pos2": np.array([p[1] for p in pairs], np.uint32),
            "mate_tid": np.zeros(len(pairs), np.int32), "orient": np.full(len(pairs), orient, np.uint8),
            "mapq": np.full(len(pairs), 60, np.uint8)}


def test_keep_del_pairs_drops_short_deletion_pairs_only():
    dels, dup = _pe([(1_000, 1_600), (2_000, 2_800)]), _pe([(3_000, 3_100)], PE_DUP)
    pe = {k: np.r_[dels[k], dup[k]] for k in dels}
    kept = keep_del_pairs(pe, 800.0, 150.0)      # fragments 750 and 950; the duplication pair stays
    assert kept["pos1"].tolist() == [2_000, 3_000]
    assert keep_del_pairs(pe, None, 150.0) is pe


def test_make_junctions_clusters_only_pairs_beyond_the_bound():
    S, E = 100_000, 100_400       # pairs spanning a 400 bp deletion: fragments 900-830 (span + 150)
    pairs = [(S - 300 + 10 * k, E + 50) for k in range(8)]
    insert = InsertModel(mu=400.0, sigma=100.0, n_pairs=1_000_000, read_length=150.0)
    empty = {"pos": np.zeros(0, np.uint32), "side": np.zeros(0, np.uint8), "mapq": np.zeros(0, np.uint8),
             "cliplen": np.zeros(0, np.uint16)}

    def dels(bound):
        return [j for j in make_junctions(_pe(pairs), empty, insert, BreakpointConfig(), min_fragment=bound)
                if j.svtype == "DEL"]

    assert len(dels(None)) == 1 and dels(None)[0].pe == 8
    assert dels(865)[0].pe == 4                   # the four longer fragments: 870-900
    assert dels(900) == []


def _store(path, pairs, meta=None):
    w = EvidenceStoreWriter(path, sample="S1", reference_id="x", bin_size=1000)
    w.set_meta(mean_depth=30.0, coverage=30.0, ploidy={"chr1": 2}, insert_mu=400.0, insert_sigma=100.0,
               insert_n_pairs=1_000_000, read_length=150.0, **(meta or {}))
    depth = np.full(2000, 30.0, np.float32)
    w.write_depth("chr1", depth, depth, np.zeros(2000, bool))
    w.write_pe("chr1", **_pe(pairs))
    w.write_sr("chr1", np.zeros(0, np.uint32), np.zeros(0, np.uint8), np.zeros(0, np.uint8),
               np.zeros(0, np.uint16))
    w.write_cig("chr1", np.zeros(0, np.uint32), np.zeros(0, np.uint32))
    return EvidenceStore(path)


def test_the_cohort_genotyper_counts_the_pairs_the_call_counted(tmp_path):
    S, E = 500_000, 500_400
    pairs = [(S - 300 + 10 * k, E + 50) for k in range(8)]           # fragments 900-830
    # the call's bound, kept in the store
    st = _store(tmp_path / "a.evidence.zarr", pairs, {"pe_del_bound": 865.0})
    assert StoreGenotyper(st, Config())._junction_support("chr1", S, E, "DEL")[0] == 4
    # a store without one (written before 3.0): computed as `call` would, here the floor mu + 4 sigma
    st = _store(tmp_path / "b.evidence.zarr", pairs)
    assert store_del_pair_bound(st, st.insert_model(), BreakpointConfig()) == 800.0
    gtr = StoreGenotyper(st, Config())
    assert gtr.pe_del_bound == 800.0 and gtr._junction_support("chr1", S, E, "DEL")[0] == 8
    cfg = dataclasses.replace(Config(), breakpoint=BreakpointConfig(pe_del_stray_per_gap=0.0, pe_del_min_z=4.65))
    assert StoreGenotyper(st, cfg)._junction_support("chr1", S, E, "DEL")[0] == 4
