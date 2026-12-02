"""Per-bin mappability from a GenMap bedGraph (reference resource, design D-B1)."""

import gzip

import numpy as np
import pytest

from svengers.config import load_config
from svengers.reference import (
    Contig,
    MappabilityTracks,
    _runs_bin_sums,
    build_mappability,
    mappability_path,
)


def _per_base(runs, length):
    signal = np.zeros(length)
    for s, e, v in runs:
        signal[s:min(e, length)] = v
    return signal


def _bruteforce(runs, length, bin_size):
    signal = _per_base(runs, length)
    n_bins = -(-length // bin_size)
    mean = np.array([signal[i * bin_size:(i + 1) * bin_size].mean() for i in range(n_bins)])
    uniq = np.array(
        [(signal[i * bin_size:(i + 1) * bin_size] == 1.0).mean() for i in range(n_bins)]
    )
    return mean, uniq


def _random_runs(rng, length):
    """Sorted, non-overlapping runs with gaps, GenMap-like values (1/n or 0)."""
    cuts = np.sort(rng.choice(np.arange(1, length), size=40, replace=False))
    bounds = np.concatenate([[0], cuts, [length]])
    runs = []
    for s, e in zip(bounds[:-1], bounds[1:], strict=True):
        if rng.random() < 0.2:          # gap: not in the file, counts as 0
            continue
        runs.append((int(s), int(e), float(rng.choice([1.0, 0.5, 1 / 3, 0.25, 0.0]))))
    return runs


@pytest.fixture
def fasta(tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "A" * 1037 + "\n>chr2\n" + "C" * 400 + "\n")
    (tmp_path / "ref.fa.fai").write_text("chr1\t1037\t6\t1037\t1038\nchr2\t400\t1050\t400\t401\n")
    return fa


def _write_bedgraph(path, runs_by_contig):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        for contig, runs in runs_by_contig.items():
            for s, e, v in runs:
                fh.write(f"{contig}\t{s}\t{e}\t{v}\n")


def test_runs_bin_sums_matches_per_base():
    rng = np.random.default_rng(7)
    for length, bin_size in [(1037, 100), (1000, 100), (999, 7), (50, 100)]:
        runs = _random_runs(rng, length)
        s, e, v = (np.array(x) for x in zip(*runs, strict=True))
        got = _runs_bin_sums(s, e, v.astype(float), length, bin_size)
        signal = _per_base(runs, length)
        want = np.add.reduceat(signal, np.arange(0, length, bin_size))
        assert np.allclose(got, want)


def test_runs_bin_sums_empty():
    assert np.array_equal(_runs_bin_sums(np.empty(0, int), np.empty(0, int),
                                         np.empty(0), 250, 100), np.zeros(3))


@pytest.mark.parametrize("suffix", [".bedgraph", ".bedgraph.gz"])
def test_build_mappability_matches_bruteforce(tmp_path, fasta, suffix):
    rng = np.random.default_rng(3)
    runs = {"chr1": _random_runs(rng, 1037)}            # chr2 absent from the file
    bg = tmp_path / f"genmap{suffix}"
    _write_bedgraph(bg, runs)
    contigs = [Contig("chr1", 1037, "autosome"), Contig("chr2", 400, "autosome")]
    path = build_mappability(fasta, contigs, 100, tmp_path / "res", bg)
    tracks = MappabilityTracks(path)
    mean, uniq = _bruteforce(runs["chr1"], 1037, 100)
    assert np.allclose(tracks.mean("chr1"), mean, atol=1e-6)
    assert np.allclose(tracks.unique("chr1"), uniq, atol=1e-6)
    assert len(tracks.mean("chr1")) == 11                # partial last bin of 37 bp
    assert np.array_equal(tracks.mean("chr2"), np.zeros(4, np.float32))
    # cached: a second build returns the same file without re-reading
    assert build_mappability(fasta, contigs, 100, tmp_path / "res", bg) == path


def test_mappability_cache_key_follows_file_content(tmp_path, fasta):
    contigs = [Contig("chr1", 1037, "autosome")]
    bg = tmp_path / "genmap.bedgraph"
    _write_bedgraph(bg, {"chr1": [(0, 1037, 1.0)]})
    first = mappability_path(tmp_path, fasta, 100, contigs, bg)
    _write_bedgraph(bg, {"chr1": [(0, 1037, 0.5)]})
    assert mappability_path(tmp_path, fasta, 100, contigs, bg) != first


def test_overlapping_intervals_rejected(tmp_path, fasta):
    bg = tmp_path / "bad.bedgraph"
    _write_bedgraph(bg, {"chr1": [(0, 500, 1.0), (400, 900, 0.5)]})
    with pytest.raises(ValueError, match="overlapping"):
        build_mappability(fasta, [Contig("chr1", 1037, "autosome")], 100, tmp_path, bg)


def test_config_key(tmp_path):
    cfg = tmp_path / "c.toml"
    cfg.write_text('[reference]\nmappability_bedgraph = "/x/genmap.bedgraph.gz"\n')
    assert load_config(cfg).reference.mappability_bedgraph == "/x/genmap.bedgraph.gz"


def test_contig_in_several_blocks(tmp_path, fasta):
    """An unsorted file (a contig split by another) still gives the right sums."""
    bg = tmp_path / "split.bedgraph"
    bg.write_text("chr1\t0\t300\t1\nchr2\t0\t400\t0.5\nchr1\t300\t1037\t0.25\n")
    contigs = [Contig("chr1", 1037, "autosome"), Contig("chr2", 400, "autosome")]
    tracks = MappabilityTracks(build_mappability(fasta, contigs, 100, tmp_path / "r", bg))
    mean, uniq = _bruteforce([(0, 300, 1.0), (300, 1037, 0.25)], 1037, 100)
    assert np.allclose(tracks.mean("chr1"), mean) and np.allclose(tracks.unique("chr1"), uniq)
    assert np.allclose(tracks.mean("chr2"), 0.5)
