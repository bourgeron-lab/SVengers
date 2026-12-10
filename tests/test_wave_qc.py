"""Wave QC (wave_qc.py): scores before and after the wave correction, what the wave
follows (regional GC, replication timing) and the per-genome wave track."""

from __future__ import annotations

import gzip

import numpy as np
import pytest
from test_wave_basis import CONTIGS, N_BINS, RES, _patterns, _ratio, panel, trio_panel  # noqa: F401

from svengers import wave_qc as wq
from svengers.cohort.pon import PanelOfNormals


def _covariates(patterns):
    """GC following the first pattern, replication timing the second (per 100 kb)."""
    gc = {c: 0.41 + 0.04 * patterns[c][0] for c in CONTIGS}
    timing = {c: (np.arange(N_BINS // RES) * RES * 1000,
                  50 + 20 * patterns[c][1].reshape(-1, RES).mean(axis=1)) for c in CONTIGS}
    return gc, timing


def _qc(pon_path, ratio, patterns, sex="female", k=2):
    gc, timing = _covariates(patterns)
    ploidy = {"chr1": 2, "chr2": 2, "chrX": 1 if sex == "male" else 2}
    mask = {c: np.zeros(N_BINS, bool) for c in CONTIGS}
    nfrac = {c: np.zeros(N_BINS) for c in CONTIGS}
    return wq.wave_qc("S", ratio, mask, ploidy, PanelOfNormals(pon_path), gc, nfrac, timing,
                      1000, k=k)


@pytest.fixture(autouse=True)
def _small_genome(monkeypatch):
    monkeypatch.setattr(wq, "MIN_BINS", 100)   # 240 autosomal wave bins here


@pytest.mark.parametrize("amp, cause", [
    (np.array([0.15, 0.0]), "gc"),
    (np.array([0.0, 0.15]), "replication_timing"),
    (np.array([0.0, -0.15]), "replication_timing_reversed"),
    (np.zeros(2), "none"),
])
def test_cause_follows_the_covariate(panel, amp, cause):  # noqa: F811
    pon, patterns, _ = panel
    row, _track = _qc(pon, _ratio(patterns, amp, "female", 901), patterns)
    assert row["cause"] == cause
    if cause != "none":
        assert row["joint_r2"] > 0.5
        assert row["noise100_after"] < 0.5 * row["noise100_before"]
        # (12 Mb contigs are too short for the spectral wave score: None here)


def test_unexplained_wave(panel, monkeypatch):  # noqa: F811
    """A wave neither covariate follows."""
    pon, patterns, _ = panel
    gc, timing = _covariates(patterns)
    flat = {c: np.full(N_BINS, 0.41) + np.random.default_rng(3).normal(0, 0.01, N_BINS)
            for c in CONTIGS}
    row, _ = wq.wave_qc("S", _ratio(patterns, np.array([0.15, 0.1]), "female", 902),
                        {c: np.zeros(N_BINS, bool) for c in CONTIGS},
                        {"chr1": 2, "chr2": 2, "chrX": 2}, PanelOfNormals(pon), flat,
                        {c: np.zeros(N_BINS) for c in CONTIGS}, None, 1000, k=2)
    assert row["cause"] == "unexplained" and row["rt_r2"] is None


def test_track_is_the_fitted_wave(panel, tmp_path):  # noqa: F811
    pon, patterns, _ = panel
    amp = np.array([0.12, -0.08])
    row, track = _qc(pon, _ratio(patterns, amp, "male", 903), patterns, sex="male")
    assert set(track) == set(CONTIGS)          # chrX corrected, not fitted
    for c in CONTIGS:
        truth = (amp @ patterns[c]).reshape(-1, RES).mean(axis=1)
        starts, vals = track[c]
        got = vals - np.median(vals)
        np.testing.assert_allclose(got, (truth - np.median(truth))[starts // (RES * 1000)],
                                   atol=0.03)
    path = tmp_path / "S.wave.bedgraph.gz"
    wq.write_track(path, "S", track, RES * 1000, row["wave_k"])
    lines = gzip.open(path, "rt").read().splitlines()
    assert lines[0].startswith("#") and lines[1].split("\t")[:3] == ["chr1", "0", "100000"]
    line = wq.format_row(row).split("\t")
    assert len(line) == len(wq.COLUMNS) and line[wq.COLUMNS.index("cause")] == row["cause"]


def test_timing_table_round_trip(tmp_path):
    path = tmp_path / "rt.tsv.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("# source\ncontig\tstart\tend\tvalue\tn_points\n")
        fh.write("chr1\t0\t100000\t61.5\t10\nchr1\t200000\t300000\t20.0\t9\n")
    t = wq.read_timing(path)
    np.testing.assert_array_equal(t["chr1"][0], [0, 200000])
    np.testing.assert_array_equal(wq.per_wave_bin(t["chr1"], 3, 100000), [61.5, np.nan, 20.0])


def test_call_records_the_qc_and_the_command_reads_it(trio_panel, tmp_path):  # noqa: F811
    """A call with a basis keeps its QC row in the store; wave-qc on that store gives
    the same row (the call's coefficients, not refitted) and writes the track."""
    from typer.testing import CliRunner

    from svengers.cli import app
    from svengers.extract.store import EvidenceStore

    _vcf, st = trio_panel["call"]("SON", trio_panel["wave"], "qc")
    meta = EvidenceStore(st).meta
    assert meta["wave_qc"]["wave_coeffs"] == ",".join(f"{v:.4f}" for v in meta["wave_coeffs"])
    out = tmp_path / "wave_qc.tsv"
    res = CliRunner().invoke(app, [
        "wave-qc", str(st), "--out", str(out), "--fasta", str(trio_panel["fasta"]),
        "--resources", str(trio_panel["resources"]), "--tracks-dir", str(tmp_path / "tracks"),
    ])
    assert res.exit_code == 0, res.output
    header, row = (line.split("\t") for line in out.read_text().splitlines())
    got = dict(zip(header, row, strict=True))
    assert got["sample"] == "SON" and got["wave_k"] == "2"
    assert got["wave_coeffs"] == meta["wave_qc"]["wave_coeffs"]
    assert got["wave_score_corrected"] == wq.format_row(
        {"wave_score_corrected": meta["wave_score_pon"]}).split("\t")[3]
    assert got["cause"] == meta["wave_qc"]["cause"]
    assert (tmp_path / "tracks" / "SON.wave.bedgraph.gz").exists()
