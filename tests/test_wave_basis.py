"""Wave basis of a panel of normals (cohort/wave.py): the shared megabase-scale
patterns are recovered and divided out, on the autosomes and on chrX, and a CNV
(private or common in the panel) keeps its copy ratio.

Synthetic stores: two wave patterns at 100 kb with per-genome amplitudes, 1 kb
noise, a common deletion in the panel."""

from __future__ import annotations

import numpy as np
import pytest

from svengers.cohort.pon import PanelOfNormals, build_pon
from svengers.cohort.wave import WaveBasis, build_wave_basis, decompose, wave_profile
from svengers.extract.store import EvidenceStoreWriter

N_BINS = 12_000          # 12 Mb contigs at 1 kb
RES = 100
CONTIGS = ("chr1", "chr2", "chrX")
MEAN_DEPTH = 30.0
COMMON = ("chr2", 4_000, 4_400)   # a 400 kb deletion carried by a third of the panel


def _patterns() -> dict[str, np.ndarray]:
    """Two megabase-scale patterns per contig (2, N_BINS), the same for every genome:
    sums of sinusoids of 0.8 to 6 Mb period."""
    rng = np.random.default_rng(1)
    pos = np.arange(N_BINS)
    out = {}
    for c in CONTIGS:
        rows = []
        for _ in range(2):
            periods = rng.uniform(800, 6000, 6)
            phases = rng.uniform(0, 2 * np.pi, 6)
            rows.append(sum(np.sin(2 * np.pi * pos / p + f) for p, f in zip(periods, phases, strict=True)) / 1.7)
        out[c] = np.array(rows)
    return out


def _ratio(patterns, amp, sex, seed, deletions=()):
    rng = np.random.default_rng(seed)
    ratio = {}
    for c in CONTIGS:
        level = 0.5 if (c == "chrX" and sex == "male") else 1.0
        r = level * np.exp2(amp @ patterns[c]) * rng.normal(1.0, 0.04, N_BINS)
        for (dc, s, e, f) in deletions:
            if dc == c:
                r[s:e] *= f
        ratio[c] = r
    return ratio


def _store(tmp_path, name, ratio, sex):
    path = tmp_path / f"{name}.zarr"
    w = EvidenceStoreWriter(path, sample=name, reference_id="testref", bin_size=1000)
    w.set_meta(mean_depth=MEAN_DEPTH, coverage=MEAN_DEPTH, pon=None, complete=True,
               ploidy={"chr1": 2, "chr2": 2, "chrX": 1 if sex == "male" else 2})
    for c, r in ratio.items():
        corr = np.asarray(r, dtype=np.float32) * MEAN_DEPTH
        w.write_depth(c, corr, corr, np.zeros(len(corr), dtype=bool))
    return path


@pytest.fixture(scope="module")
def panel(tmp_path_factory):
    """A panel of normals from 20 founders without wave, and its wave basis from
    them and 30 wavy genomes. A third of the 50 carry the common deletion."""
    tmp = tmp_path_factory.mktemp("wave")
    patterns = _patterns()
    rng = np.random.default_rng(7)
    paths = []
    for i in range(50):
        sex = "male" if i % 2 else "female"
        amp = np.zeros(2) if i < 20 else rng.normal(0.0, 0.08, 2)
        dels = [(COMMON[0], COMMON[1], COMMON[2], 0.5)] if i % 3 == 0 else []
        paths.append(_store(tmp, f"p{i}", _ratio(patterns, amp, sex, 100 + i, dels), sex))
    pon = tmp / "pon.zarr"
    build_pon(paths[:20], pon)
    summary = build_wave_basis(pon, paths, k=4, res=RES)
    return pon, patterns, summary


def _corrected(pon_path, ratio, sex, k=2):
    pon = PanelOfNormals(pon_path)
    basis = WaveBasis.of(pon)
    mask = {c: np.zeros(N_BINS, bool) for c in CONTIGS}
    coeffs = basis.coefficients(ratio, mask, k=k)
    return {c: ratio[c] / basis.factor(c, coeffs, N_BINS) for c in CONTIGS}, coeffs


def _sd100(r, level=1.0):
    return float(np.std(np.log2(r.reshape(-1, RES).mean(axis=1) / level)))


def test_panel_without_basis(tmp_path):
    rng = np.random.default_rng(0)
    paths = [_store(tmp_path, f"q{i}", {"chr1": rng.normal(1.0, 0.05, 2000)}, "female")
             for i in range(10)]
    pon = tmp_path / "plain.zarr"
    build_pon(paths, pon)
    assert WaveBasis.of(PanelOfNormals(pon)) is None


def test_basis_leaves_common_cnv_bins_out(panel):
    pon, _patterns_, summary = panel
    basis = WaveBasis.of(PanelOfNormals(pon))
    fit = basis._contigs[COMMON[0]]["fit"]
    assert not fit[COMMON[1] // RES: COMMON[2] // RES].any()
    assert fit.sum() > 0.8 * len(fit)
    assert not basis._contigs["chrX"]["fit"].any()        # never fitted on a sex chromosome
    assert basis._contigs["chrX"]["valid"].all()           # ... but corrected
    assert summary["n_bins_left_out"] >= 4
    assert sum(summary["explained"][:2]) > 0.8


@pytest.mark.parametrize("sex", ["female", "male"])
def test_wave_removed_autosomes_and_chrx(panel, sex):
    pon, patterns, _ = panel
    ratio = _ratio(patterns, np.array([0.12, -0.09]), sex, 999)
    out, coeffs = _corrected(pon, ratio, sex)
    assert len(coeffs) == 2
    x_level = 0.5 if sex == "male" else 1.0
    for c, level in (("chr1", 1.0), ("chr2", 1.0), ("chrX", x_level)):
        assert _sd100(ratio[c], level) > 0.1
        assert _sd100(out[c], level) < 0.02, c
        assert np.median(out[c]) == pytest.approx(level, abs=0.01)


def test_genome_without_wave_unchanged(panel):
    pon, patterns, _ = panel
    ratio = _ratio(patterns, np.zeros(2), "female", 321)
    out, _ = _corrected(pon, ratio, "female", k=4)
    for c in CONTIGS:
        assert np.abs(np.log2(out[c] / ratio[c])).max() < 0.02


@pytest.mark.parametrize("amp", [np.zeros(2), np.array([0.12, -0.09])])
def test_cnvs_keep_their_ratio(panel, amp):
    """A private 1.5 Mb deletion (6 % of the fitted bins), a 100 kb one, a duplication on chrX and the panel's
    common deletion: the correction moves none of them."""
    pon, patterns, _ = panel
    dels = [("chr1", 3_000, 4_500, 0.5), ("chr2", 9_000, 9_100, 0.5),
            ("chrX", 6_000, 7_000, 1.5), (COMMON[0], COMMON[1], COMMON[2], 0.5)]
    with_cnv = _ratio(patterns, amp, "female", 55, dels)
    without = _ratio(patterns, amp, "female", 55)
    out, _ = _corrected(pon, with_cnv, "female", k=4)
    ref, _ = _corrected(pon, without, "female", k=4)
    for c, s, e, f in dels:
        assert np.median(out[c][s:e] / ref[c][s:e]) == pytest.approx(f, abs=0.01), (c, s)
        assert np.median(out[c][s:e]) == pytest.approx(f, abs=0.03), (c, s)


def test_aneuploid_contig_excluded_from_fit(panel):
    pon, patterns, _ = panel
    ratio = _ratio(patterns, np.array([0.1, 0.05]), "female", 77)
    ratio["chr2"] = ratio["chr2"] * 1.5                      # trisomy
    pon_ = PanelOfNormals(pon)
    basis = WaveBasis.of(pon_)
    mask = {c: np.zeros(N_BINS, bool) for c in CONTIGS}
    coeffs = basis.coefficients(ratio, mask, k=2, exclude=("chr2",))
    out = ratio["chr2"] / basis.factor("chr2", coeffs, N_BINS)
    assert np.median(out) == pytest.approx(1.5, abs=0.02)
    assert _sd100(out, 1.5) < 0.03


def test_wave_profile_masked_and_low_bins():
    ratio = np.full(300, 1.0)
    ratio[:100] = 2.0
    median = np.ones(300)
    median[200:260] = 0.1                                    # no reference there
    mask = np.zeros(300, bool)
    prof = wave_profile(ratio, median, mask, 100)
    assert prof[0] == pytest.approx(1.0) and prof[1] == pytest.approx(0.0)
    assert np.isnan(prof[2])                                 # 40 usable bins of 100


def test_decompose_ignores_single_genome_cnv():
    rng = np.random.default_rng(3)
    pattern = rng.normal(0, 1, 500)
    x = np.outer(rng.normal(0, 0.1, 30), pattern) + rng.normal(0, 0.01, (30, 500))
    x[4, 100:140] -= 1.0                                     # a het deletion in one genome
    dec = decompose(x, np.ones(500, bool), k=3)
    assert abs(np.corrcoef(dec["components"][0], pattern)[0, 1]) > 0.99
    assert dec["fit"].all()                  # one carrier in 30: not a common CNV
    # the wave fitted to the carrier does not follow its deletion
    amp = np.polyfit(pattern, x[4] + np.where((np.arange(500) >= 100) & (np.arange(500) < 140), 1.0, 0.0), 1)[0]
    fitted = dec["scores"][4] @ dec["components"]
    assert np.abs(fitted - amp * pattern)[100:140].max() < 0.03


# ------------------------------------------------------------------ call


@pytest.fixture(scope="module")
def trio_panel(tmp_path_factory):
    """The golden trio (fast path) called without a panel, and two copies of a
    12-member panel of their stores: one plain, one with a wave basis."""
    import shutil

    from golden_sim import SAMPLES, build_fixture

    from svengers.call import run_call
    from svengers.config import load_config

    base = tmp_path_factory.mktemp("wavecall")
    fx = build_fixture(base / "fixture")
    res = base / "resources"
    stores = {}
    for s in SAMPLES:
        f = fx["samples"][s]
        cfg = load_config(reference={"fasta": str(fx["fasta"])}, segment={"pon_mode": "variance"})
        _vcf, stores[s] = run_call(s, base / "nopon" / s, cfg, res,
                                   depth_bedgraph=str(f["depth"]), vaf_bedgraph=str(f["vaf"]))
    members = [stores[s] for s in SAMPLES] * 4
    plain = build_pon(members, base / "plain.zarr", min_samples=8)
    with_basis = base / "wave.zarr"
    shutil.copytree(plain, with_basis)
    summary = build_wave_basis(with_basis, members, k=2, res=20)

    def call(sample, pon, out, **segment):
        f = fx["samples"][sample]
        cfg = load_config(reference={"fasta": str(fx["fasta"])},
                          segment={"pon_mode": "variance", **segment})
        return run_call(sample, base / out / sample, cfg, res, depth_bedgraph=str(f["depth"]),
                        vaf_bedgraph=str(f["vaf"]), pon_path=str(pon))

    return {"stores": stores, "plain": plain, "wave": with_basis, "call": call,
            "summary": summary, "fasta": fx["fasta"], "resources": res}


def test_call_applies_the_basis_and_keeps_depth_gc(trio_panel):
    """A call with a panel carrying a basis records its coefficients, divides the
    fitted wave out before the panel's normalisation, and keeps as depth_gc the
    GC-corrected depth before it (what panels and bases are built from).

    (Twelve copies of three related genomes are no wave panel: what the basis
    holds here is their differences. Only the mechanics are read.)"""
    from svengers.extract.store import EvidenceStore

    _vcf, st_w = trio_panel["call"]("SON", trio_panel["wave"], "wave")
    _vcf, st_p = trio_panel["call"]("SON", trio_panel["plain"], "plain")
    a, b = EvidenceStore(st_w), EvidenceStore(st_p)
    plain = EvidenceStore(trio_panel["stores"]["SON"])
    coeffs = np.array(a.meta["wave_coeffs"])
    assert len(coeffs) == 2 and b.meta["wave_coeffs"] is None
    basis = WaveBasis.of(PanelOfNormals(trio_panel["wave"]))
    for c in a.contigs:
        np.testing.assert_array_equal(a.depth_gc(c), plain.depth(c)[1])
        np.testing.assert_array_equal(a.depth(c)[2], b.depth(c)[2])
        m = ~a.depth(c)[2] & (b.depth(c)[1] > 0)
        np.testing.assert_allclose(a.depth(c)[1][m] * basis.factor(c, coeffs, len(m))[m],
                                   b.depth(c)[1][m], rtol=2e-3)


def test_pon_wave_k_zero_disables_the_basis(trio_panel):
    from svengers.extract.store import EvidenceStore

    _v, st_off = trio_panel["call"]("SON", trio_panel["wave"], "off", pon_wave_k=0)
    _v, st_p = trio_panel["call"]("SON", trio_panel["plain"], "plain2")
    a, b = EvidenceStore(st_off), EvidenceStore(st_p)
    assert a.meta["wave_coeffs"] is None
    for c in a.contigs:
        np.testing.assert_array_equal(a.depth(c)[1], b.depth(c)[1])


def test_basis_survives_a_panel_rebuilt_from_corrected_stores(trio_panel):
    """Stores called with the basis give the same panel as the calls without one."""
    called = {s: trio_panel["call"](s, trio_panel["wave"], "recalled")[1] for s in ("DAD", "MUM")}
    base = trio_panel["wave"].parent
    order = ["DAD", "MUM"] * 4
    a = build_pon([trio_panel["stores"][s] for s in order], base / "a.zarr", min_samples=4)
    b = build_pon([called[s] for s in order], base / "b.zarr", min_samples=4)
    for c in ("chr1",):
        np.testing.assert_array_equal(PanelOfNormals(a).profile(c)[0], PanelOfNormals(b).profile(c)[0])


# ------------------------------------------------------------------ QC


def test_wave_qc_reads_the_corrected_score_of_a_corrected_store():
    """The report's QC reads the score after the wave correction, against its own
    threshold, when the call applied a basis; the score as sequenced otherwise
    (a panel alone does not change what it reads)."""
    from svengers.qc import WAVE_WARN, WAVE_WARN_CORRECTED, wave_qc
    from svengers.report import child_quality

    raw = {"wave_score": 0.2, "wave_by_contig": {"chr1": 0.2}, "wave_score_pon": 0.15,
           "wave_coeffs": None}
    assert wave_qc(raw) == (0.2, {"chr1": 0.2}, WAVE_WARN)
    fixed = {**raw, "wave_score_pon": 0.03, "wave_by_contig_pon": {"chr1": 0.03},
             "wave_coeffs": [1.0, -2.0]}
    assert wave_qc(fixed) == (0.03, {"chr1": 0.03}, WAVE_WARN_CORRECTED)
    assert wave_qc({}) == (None, {}, WAVE_WARN)
    # a corrected genome at 0.06 is flagged, an uncorrected one at 0.06 is not
    assert child_quality("A", {"A": 0.06}, wave_warn={"A": WAVE_WARN_CORRECTED}) == "wavy 0.060"
    assert child_quality("A", {"A": 0.06}) == ""
