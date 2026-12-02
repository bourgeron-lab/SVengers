"""Panel of normals schema 0.3: the depth it is built from (depth_gc, refusal of
PoN-normalised stores), the founders' heterozygous-site density, the centred and
masked SVD fit, reading of 0.2 panels, and `call` in variance mode unchanged
against an equivalent 0.2 panel.

Synthetic stores (known depth and BAF) for the unit tests; the golden simulator
(tests/golden_sim.py, fast path) for the `call` ones."""

from __future__ import annotations

import shutil
from pathlib import Path

import numpy as np
import pytest
import zarr

from svengers.cohort.pon import (
    PON_SCHEMA,
    PanelOfNormals,
    build_pon,
    fit_svd_coefficients,
)
from svengers.extract.store import EvidenceStore, EvidenceStoreWriter

N_BINS = 1000
MEAN_DEPTH = 30.0
PROFILE_KEYS = ("median", "mad", "centre", "spread", "modal_frac", "consistent_frac", "refminor")


def _store(tmp_path, name, ratio, *, contig="chr1", sex="female", bin_size=1000,
           pon=None, depth_gc=None, baf=None, extra_contigs=None):
    """A synthetic evidence store. ``ratio``: the depth_corr copy ratio;
    ``pon``: the meta of a store called with a panel (its depth_corr then
    PoN-normalised); ``depth_gc``: the pre-PoN ratio, written as depth_gc;
    ``baf``: {contig: (pos, vaf)}."""
    path = tmp_path / f"{name}.zarr"
    w = EvidenceStoreWriter(path, sample=name, reference_id="testref", bin_size=bin_size)
    w.set_meta(mean_depth=MEAN_DEPTH, coverage=MEAN_DEPTH, pon=pon,
               ploidy={"chr1": 2, "chrX": 1 if sex == "male" else 2})
    contigs = {contig: (ratio, depth_gc), **(extra_contigs or {})}
    for c, (r, gc) in contigs.items():
        corr = np.asarray(r, dtype=np.float32) * MEAN_DEPTH
        w.write_depth(c, corr, corr, np.zeros(len(corr), dtype=bool))
        if gc is not None:
            w.write_depth_gc(c, np.asarray(gc, dtype=np.float32) * MEAN_DEPTH)
    for c, (pos, vaf) in (baf or {}).items():
        w.write_baf(c, np.asarray(pos), np.asarray(vaf), np.zeros(len(pos), np.uint16))
    return path


def _ratios(n=12, seed=0):
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        r = rng.normal(1.0, 0.05, N_BINS)
        r[100] = rng.normal(0.5, 0.02)              # reference bias
        r[200] = 0.5 if i < 5 else 1.0              # common deletion
        out.append(r)
    return out


def _arrays(path):
    root = zarr.open_group(str(path), mode="r")
    return {f"{c}/{k}": root[c][k][:] for c in root.group_keys() for k in root[c].array_keys()}


# ------------------------------------------------------------------ depth input


def test_pon_normalised_store_without_depth_gc_is_refused(tmp_path):
    ratios = _ratios()
    paths = [_store(tmp_path, f"N{i}", r) for i, r in enumerate(ratios[:-1])]
    # called with a panel by svengers < 3.0: depth_corr divided by it, no depth_gc
    paths.append(_store(tmp_path, "OLD", np.ones(N_BINS), pon="/panels/old.pon.zarr"))
    out = tmp_path / "pon.zarr"
    with pytest.raises(ValueError, match="depth_gc"):
        build_pon(paths, out, min_samples=5)
    assert not out.exists()                         # checked before anything is written


def test_depth_gc_is_read_instead_of_the_normalised_depth(tmp_path):
    """Stores called with a panel (depth_corr normalised, depth_gc kept) give the
    panel the stores of the same genomes called without one give."""
    ratios = _ratios()
    (tmp_path / "plain").mkdir()
    (tmp_path / "called").mkdir()
    plain = [_store(tmp_path / "plain", f"N{i}", r) for i, r in enumerate(ratios)]
    called = [
        _store(tmp_path / "called", f"N{i}", np.ones(N_BINS) if i % 2 else r,
               pon="/panels/p.pon.zarr" if i % 2 else None,
               depth_gc=r if i % 2 else None)
        for i, r in enumerate(ratios)
    ]
    a = build_pon(plain, tmp_path / "a.zarr", min_samples=5)
    b = build_pon(called, tmp_path / "b.zarr", min_samples=5)
    arr_a, arr_b = _arrays(a), _arrays(b)
    assert sorted(arr_a) == sorted(arr_b)
    for key in arr_a:
        np.testing.assert_array_equal(arr_a[key], arr_b[key], err_msg=key)
    attrs_a, attrs_b = PanelOfNormals(a).meta, PanelOfNormals(b).meta
    assert attrs_a["schema_version"] == attrs_b["schema_version"] == PON_SCHEMA == "0.3"
    assert attrs_a["depth_input"] == "depth_corr"
    assert attrs_b["depth_input"] == "mixed"
    assert attrs_b["depth_inputs"] == ["depth_corr", "depth_gc"] * 6
    assert attrs_b["input_schemas"] == [EvidenceStore(called[0]).meta["schema_version"]] * 12
    # the bias and the common deletion are in the profile, not the flat normalised depth
    centre, *_ = PanelOfNormals(b).modal("chr1")
    assert centre[100] == pytest.approx(0.5, abs=0.05) and centre[200] == pytest.approx(1.0)


# ------------------------------------------------------------------ het density


def _het_sites(rng, n_bins, bin_size, het_per_bin, hom_per_bin=0):
    """Sites spread over the first ``n_bins`` bins: ``het_per_bin`` at VAF ~0.5
    and ``hom_per_bin`` at VAF 0.02 / 1.0 per bin."""
    pos, vaf = [], []
    for b in range(n_bins):
        offs = rng.choice(bin_size, het_per_bin + hom_per_bin, replace=False)
        pos.extend(b * bin_size + offs)
        vaf.extend(rng.uniform(0.35, 0.65, het_per_bin))
        vaf.extend(rng.choice([0.02, 1.0], hom_per_bin))
    return np.array(pos, np.uint32), np.array(vaf, np.float32)


@pytest.mark.parametrize("bin_size", [1000, 500])
def test_het_density_per_bin_and_sex(tmp_path, bin_size):
    """Autosome: mean over the founders with BAF of the heterozygous sites per kb
    (homozygous sites not counted, a founder without BAF left out). chrX: per sex,
    a man without heterozygous sites outside the PAR."""
    rng = np.random.default_rng(5)
    paths = []
    for i in range(12):
        sex = "male" if i < 6 else "female"
        a_pos, a_vaf = _het_sites(rng, 100, bin_size, 2, 3)          # bins 0-99
        b_pos, b_vaf = _het_sites(rng, 100, bin_size, 1 if i % 2 else 3)  # bins 100-199
        b_pos += 100 * bin_size
        x_pos, x_vaf = _het_sites(rng, 50, bin_size, 0 if sex == "male" else 2, 2)
        baf = {"chr1": (np.r_[a_pos, b_pos], np.r_[a_vaf, b_vaf]), "chrX": (x_pos, x_vaf)}
        x_ratio = np.full(N_BINS, 0.5 if sex == "male" else 1.0)
        paths.append(_store(tmp_path, f"F{i}", np.ones(N_BINS), sex=sex, bin_size=bin_size,
                            baf=None if i == 11 else baf,
                            extra_contigs={"chrX": (x_ratio, None)}))
    pon = PanelOfNormals(build_pon(paths, tmp_path / "pon.zarr", min_samples=5))
    per_kb = 1000.0 / bin_size
    d = pon.het_density("chr1")
    assert d.dtype == np.float32 and len(d) == N_BINS
    assert np.allclose(d[:100], 2 * per_kb)
    assert np.allclose(d[100:200], (5 * 1 + 6 * 3) / 11 * per_kb)  # 11 founders with BAF
    assert np.all(d[200:] == 0)
    assert pon.root["chr1"].attrs["n_het_all"] == 11
    assert np.allclose(pon.het_density("chrX", "female")[:50], 2 * per_kb)
    assert np.all(pon.het_density("chrX", "male") == 0)
    assert pon.root["chrX"].attrs["n_het_female"] == 5   # the twelfth (female) has no BAF
    assert pon.meta["baf_sources"][11] is None and pon.meta["het_vaf"] == [0.15, 0.85]


# ------------------------------------------------------------------ SVD


def test_svd_coefficients_centred_on_the_panel_mean():
    """y = mean + V'c: the centred fit recovers c, a fit of the uncentred vector
    does not; masked bins with any value do not move it."""
    rng = np.random.default_rng(4)
    n = 400
    q, _ = np.linalg.qr(rng.normal(size=(n, 2)))
    comps = q.T                                     # (2, n), orthonormal rows
    mean = 0.3 + 0.2 * np.sin(np.arange(n) / 15)    # the panel's mean log-ratio
    c = np.array([1.5, -0.8])
    x = mean + comps.T @ c + rng.normal(0, 0.01, n)
    fit = np.ones(n, bool)
    assert np.allclose(fit_svd_coefficients(x, fit, comps, mean), c, atol=0.05)
    assert not np.allclose(fit_svd_coefficients(x, fit, comps, None), c, atol=0.3)
    x2 = x.copy()
    x2[:60] = -10.0                                 # zero depth / masked
    fit[:60] = False
    assert np.allclose(fit_svd_coefficients(x2, fit, comps, mean), c, atol=0.05)


@pytest.fixture()
def svd_panel(tmp_path):
    rng = np.random.default_rng(3)
    wave = 0.25 * np.sin(2 * np.pi * np.arange(N_BINS) / 200)
    paths = []
    for i, amp in enumerate(rng.normal(0.0, 1.0, 30)):
        ratio = rng.normal(1.0, 0.03, N_BINS) * np.exp2(amp * wave)
        paths.append(_store(tmp_path, f"S{i}", ratio))
    pon = PanelOfNormals(build_pon(paths, tmp_path / "pon.zarr", min_samples=8, denoise_k=3))
    clean = rng.normal(1.0, 0.03, N_BINS) * np.exp2(2.5 * wave)
    return pon, clean


def _coeffs(pon, ratio, mask, robust=False, old=False):
    g = pon.root["chr1"]
    bins, comps = g["svd_bins"][:], g["svd_components"][:]
    median = g["median_all"][:]
    out = ratio / median
    if old:   # schema 0.2 apply: uncentred dot product over every SVD bin
        return comps @ np.log2(np.maximum(out[bins], 1e-3))
    vals = out[bins]
    fit = ~mask[bins] & (vals > 0)
    return fit_svd_coefficients(np.log2(np.maximum(vals, 1e-3)), fit, comps,
                                g["svd_mean"][:], robust=robust)


def test_svd_fit_does_not_chase_the_samples_own_cnv(svd_panel):
    """A planted homozygous deletion (zero depth) and a masked stretch of garbage
    next to a het deletion: the coefficients are those of the genome with the het
    deletion alone (zero-depth and masked bins are out of the fit; the 0.2 dot
    product over every bin was dragged by the -10 of the zero bins), close to the
    CNV-free ones; the wave is removed, the deletions are kept."""
    pon, clean = svd_panel
    no_mask = np.zeros(N_BINS, bool)
    het = clean.copy()
    het[400:450] *= 0.5                             # het deletion
    target = het.copy()
    target[300:330] = 0.0                           # homozygous deletion
    target[700:740] = 3.0                           # masked garbage
    mask = no_mask.copy()
    mask[700:740] = True
    ref = _coeffs(pon, clean, no_mask)
    new = _coeffs(pon, target, mask)
    old = _coeffs(pon, target, mask, old=True)
    scale = np.linalg.norm(ref)
    het_only = _coeffs(pon, het, no_mask)
    np.testing.assert_allclose(new, het_only, atol=0.01 * scale)
    assert np.linalg.norm(new - ref) < 0.15 * scale
    drag_old = np.linalg.norm(old - _coeffs(pon, het, no_mask, old=True))
    assert drag_old > 20 * np.linalg.norm(new - het_only)

    raw, _ = pon.normalize("chr1", target, mask, denoise=False)
    out, out_mask = pon.normalize("chr1", target, mask, denoise=True)
    ok = np.ones(N_BINS, bool)
    ok[300:330] = ok[400:450] = ok[700:740] = False
    assert np.std(np.log2(out[ok])) < 0.5 * np.std(np.log2(raw[ok]))
    assert np.median(out[400:450]) == pytest.approx(0.5, abs=0.08)
    assert np.all(out[300:330] == 0)
    assert out_mask[700:740].all()


def test_robust_svd_fit_resists_a_large_cnv(svd_panel):
    """A het deletion pulls the plain least squares (it is neither masked nor at
    zero depth); the Huber fit ([segment] pon_svd_robust) stays closer to the
    CNV-free coefficients."""
    pon, clean = svd_panel
    mask = np.zeros(N_BINS, bool)
    target = clean.copy()
    target[500:650] *= 0.5
    ref = _coeffs(pon, clean, mask)
    plain = _coeffs(pon, target, mask)
    robust = _coeffs(pon, target, mask, robust=True)
    assert np.linalg.norm(robust - ref) < 0.5 * np.linalg.norm(plain - ref)
    out, _ = pon.normalize("chr1", target, mask, robust=True)
    assert np.median(out[500:650]) == pytest.approx(0.5, abs=0.08)


# ------------------------------------------------------------------ schema 0.2


def _as_schema_02(src: Path, dst: Path) -> Path:
    """A copy of a 0.3 panel without what 0.3 added: what `pon build` < 3.0 wrote
    from the same stores."""
    shutil.copytree(src, dst)
    root = zarr.open_group(str(dst), mode="r+")
    for key in ("input_schemas", "depth_inputs", "depth_input", "baf_sources", "het_vaf"):
        root.attrs.pop(key, None)
    root.attrs["schema_version"] = "0.2"
    for c in root.group_keys():
        for name in list(root[c].array_keys()):
            if name.startswith("het_density_") or name == "svd_mean":
                shutil.rmtree(dst / c / name)
        for key in [k for k in root[c].attrs if k.startswith("n_het_")]:
            root[c].attrs.pop(key)
    return dst


def test_schema_02_panel_still_read(tmp_path, svd_panel):
    pon3, clean = svd_panel
    pon2 = PanelOfNormals(_as_schema_02(Path(pon3.path), tmp_path / "pon02.zarr"))
    assert pon2.meta["schema_version"] == "0.2" and pon2.het_density("chr1") is None
    mask = np.zeros(N_BINS, bool)
    for a, b in zip(pon3.normalize_variance("chr1", clean, mask),
                    pon2.normalize_variance("chr1", clean, mask), strict=True):
        if a is None:
            assert b is None
        else:
            np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(pon3.normalize("chr1", clean, mask, denoise=False)[0],
                                  pon2.normalize("chr1", clean, mask, denoise=False)[0])
    # SVD without svd_mean: masked fit of the uncentred vector, still removes the wave
    raw, _ = pon2.normalize("chr1", clean, mask, denoise=False)
    out, _ = pon2.normalize("chr1", clean, mask)
    assert np.std(np.log2(out)) < 0.5 * np.std(np.log2(raw))


# ------------------------------------------------------------------ call


@pytest.fixture(scope="module")
def trio_calls(tmp_path_factory):
    """The golden trio on the fast path (depth + VAF bedgraphs), called without a
    panel; a 12-member panel of their stores (each 4 times: 8 men, 4 women)."""
    from golden_sim import SAMPLES, build_fixture

    from svengers.call import run_call
    from svengers.config import load_config

    base = tmp_path_factory.mktemp("pon03")
    fx = build_fixture(base / "fixture")
    res = base / "resources"
    cfg = load_config(reference={"fasta": str(fx["fasta"])}, segment={"pon_mode": "variance"})
    stores = {}
    for s in SAMPLES:
        f = fx["samples"][s]
        _vcf, stores[s] = run_call(s, base / "nopon" / s, cfg, res,
                                   depth_bedgraph=str(f["depth"]), vaf_bedgraph=str(f["vaf"]))
    pon3 = build_pon([stores[s] for s in SAMPLES] * 4, base / "pon03.zarr", min_samples=8)
    pon2 = _as_schema_02(pon3, base / "pon02.zarr")

    def call(sample, pon, out):
        f = fx["samples"][sample]
        return run_call(sample, base / out / sample, cfg, res, depth_bedgraph=str(f["depth"]),
                        vaf_bedgraph=str(f["vaf"]), pon_path=str(pon))

    return {"stores": stores, "pon3": pon3, "pon2": pon2, "call": call, "base": base}


def _records(vcf):
    import pysam

    with pysam.VariantFile(str(vcf)) as fh:
        return [str(r) for r in fh]


def test_call_with_pon03_matches_pon02_in_variance_mode(trio_calls):
    """Variance mode reads only the depth profiles, which 0.3 computes as 0.2 did:
    the same ratio, mask, spread and calls with either panel. The store keeps the
    GC-corrected depth as depth_gc: the depth_corr of the call without a panel."""
    vcf3, st3 = trio_calls["call"]("SON", trio_calls["pon3"], "with03")
    vcf2, st2 = trio_calls["call"]("SON", trio_calls["pon2"], "with02")
    a, b, plain = EvidenceStore(st3), EvidenceStore(st2), EvidenceStore(trio_calls["stores"]["SON"])
    assert a.meta["pon_mode"] == "variance"
    for c in a.contigs:
        for k in ("depth_raw", "depth_corr", "mask", "depth_gc", "pon_sd", "pon_refminor"):
            if k in a.root[c] or k in b.root[c]:
                np.testing.assert_array_equal(a.root[c][k][:], b.root[c][k][:], err_msg=f"{c}/{k}")
        np.testing.assert_array_equal(a.depth_gc(c), plain.depth(c)[1])
        assert plain.depth_gc(c) is None
    assert not np.array_equal(a.depth("chr1")[1], plain.depth("chr1")[1])
    assert _records(vcf3) == _records(vcf2)


def test_panel_rebuilt_from_pon_called_stores(trio_calls):
    """Stores re-called with a panel (svengers >= 3.0) give the panel their calls
    without one gave (depth_gc); without depth_gc they are refused."""
    base = trio_calls["base"]
    called = {s: trio_calls["call"](s, trio_calls["pon3"], "recalled")[1] for s in ("DAD", "MUM")}
    order = ["DAD", "MUM"] * 4
    a = build_pon([trio_calls["stores"][s] for s in order], base / "a.zarr", min_samples=4)
    b = build_pon([called[s] for s in order], base / "b.zarr", min_samples=4)
    arr_a, arr_b = _arrays(a), _arrays(b)
    assert sorted(arr_a) == sorted(arr_b) and any(k.endswith("het_density_all") for k in arr_a)
    for key in arr_a:
        np.testing.assert_array_equal(arr_a[key], arr_b[key], err_msg=key)
    assert PanelOfNormals(b).meta["depth_input"] == "depth_gc"
    stripped = base / "stripped.zarr"
    shutil.copytree(called["DAD"], stripped)
    for c in EvidenceStore(stripped).contigs:
        shutil.rmtree(stripped / c / "depth_gc", ignore_errors=True)
    with pytest.raises(ValueError, match="normalised by the panel"):
        build_pon([stripped] + [trio_calls["stores"]["MUM"]] * 8, base / "c.zarr")
