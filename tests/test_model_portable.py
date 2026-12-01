"""Portable filter models (filter/portable.py) against the scikit-learn pickles.

The portable evaluator must give the pickles' probabilities bit for bit
(`np.array_equal`, never allclose) on ``tests/data/model_rows.tsv``: 400
synthetic feature rows (no sample data) drawn by `portable.probe_rows` from
the split thresholds of models/v15 and models/v12b — NaN (the missing-value
side of every split), thresholds themselves (the ``<=`` tie) and the next
float above them, values between and beyond the thresholds, +-inf. Regenerate
with ``python tests/test_model_portable.py`` (needs scikit-learn).
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from svengers.filter import portable
from svengers.filter.model import (
    MODEL_STEMS,
    FilterModel,
    export_model,
    max_abs_diff,
    sha256_file,
)

ROOT = Path(__file__).resolve().parents[1]
ROWS = Path(__file__).resolve().parent / "data" / "model_rows.tsv"
SHIPPED = ("v15", "v12b")


def read_rows(path: Path = ROWS) -> tuple[list[str], np.ndarray]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    X = np.array([[float(v) for v in line.split("\t")] for line in lines[1:]], dtype=np.float64)
    return header, X


def write_rows(path: Path, header: list[str], X: np.ndarray) -> None:
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for row in X:
            fh.write("\t".join(repr(float(v)) for v in row) + "\n")


def _rows_for(model: FilterModel) -> np.ndarray:
    header, X = read_rows()
    assert header == model.features
    return X


@pytest.mark.parametrize("version", SHIPPED)
def test_portable_scores_equal_the_pickles_bit_for_bit(version):
    pytest.importorskip("sklearn")
    model_dir = ROOT / "models" / version
    port = FilterModel.load(model_dir)
    pick = FilterModel.load(model_dir, use_pickle=True)
    assert (port.format, pick.format) == ("portable", "pickle")
    X = _rows_for(port)
    assert np.isnan(X).any() and np.isinf(X).any()
    for svtype, _ in MODEL_STEMS:
        p, s = port.model_for(svtype), pick.model_for(svtype)
        # decision function, classifier probability, calibrated probability
        assert np.array_equal(p.raw_predict(X), s.base.decision_function(X))
        assert np.array_equal(p.base_proba(X), s.base.predict_proba(X)[:, 1])
        assert np.array_equal(p.predict_proba(X), s.predict_proba(X))
        assert max_abs_diff(p, s, X) == 0.0
        # SQ as `svengers filter` computes it (neutral features pinned)
        types = [svtype] * len(X)
        assert np.array_equal(
            port.score_matrix(port._neutralize(X.copy()), types),
            pick.score_matrix(pick._neutralize(X.copy()), types),
        )
    # per-call scoring goes through the same path
    feats = dict(zip(port.features, X[5], strict=True))
    assert port.score(feats, "DEL") == pick.score(feats, "DEL")


def test_export_is_reproducible():
    """Re-exporting the committed pickles gives the committed portable files,
    byte for byte (same sha256 as the manifest)."""
    pytest.importorskip("sklearn")
    import tempfile

    model_dir = ROOT / "models" / "v15"
    with tempfile.TemporaryDirectory() as tmp:
        manifest = export_model(model_dir, tmp, keep_pickles=False, check_rows=2000)
        committed = json.loads((model_dir / "manifest.json").read_text())["files"]
        for name in ("model_del.npz", "model_del.json", "model_dup.npz", "model_dup.json"):
            assert manifest["files"][name] == committed[name] == sha256_file(model_dir / name)
        assert not (Path(tmp) / "model_del.joblib").exists()


def _copy_model(tmp_path: Path, *, pickles: bool = True, portable_files: bool = True) -> Path:
    src = ROOT / "models" / "v15"
    dst = tmp_path / "v15"
    dst.mkdir()
    shutil.copy2(src / "manifest.json", dst)
    for _, stem in MODEL_STEMS:
        suffixes = (".npz", ".json") * portable_files + (".joblib",) * pickles
        for suffix in suffixes:
            shutil.copy2(src / f"{stem}{suffix}", dst)
    return dst


def _flip_byte(path: Path, offset: int = -9) -> None:
    data = bytearray(path.read_bytes())
    data[offset] ^= 0x01
    path.write_bytes(bytes(data))


@pytest.mark.parametrize("name", ["model_del.npz", "model_dup.json"])
def test_portable_hash_mismatch_is_refused(tmp_path, name):
    model_dir = _copy_model(tmp_path, pickles=False)
    FilterModel.load(model_dir)  # intact copy loads
    _flip_byte(model_dir / name)
    with pytest.raises(ValueError, match=f"sha256 mismatch for {name}"):
        FilterModel.load(model_dir)


def test_portable_without_hashes_is_refused(tmp_path):
    model_dir = _copy_model(tmp_path, pickles=False)
    manifest = json.loads((model_dir / "manifest.json").read_text())
    del manifest["files"]
    (model_dir / "manifest.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="without sha256"):
        FilterModel.load(model_dir)


def test_pickle_hash_mismatch_is_refused_before_unpickling(tmp_path, monkeypatch):
    model_dir = _copy_model(tmp_path, portable_files=False)
    _flip_byte(model_dir / "model_dup.joblib", offset=200)
    monkeypatch.setitem(sys.modules, "joblib", None)  # unpickling would fail loudly
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        with pytest.raises(ValueError, match="sha256 mismatch for model_dup.joblib"):
            FilterModel.load(model_dir)


def test_pickle_fallback_warns_and_scores_the_same(tmp_path):
    pytest.importorskip("sklearn")
    model_dir = _copy_model(tmp_path, portable_files=False)
    with pytest.warns(DeprecationWarning, match="svengers model export"):
        legacy = FilterModel.load(model_dir)
    assert legacy.format == "pickle"
    current = FilterModel.load(ROOT / "models" / "v15")
    X = current._neutralize(_rows_for(current))
    types = np.where(np.arange(len(X)) % 2 == 0, "DEL", "DUP")
    assert np.array_equal(current.score_matrix(X, types), legacy.score_matrix(X, types))


def test_model_verify_cli(tmp_path):
    from typer.testing import CliRunner

    from svengers.cli import app

    model_dir = _copy_model(tmp_path, pickles=False)
    assert CliRunner().invoke(app, ["model", "verify", str(model_dir)]).exit_code == 0
    _flip_byte(model_dir / "model_del.npz")
    result = CliRunner().invoke(app, ["model", "verify", str(model_dir)])
    assert result.exit_code == 1 and "sha256 mismatch" in result.output


def test_filter_scoring_never_imports_sklearn(tmp_path):
    """`svengers filter` with a portable model: no scikit-learn, no joblib."""
    code = f"""
import sys
sys.modules["sklearn"] = None
sys.modules["joblib"] = None
sys.path.insert(0, {str(Path(__file__).resolve().parent)!r})
from pathlib import Path
from svengers.config import Config
from svengers.filter.pipeline import run_filter
from test_nonref_gt import _raw_calls, _store
tmp = Path({str(tmp_path)!r})
_store(tmp / "S1.evidence.zarr")
_raw_calls(tmp / "S1.svengers.vcf.gz", [(500_100, 500_300, (0, 0), 3), (900_100, 900_400, (0, 1), 8)])
counts = run_filter(tmp / "S1.svengers.vcf.gz", tmp / "S1.evidence.zarr", tmp / "out.vcf.gz",
                    Config(), model_dir={str(ROOT / "models" / "v15")!r})
assert counts["total"] == 2, counts
import pysam
sq = [r.samples[0]["SQ"] for r in pysam.VariantFile(str(tmp / "out.vcf.gz"))]
assert all(v is not None for v in sq), sq
print("ok", sq)
"""
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-3000:]
    assert result.stdout.startswith("ok")


def test_from_sklearn_refuses_what_the_format_cannot_hold():
    sklearn = pytest.importorskip("sklearn")
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.isotonic import IsotonicRegression

    from svengers.filter.model import CalibratedModel

    assert sklearn.__version__.startswith("1.7")
    rng = np.random.default_rng(0)
    X = rng.random((300, 3))
    X[:, 0] = rng.integers(0, 4, 300)
    y = (X[:, 1] > 0.5).astype(int)
    iso = IsotonicRegression(out_of_bounds="clip").fit(rng.random(50), rng.random(50))
    cat = HistGradientBoostingClassifier(max_iter=3, categorical_features=[0]).fit(X, y)
    with pytest.raises(ValueError, match="categorical"):
        portable.from_sklearn(CalibratedModel(cat, iso))
    multi = HistGradientBoostingClassifier(max_iter=3).fit(X, rng.integers(0, 3, 300))
    with pytest.raises(ValueError, match="multiclass"):
        portable.from_sklearn(CalibratedModel(multi, iso))
    # a plain binary model with NaN in training goes through, exactly
    X[rng.random(300) < 0.2, 2] = np.nan
    ok = CalibratedModel(HistGradientBoostingClassifier(max_iter=20).fit(X, y), iso)
    port = portable.from_sklearn(ok)
    probe = portable.probe_rows([port], 2000, seed=3)
    assert max_abs_diff(port, ok, probe) == 0.0


if __name__ == "__main__":  # regenerate tests/data/model_rows.tsv
    models = []
    for version in SHIPPED:
        loaded = FilterModel.load(ROOT / "models" / version)
        models += [loaded.model_del, loaded.model_dup]
    ROWS.parent.mkdir(exist_ok=True)
    write_rows(ROWS, loaded.features, portable.probe_rows(models, 400, seed=2026))
    print(f"{ROWS}: 400 rows")
