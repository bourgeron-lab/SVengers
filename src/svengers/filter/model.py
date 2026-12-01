"""Tier-2 calibrated model scoring (SQ).

A trained model directory contains:
    model_del.npz / model_dup.npz         portable model arrays (filter/portable.py)
    model_del.json / model_dup.json       their format metadata
    model_del.joblib / model_dup.joblib   the same models as scikit-learn pickles
                                          (deprecated: read only when the portable
                                          files are absent)
    manifest.json                         {model_version, schema_hash, features,
                                           calibration, training_data, thresholds,
                                           neutral_features, files (sha256),
                                           libraries}

Loading checks every model file it reads against the sha256 recorded in the
manifest. The portable files are read with numpy alone: scoring imports
neither scikit-learn nor joblib, and never unpickles. `export_model`
(`svengers model export`) converts a pickled model directory and checks that
the portable evaluator gives the pickle's probabilities bit for bit.

`neutral_features` ({name: value}) pins features to a constant at training
and scoring alike. `wave_score` is pinned in v5n/v8: v5 learned a step on
it between 0.10 and 0.13 — the same calls of a PMS genome went from 4,794
to 29,444 at SQ >= 5 with wave 0.10 vs 0.13 — so every genome past the step
was flooded with PASS calls (a third of PMS). dataset_paper escaped only
because its stores predate the feature (-1).

Scoring refuses to run on a feature-schema mismatch. Until a trained model
ships, `svengers filter` runs Tier-1 only and leaves SQ absent.
"""

from __future__ import annotations

import hashlib
import json
import logging
import math
import platform
import shutil
import warnings
from importlib import metadata
from pathlib import Path

import numpy as np

from ..legacy import caller_version, legacy_modules
from . import portable
from .schema import FEATURES, schema_hash

logger = logging.getLogger(__name__)

MAX_SQ = 99.0

# (svtype, file stem) of the two models of a model directory
MODEL_STEMS = (("DEL", "model_del"), ("DUP", "model_dup"))
PORTABLE_SUFFIXES = (".npz", ".json")
PICKLE_SUFFIX = ".joblib"
# probe rows on which an export is checked against the pickle
EXPORT_CHECK_ROWS = 20000


class CalibratedModel:
    """A fitted classifier + isotonic calibrator, exposing predict_proba.

    Defined here (not in train/) so joblib artifacts stay loadable in
    runtime-only installs.
    """

    def __init__(self, base, calibrator):
        self.base = base
        self.calibrator = calibrator

    def predict_proba(self, X) -> np.ndarray:
        raw = self.base.predict_proba(X)[:, 1]
        cal = np.clip(self.calibrator.predict(raw), 0.0, 1.0)
        return np.stack([1.0 - cal, cal], axis=1)


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check_files(model_dir: str | Path, manifest: dict, names: list[str]) -> None:
    """Raise unless each file has the sha256 the manifest records for it.

    A manifest without ``files`` (models written before 3.0) cannot be
    checked: a warning says so."""
    model_dir = Path(model_dir)
    recorded = manifest.get("files")
    if recorded is None:
        logger.warning("%s: the manifest records no file hashes, model files unchecked",
                       model_dir)
        return
    for name in names:
        if name not in recorded:
            raise ValueError(f"{model_dir}: {name} has no sha256 in manifest.json")
        actual = sha256_file(model_dir / name)
        if actual != recorded[name]:
            raise ValueError(
                f"{model_dir}: sha256 mismatch for {name} (manifest {recorded[name]}, "
                f"file {actual}): the model file was modified or corrupted"
            )


def _portable_names() -> list[str]:
    return [stem + suffix for _, stem in MODEL_STEMS for suffix in PORTABLE_SUFFIXES]


def _pickle_names() -> list[str]:
    return [stem + PICKLE_SUFFIX for _, stem in MODEL_STEMS]


def library_versions(*names: str) -> dict[str, str]:
    """Installed versions (without importing the packages) + Python's."""
    out = {"python": platform.python_version()}
    for name in names:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pass
    return out


MODEL_LIBRARIES = ("svengers", "numpy", "scipy", "scikit-learn", "joblib")


class FilterModel:
    def __init__(self, model_del, model_dup, manifest: dict, model_format: str = "portable"):
        self.model_del = model_del
        self.model_dup = model_dup
        self.manifest = manifest
        self.format = model_format  # "portable" or "pickle"
        self.version = manifest.get("model_version", "unknown")
        # caller version that trained it (vedette_version in pre-2.0 manifests)
        self.caller_version = caller_version(manifest)
        self.features = manifest.get("features") or list(FEATURES)
        self.neutral = {
            self.features.index(name): float(value)
            for name, value in (manifest.get("neutral_features") or {}).items()
            if name in self.features
        }

    def _neutralize(self, x: np.ndarray) -> np.ndarray:
        for i, value in self.neutral.items():
            x[:, i] = value
        return x

    @classmethod
    def load(cls, model_dir: str | Path, *, use_pickle: bool = False) -> "FilterModel":
        """The portable files when present (checked against the manifest's
        sha256), else the deprecated pickles. ``use_pickle`` forces the
        pickles (verification against the portable files)."""
        model_dir = Path(model_dir)
        manifest = read_manifest(model_dir)
        has_portable = all((model_dir / name).exists() for name in _portable_names())
        if has_portable and not use_pickle:
            if "files" not in manifest:
                raise ValueError(
                    f"{model_dir}: portable model files without sha256 in manifest.json "
                    "(write them with `svengers model export`)"
                )
            check_files(model_dir, manifest, _portable_names())
            models = [portable.PortableModel.load(model_dir, stem) for _, stem in MODEL_STEMS]
            n_features = len(manifest.get("features") or FEATURES)
            for (_, stem), m in zip(MODEL_STEMS, models, strict=True):
                if m.n_features != n_features:
                    raise ValueError(
                        f"{model_dir}: {stem} takes {m.n_features} features, "
                        f"the manifest lists {n_features}"
                    )
            return cls(*models, manifest, "portable")
        if not use_pickle:
            msg = (
                f"{model_dir}: loading pickled filter models (joblib), deprecated and "
                "removed in a later release; convert them with "
                f"`svengers model export {model_dir} <out_dir>`"
            )
            warnings.warn(msg, DeprecationWarning, stacklevel=2)
            logger.warning(msg)
        check_files(model_dir, manifest, _pickle_names())
        return cls(*load_pickles(model_dir), manifest, "pickle")

    def model_for(self, svtype: str):
        return self.model_dup if svtype == "DUP" else self.model_del

    def score(self, features: dict[str, float], svtype: str) -> float:
        """Phred-scaled calibrated P(true call)."""
        x = self._neutralize(np.array(
            [[features[name] for name in self.features]], dtype=np.float64
        ))
        p_true = float(self.model_for(svtype).predict_proba(x)[0, 1])
        p_true = min(max(p_true, 1e-10), 1 - 10 ** (-MAX_SQ / 10))
        return -10.0 * math.log10(1.0 - p_true)

    def score_batch(
        self, feature_rows: list[dict[str, float]], svtypes: list[str]
    ) -> np.ndarray:
        """Vectorized `score` over many calls (one predict_proba per SV type).

        Per-call predict_proba dominates the filter runtime with deep forests
        (~5 h/genome with v5); one batched pass is ~100x faster and returns
        bit-identical SQ values.
        """
        x = self._neutralize(np.array(
            [[row[name] for name in self.features] for row in feature_rows],
            dtype=np.float64,
        ).reshape(len(feature_rows), len(self.features)))
        return self.score_matrix(x, svtypes)

    def score_matrix(self, x: np.ndarray, svtypes) -> np.ndarray:
        """SQ of feature rows already in model order (and neutralized)."""
        types = np.asarray(svtypes)
        sq = np.zeros(len(x), dtype=np.float64)
        cap = 1 - 10 ** (-MAX_SQ / 10)
        for svtype, model in (("DUP", self.model_dup), ("DEL", self.model_del)):
            mask = (types == "DUP") if svtype == "DUP" else (types != "DUP")
            if mask.any():
                p = model.predict_proba(x[mask])[:, 1]
                p = np.clip(p, 1e-10, cap)
                sq[mask] = -10.0 * np.log10(1.0 - p)
        return sq


def read_manifest(model_dir: str | Path) -> dict:
    """manifest.json of a model directory, refused on a feature-schema mismatch."""
    model_dir = Path(model_dir)
    manifest = json.loads((model_dir / "manifest.json").read_text())
    _check_schema(model_dir, manifest)
    return manifest


def load_pickles(model_dir: str | Path) -> list:
    """The two joblib pickles of a model directory (needs scikit-learn).

    Unpickling runs code named by the file: only for trusted, hash-checked
    files."""
    import joblib

    model_dir = Path(model_dir)
    with legacy_modules():  # models pickled before 2.0 name vedette.filter.model
        return [joblib.load(model_dir / (stem + PICKLE_SUFFIX)) for _, stem in MODEL_STEMS]


def max_abs_diff(port, fitted, X: np.ndarray) -> float:
    """Max |portable - scikit-learn| over the classifier's probability and the
    calibrated one, for one model (`CalibratedModel`): 0.0 when bit-identical
    (NaN equals NaN), inf when NaN on one side only."""
    worst = 0.0
    for a, b in ((port.base_proba(X), fitted.base.predict_proba(X)[:, 1]),
                 (port.predict_proba(X), fitted.predict_proba(X))):
        if np.array_equal(a, b, equal_nan=True):
            continue
        if not np.array_equal(np.isnan(a), np.isnan(b)):
            return np.inf
        worst = max(worst, float(np.nanmax(np.abs(a - b))))
    return worst


def compare_with_pickles(ports, pickles, X: np.ndarray) -> dict[str, float]:
    """`max_abs_diff` of the DEL and DUP models."""
    return {svtype: max_abs_diff(port, pick, X) for (svtype, _), port, pick in zip(
        MODEL_STEMS, ports, pickles, strict=True)}


def export_model(
    model_dir: str | Path, out_dir: str | Path, *, keep_pickles: bool = True,
    check_rows: int = EXPORT_CHECK_ROWS,
) -> dict:
    """Convert a pickled model directory to the portable format.

    Writes ``model_{del,dup}.{npz,json}`` and the manifest (sha256 of every
    model file, library versions) to ``out_dir`` (may be ``model_dir``),
    copying the pickles unless ``keep_pickles`` is False. Refuses to write
    anything unless the portable models reproduce the pickles bit for bit on
    ``check_rows`` probe rows (`portable.probe_rows`: NaN, split thresholds and
    their next float, values within and beyond the thresholds' range)."""
    model_dir, out_dir = Path(model_dir), Path(out_dir)
    manifest = read_manifest(model_dir)
    if "files" in manifest:
        check_files(model_dir, manifest, _pickle_names())
    pickles = load_pickles(model_dir)
    ports = [portable.from_sklearn(m, svtype) for (svtype, _), m in zip(
        MODEL_STEMS, pickles, strict=True)]
    X = portable.probe_rows(ports, check_rows, seed=0)
    diff = compare_with_pickles(ports, pickles, X)
    if any(d != 0.0 for d in diff.values()):
        raise ValueError(f"portable evaluation differs from the pickles: max |diff| {diff}")

    out_dir.mkdir(parents=True, exist_ok=True)
    names: list[str] = []
    for (_, stem), port in zip(MODEL_STEMS, ports, strict=True):
        port.meta["source"] = {
            "file": stem + PICKLE_SUFFIX,
            "sha256": sha256_file(model_dir / (stem + PICKLE_SUFFIX)),
            "scikit-learn": portable.pickled_sklearn_version(model_dir / (stem + PICKLE_SUFFIX)),
        }
        names += [p.name for p in port.save(out_dir, stem)]
    # what was written reads back to the same numbers
    reread = [portable.PortableModel.load(out_dir, stem) for _, stem in MODEL_STEMS]
    diff = compare_with_pickles(reread, pickles, X)
    if any(d != 0.0 for d in diff.values()):
        raise ValueError(f"portable files read back differ from the pickles: {diff}")
    if keep_pickles:
        for name in _pickle_names():
            if out_dir.resolve() != model_dir.resolve():
                shutil.copy2(model_dir / name, out_dir / name)
            names.append(name)

    libraries = dict(manifest.get("libraries") or {})
    if "training" not in libraries:
        trained = {portable.pickled_sklearn_version(model_dir / n) for n in _pickle_names()}
        libraries["training"] = {"scikit-learn": trained.pop() if len(trained) == 1 else None}
    libraries["export"] = library_versions(*MODEL_LIBRARIES)
    manifest["model_format"] = {"name": portable.FORMAT, "version": portable.FORMAT_VERSION}
    manifest["libraries"] = libraries
    manifest["export_check"] = {"probe_rows": check_rows, "seed": 0, "max_abs_diff": 0.0}
    manifest["files"] = {name: sha256_file(out_dir / name) for name in sorted(names)}
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    logger.info("portable model -> %s (bit-identical to the pickles on %d probe rows)",
                out_dir, check_rows)
    return manifest


def verify_model(model_dir: str | Path, check_rows: int = EXPORT_CHECK_ROWS) -> dict:
    """Check a model directory: sha256 of every file the manifest lists, and,
    when the pickles are there and scikit-learn is installed, the portable
    models against them on probe rows. Raises on any mismatch."""
    model_dir = Path(model_dir)
    manifest = read_manifest(model_dir)
    if "files" not in manifest:
        raise ValueError(f"{model_dir}: manifest.json records no sha256")
    listed = [n for n in manifest["files"] if (model_dir / n).exists()]
    check_files(model_dir, manifest, listed)
    report: dict = {"files": listed}
    model = FilterModel.load(model_dir)
    report["format"] = model.format
    if model.format == "portable" and all((model_dir / n).exists() for n in _pickle_names()):
        try:
            import sklearn  # noqa: F401
        except ImportError:
            report["pickle_check"] = "skipped (scikit-learn not installed)"
            return report
        pickles = load_pickles(model_dir)
        ports = [model.model_del, model.model_dup]
        diff = compare_with_pickles(ports, pickles, portable.probe_rows(ports, check_rows))
        if any(d != 0.0 for d in diff.values()):
            raise ValueError(f"{model_dir}: portable models differ from the pickles: {diff}")
        report["pickle_check"] = {"probe_rows": check_rows, "max_abs_diff": diff}
    return report


def _check_schema(model_dir: Path, manifest: dict) -> None:
    if manifest["schema_hash"] != schema_hash():
        # append-only contract: a model trained on a PREFIX of the current
        # schema still scores (with its own feature list); anything else
        # is a real mismatch
        trained = manifest.get("features")
        if not trained or trained != FEATURES[: len(trained)]:
            raise ValueError(
                f"Model {model_dir} was trained on feature schema "
                f"{manifest['schema_hash']}, this build has {schema_hash()}: "
                "retrain or use a matching svengers version"
            )
