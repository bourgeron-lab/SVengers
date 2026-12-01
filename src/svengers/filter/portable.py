"""Portable filter models: numpy arrays + JSON, no pickle, no scikit-learn.

A filter model is a scikit-learn ``HistGradientBoostingClassifier`` (binary,
logit link) followed by an ``IsotonicRegression`` calibrator
(`model.CalibratedModel`). Until 3.0 both were shipped as joblib pickles: they
pinned scikit-learn to the version that wrote them, and loading a
``--model-dir`` could run arbitrary code. This module stores the same model as
plain arrays and evaluates it with numpy, reproducing scikit-learn 1.7
**bit for bit** on float64 features:

- trees (``predict`` on raw features, ``_predictor.pyx``): at a split node a
  NaN goes to the node's ``missing_go_to_left`` side, any other value goes
  left when ``value <= num_threshold``; the bin thresholds are only used on
  binned training data and are not needed;
- raw score: ``0 + baseline``, then each tree's leaf value added in tree
  order, in float64 (``_raw_predict``);
- probability: ``1 / (1 + exp(-raw))`` (``scipy.special.expit``, which calls
  the C library's ``exp``; evaluated here with ``math.exp``, the same libm
  function, rather than ``np.exp``, whose SIMD code paths may round
  differently on some CPUs);
- calibration: clip to ``[X_min_, X_max_]`` (``out_of_bounds="clip"``), then
  ``np.interp`` on ``X_thresholds_`` / ``y_thresholds_`` (what scipy's
  ``interp1d(kind="linear")`` delegates to for float64 1-D data), then
  ``CalibratedModel``'s final clip to [0, 1].

Files of one model (``<stem>`` = ``model_del`` or ``model_dup``):

- ``<stem>.npz``: uncompressed numpy arrays, written with fixed zip
  timestamps so the same model always gives the same bytes (and sha256); read
  with ``allow_pickle=False``;
- ``<stem>.json``: format name and version, sizes, link and calibration
  settings, and where the arrays came from.

Categorical splits and multiclass models are not part of the format (the
training recipe uses neither); `from_sklearn` refuses them.
"""

from __future__ import annotations

import json
import math
import re
import zipfile
from pathlib import Path

import numpy as np

FORMAT = "svengers-hgb-isotonic"
FORMAT_VERSION = 1

# node arrays: name in the .npz -> (field of sklearn's node record, stored dtype)
_NODE_FIELDS = {
    "node_feature": ("feature_idx", np.int32),
    "node_threshold": ("num_threshold", np.float64),
    "node_left": ("left", np.uint32),
    "node_right": ("right", np.uint32),
    "node_is_leaf": ("is_leaf", np.uint8),
    "node_value": ("value", np.float64),
    "node_missing_go_to_left": ("missing_go_to_left", np.uint8),
}
_ARRAYS = (*_NODE_FIELDS, "tree_offset", "baseline", "iso_x", "iso_y", "iso_bounds")
_OUT_OF_BOUNDS = ("clip", "nan", "raise")
_CHUNK = 4096  # rows evaluated at once (memory: rows x trees node indices)


def _exp(v: float) -> float:
    try:
        return math.exp(v)
    except OverflowError:  # C exp() returns +inf there
        return math.inf


def expit(raw: np.ndarray) -> np.ndarray:
    """``scipy.special.expit`` bit for bit: 1 / (1 + exp(-x)) with libm exp."""
    e = np.fromiter((_exp(-v) for v in raw.tolist()), dtype=np.float64, count=len(raw))
    return 1.0 / (1.0 + e)


class PortableModel:
    """A binary HGB classifier + isotonic calibrator, evaluated with numpy.

    ``predict_proba`` returns what `model.CalibratedModel.predict_proba`
    returns; ``base_proba`` what the classifier's ``predict_proba(X)[:, 1]``
    returns."""

    def __init__(self, arrays: dict[str, np.ndarray], meta: dict):
        missing = set(_ARRAYS) - set(arrays)
        if missing:
            raise ValueError(f"portable model: missing arrays {sorted(missing)}")
        if meta.get("format") != FORMAT or meta.get("format_version") != FORMAT_VERSION:
            raise ValueError(
                f"portable model: format {meta.get('format')}/{meta.get('format_version')}, "
                f"this build reads {FORMAT}/{FORMAT_VERSION}"
            )
        if meta.get("link") != "logit":
            raise ValueError(f"portable model: unsupported link {meta.get('link')!r}")
        cal = meta["calibration"]
        if cal.get("method") != "isotonic" or cal.get("out_of_bounds") not in _OUT_OF_BOUNDS:
            raise ValueError(f"portable model: unsupported calibration {cal}")
        self.arrays = {k: np.asarray(arrays[k]) for k in _ARRAYS}
        self.meta = meta
        self.n_features = int(meta["n_features"])
        a = self.arrays
        offset = a["tree_offset"].astype(np.int64)
        if offset[0] != 0 or offset[-1] != len(a["node_value"]) or np.any(np.diff(offset) < 1):
            raise ValueError("portable model: inconsistent tree offsets")
        n_trees = len(offset) - 1
        if n_trees != int(meta["n_trees"]):
            raise ValueError("portable model: tree count differs from its metadata")
        # global node indices for the vectorized walk
        tree_of_node = np.repeat(np.arange(n_trees), np.diff(offset))
        self._roots = offset[:-1]
        self._is_leaf = a["node_is_leaf"].astype(bool)
        self._feature = a["node_feature"].astype(np.intp)
        self._threshold = a["node_threshold"]
        self._left = a["node_left"].astype(np.int64) + offset[tree_of_node]
        self._right = a["node_right"].astype(np.int64) + offset[tree_of_node]
        self._missing_left = a["node_missing_go_to_left"].astype(bool)
        self._value = a["node_value"]
        split = ~self._is_leaf
        if split.any() and (
            self._feature[split].min() < 0 or self._feature[split].max() >= self.n_features
            or self._left[split].max() >= len(self._value)
            or self._right[split].max() >= len(self._value)
        ):
            raise ValueError("portable model: node arrays out of range")
        self._baseline = float(a["baseline"].reshape(-1)[0])
        self._iso_x = a["iso_x"]
        self._iso_y = a["iso_y"]
        self._x_min, self._x_max = (float(v) for v in a["iso_bounds"])
        self._out_of_bounds = cal["out_of_bounds"]
        self._final_clip = tuple(float(v) for v in cal.get("final_clip", (0.0, 1.0)))

    @property
    def n_trees(self) -> int:
        return len(self._roots)

    def thresholds(self) -> dict[int, np.ndarray]:
        """Split thresholds used on each feature index (for probe rows)."""
        split = ~self._is_leaf
        out = {}
        for f in np.unique(self._feature[split]):
            out[int(f)] = np.unique(self._threshold[split & (self._feature == f)])
        return out

    # -- evaluation ---------------------------------------------------------
    def _check(self, X) -> np.ndarray:
        X = np.asarray(X, dtype=np.float64)
        if X.ndim != 2 or X.shape[1] != self.n_features:
            raise ValueError(
                f"expected a (n, {self.n_features}) feature matrix, got shape {X.shape}"
            )
        return X

    def _raw_chunk(self, X: np.ndarray) -> np.ndarray:
        n = len(X)
        node = np.broadcast_to(self._roots, (n, self.n_trees)).copy()
        rows = np.arange(n)[:, None]
        while True:
            active = ~self._is_leaf[node]
            if not active.any():
                break
            idx = node[active]
            value = X[np.broadcast_to(rows, node.shape)[active], self._feature[idx]]
            go_left = np.where(
                np.isnan(value), self._missing_left[idx], value <= self._threshold[idx]
            )
            node[active] = np.where(go_left, self._left[idx], self._right[idx])
        leaf_values = self._value[node]
        # sklearn: zeros, += baseline, then += each tree's output in order
        raw = np.zeros(n, dtype=np.float64)
        raw += self._baseline
        for t in range(self.n_trees):
            raw += leaf_values[:, t]
        return raw

    def raw_predict(self, X) -> np.ndarray:
        """Decision function (sum of leaf values + baseline, logit space)."""
        X = self._check(X)
        if len(X) == 0:
            return np.zeros(0, dtype=np.float64)
        return np.concatenate([
            self._raw_chunk(X[i:i + _CHUNK]) for i in range(0, len(X), _CHUNK)
        ])

    def base_proba(self, X) -> np.ndarray:
        """Uncalibrated P(true): the classifier's ``predict_proba(X)[:, 1]``."""
        return expit(self.raw_predict(X))

    def calibrate(self, p: np.ndarray) -> np.ndarray:
        """``IsotonicRegression.predict`` then ``CalibratedModel``'s clip."""
        p = np.asarray(p, dtype=np.float64).reshape(-1)
        x = self._iso_x
        if self._out_of_bounds == "clip":
            p = np.clip(p, self._x_min, self._x_max)
        elif self._out_of_bounds == "raise" and (np.any(p < x[0]) or np.any(p > x[-1])):
            raise ValueError("calibration input out of the isotonic fit's range")
        if len(self._iso_y) == 1:
            cal = self._iso_y.repeat(p.shape)
        else:
            cal = np.interp(p, x, self._iso_y)
            if self._out_of_bounds == "nan":
                cal[(p < x[0]) | (p > x[-1])] = np.nan
        return np.clip(cal, *self._final_clip)

    def predict_proba(self, X) -> np.ndarray:
        cal = self.calibrate(self.base_proba(X))
        return np.stack([1.0 - cal, cal], axis=1)

    # -- files --------------------------------------------------------------
    def save(self, directory: str | Path, stem: str) -> list[Path]:
        """Write ``<stem>.npz`` and ``<stem>.json``; returns their paths."""
        directory = Path(directory)
        npz = directory / f"{stem}.npz"
        write_npz(npz, self.arrays)
        meta = dict(self.meta, arrays=npz.name)
        js = directory / f"{stem}.json"
        js.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
        return [npz, js]

    @classmethod
    def load(cls, directory: str | Path, stem: str) -> "PortableModel":
        directory = Path(directory)
        meta = json.loads((directory / f"{stem}.json").read_text())
        with np.load(directory / f"{stem}.npz", allow_pickle=False) as z:
            arrays = {k: z[k] for k in z.files}
        return cls(arrays, meta)


def write_npz(path: str | Path, arrays: dict[str, np.ndarray]) -> None:
    """``np.savez`` (uncompressed) with fixed zip timestamps: same arrays,
    same bytes."""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_STORED) as zf:
        for name in sorted(arrays):
            info = zipfile.ZipInfo(f"{name}.npy", date_time=(1980, 1, 1, 0, 0, 0))
            info.external_attr = 0o644 << 16
            with zf.open(info, "w", force_zip64=True) as fh:
                np.lib.format.write_array(fh, np.ascontiguousarray(arrays[name]),
                                          allow_pickle=False)


def from_sklearn(calibrated, svtype: str = "") -> PortableModel:
    """Arrays of a fitted `model.CalibratedModel` (HGB + isotonic).

    Reads scikit-learn's fitted attributes (``_predictors``,
    ``_baseline_prediction``, ``X_thresholds_``...) without importing it."""
    base, iso = calibrated.base, calibrated.calibrator
    name = type(base).__name__
    if name != "HistGradientBoostingClassifier":
        raise ValueError(f"cannot export a {name}: HistGradientBoostingClassifier only")
    if getattr(base, "n_trees_per_iteration_", 1) != 1 or len(base.classes_) != 2:
        raise ValueError("cannot export a multiclass model: binary classifiers only")
    if getattr(base, "is_categorical_", None) is not None:
        raise ValueError("cannot export a model with categorical features")
    link = type(base._loss.link).__name__
    if link != "LogitLink":
        raise ValueError(f"cannot export a model with a {link}: logit link only")
    if type(iso).__name__ != "IsotonicRegression":
        raise ValueError(f"cannot export a {type(iso).__name__} calibrator")
    if iso.out_of_bounds not in _OUT_OF_BOUNDS:
        raise ValueError(f"unsupported isotonic out_of_bounds={iso.out_of_bounds!r}")

    trees = []
    for iteration in base._predictors:
        (predictor,) = iteration
        if predictor.nodes["is_categorical"].any():
            raise ValueError("cannot export a model with categorical splits")
        trees.append(predictor.nodes)
    nodes = np.concatenate(trees)
    arrays = {key: nodes[field].astype(dtype) for key, (field, dtype) in _NODE_FIELDS.items()}
    for key, (field, _) in _NODE_FIELDS.items():  # the narrowing must be lossless
        if not np.array_equal(arrays[key], nodes[field]):
            raise ValueError(f"node field {field} does not fit {arrays[key].dtype}")
    arrays["tree_offset"] = np.concatenate([[0], np.cumsum([len(t) for t in trees])]).astype(
        np.int64)
    arrays["baseline"] = np.asarray(base._baseline_prediction, dtype=np.float64).reshape(-1)
    if iso.X_thresholds_.dtype != np.float64 or iso.y_thresholds_.dtype != np.float64:
        raise ValueError("isotonic thresholds must be float64")
    arrays["iso_x"] = np.asarray(iso.X_thresholds_)
    arrays["iso_y"] = np.asarray(iso.y_thresholds_)
    arrays["iso_bounds"] = np.asarray([iso.X_min_, iso.X_max_], dtype=np.float64)
    meta = {
        "format": FORMAT,
        "format_version": FORMAT_VERSION,
        "svtype": svtype,
        "n_features": int(base.n_features_in_),
        "n_trees": len(trees),
        "n_nodes": len(nodes),
        "link": "logit",
        "missing_values": "NaN goes to the node's missing_go_to_left side",
        "split_rule": "left if value <= threshold",
        "calibration": {
            "method": "isotonic",
            "out_of_bounds": iso.out_of_bounds,
            "y_min": iso.y_min,
            "y_max": iso.y_max,
            "increasing": bool(iso.increasing_),
            "final_clip": [0.0, 1.0],
        },
        "reproduces": "sklearn HistGradientBoostingClassifier.predict_proba + "
                      "IsotonicRegression.predict (scikit-learn 1.7)",
    }
    return PortableModel(arrays, meta)


def probe_rows(models: list[PortableModel], n_rows: int, seed: int = 0) -> np.ndarray:
    """Synthetic feature rows spanning the models' split thresholds.

    Each value is, at random: missing (NaN), exactly a split threshold (the
    ``<=`` tie), the next float above one, a value between the smallest and
    largest thresholds of the feature, or beyond them (including +-inf)."""
    n_features = models[0].n_features
    thresholds: dict[int, list[np.ndarray]] = {}
    for m in models:
        for f, t in m.thresholds().items():
            thresholds.setdefault(f, []).append(t)
    rng = np.random.default_rng(seed)
    X = np.empty((n_rows, n_features), dtype=np.float64)
    for f in range(n_features):
        t = np.unique(np.concatenate(thresholds[f])) if f in thresholds else np.array([0.0])
        finite = t[np.isfinite(t)] if np.isfinite(t).any() else np.array([0.0])
        lo, hi = float(finite[0]), float(finite[-1])
        span = max(hi - lo, 1.0)
        kind = rng.choice(6, size=n_rows, p=[0.04, 0.28, 0.15, 0.43, 0.08, 0.02])
        pick = t[rng.integers(len(t), size=n_rows)]
        col = rng.uniform(lo, hi, size=n_rows)
        col = np.where(kind == 1, pick, col)
        col = np.where(kind == 2, np.nextafter(pick, np.inf), col)
        col = np.where(kind == 4, np.where(rng.random(n_rows) < 0.5, lo, hi)
                       + rng.normal(0, span, n_rows), col)
        col = np.where(kind == 5, np.where(rng.random(n_rows) < 0.5, -np.inf, np.inf), col)
        col = np.where(kind == 0, np.nan, col)
        X[:, f] = col
    X[0] = np.nan  # every split takes its missing-value side
    return X


_SKLEARN_VERSION = re.compile(rb"_sklearn_version\x94?\x8c.([0-9][0-9A-Za-z.+]*)")


def pickled_sklearn_version(path: str | Path) -> str | None:
    """scikit-learn version recorded in an estimator pickle (``_sklearn_version``)."""
    found = {m.group(1).decode() for m in _SKLEARN_VERSION.finditer(Path(path).read_bytes())}
    return found.pop() if len(found) == 1 else None
