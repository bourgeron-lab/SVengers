"""Coverage-wave basis of a panel of normals.

A wave is a megabase-scale oscillation of the depth that survives the 1 kb GC
correction (library batch effects following regional GC and replication timing).
It is a property of the genome as a whole: a few coefficients per genome on
patterns shared by the cohort. The basis holds those patterns at low resolution
(``res`` depth bins per wave bin, 100 kb by default):

- every panel genome is reduced to the median log2 ratio to the panel median per
  wave bin, centred on its own autosomal median (and not per bin: a genome at the
  panel's level has no wave);
- one genome-wide SVD is run on the autosomal bins. Entries where a genome
  departs from the fit by more than ``clip`` (a CNV of that genome) are replaced
  by the fit, and bins where ``flag_frac`` of the panel or more does so (a
  common CNV) are left out of the decomposition;
- the bins left out, and chrX / chrY, get their loadings by regressing their
  clipped profile on the genomes' autosomal scores: they are corrected, and
  never take part in a fit.

At call time (``WaveBasis.coefficients`` then ``factor``) the genome's
coefficients are fitted on its euploid autosomes by Huber least squares, and its
ratio is divided by the fitted wave interpolated to the depth bins.

A CNV cannot be absorbed: ten coefficients fitted over ~26,000 autosomal bins do
not follow one locus, and the bins of common CNVs are not in the fit. On 2,352
genomes outside the basis, injected deletions of 100 kb to 20 Mb come back at
ratio 0.499-0.502; the 1 kb per-contig SVD of `pon build --denoise-k` flattened
39 % of the common CNVs of 97 held-out genomes (docs/wave_basis.md).

The panel of a wave basis is not the panel of the depth profiles: it must hold
the waves to correct (wavy genomes of every library batch), and relatedness
matters little once CNV entries are clipped.
"""

from __future__ import annotations

import logging
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import zarr

from ..extract.store import EvidenceStore, _create_array
from .pon import _sex_of_store, depth_input, fit_svd_coefficients

logger = logging.getLogger(__name__)

WAVE_GROUP = "wave"
SEX_CONTIGS = {"chrX": "X", "X": "X", "chrY": "Y", "Y": "Y"}
MIN_MEDIAN = 0.25      # depth bins whose panel median is below this (x level) are not read
MIN_BIN_FRAC = 0.5     # usable depth bins needed in a wave bin
MIN_VALID_FRAC = 0.95  # panel genomes with a value needed for a wave bin to be kept


def is_autosome(contig: str) -> bool:
    return contig.removeprefix("chr").isdigit()


def wave_profile(ratio: np.ndarray, median: np.ndarray, mask: np.ndarray, res: int,
                 level: float = 1.0) -> np.ndarray:
    """Median log2(ratio / panel median) per wave bin of one contig (NaN where
    fewer than ``MIN_BIN_FRAC`` of its depth bins are usable). ``level``: the
    panel profile's copy number / 2 (0.5 on a male chrX or chrY)."""
    ratio = np.asarray(ratio, dtype=np.float64)
    ok = (np.isfinite(median) & (median >= MIN_MEDIAN * level) & ~np.asarray(mask, bool)
          & np.isfinite(ratio) & (ratio > 0))
    n = -(-len(ratio) // res)
    x = np.full(n * res, np.nan)
    x[: len(ratio)][ok] = np.log2(ratio[ok] / median[ok])
    x = x.reshape(n, res)
    count = np.isfinite(x).sum(axis=1)
    out = np.full(n, np.nan)
    good = count >= MIN_BIN_FRAC * res
    if good.any():
        out[good] = np.nanmedian(x[good], axis=1)
    return out


def _panel_median(pon_root, contig: str, sex: str | None) -> tuple[np.ndarray, float] | None:
    """(panel median, level) a genome of ``sex`` is read against on ``contig``."""
    g = pon_root[contig]
    kind = SEX_CONTIGS.get(contig)
    if kind is None:
        return (g["median_all"][:], 1.0) if "median_all" in g else None
    if sex is None or (kind == "Y" and sex != "male") or f"median_{sex}" not in g:
        return None
    return g[f"median_{sex}"][:], (0.5 if sex == "male" else 1.0)


def _store_profile(args) -> tuple[str | None, dict[str, np.ndarray]]:
    """(sex, {contig: wave profile}) of one panel genome (a worker)."""
    store_path, pon_path, contigs, res = args
    store = EvidenceStore(store_path)
    source = depth_input(store)
    pon_root = zarr.open_group(str(pon_path), mode="r")
    sex = _sex_of_store(store)
    mean_depth = float(store.meta["mean_depth"])
    ploidy = dict(store.meta.get("ploidy", {}))
    out = {}
    for contig in contigs:
        if contig not in store.root or source not in store.root[contig]:
            continue
        if is_autosome(contig) and int(ploidy.get(contig, 2)) != 2:
            continue   # a whole-chromosome aneuploidy is not a wave
        ref = _panel_median(pon_root, contig, sex)
        if ref is None:
            continue
        median, level = ref
        g = store.root[contig]
        out[contig] = wave_profile(g[source][:] / mean_depth, median, g["mask"][:], res, level)
    return sex, out


def _trimmed_lstsq(scores: np.ndarray, y: np.ndarray, clip: float, rounds: int = 3,
                   ridge: float = 0.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(loadings, outlier entries, fit) of ``y`` (genomes x bins, NaN = no value)
    on the genomes' ``scores``.

    A Huber regression per bin first (threshold ``clip``): convex, so it does not
    depend on a starting point, and the carriers of a common CNV (a third of the
    genomes at log2 -1) weigh on it no more than entries at ``clip`` would. From a
    plain least squares they set the fit; from "no wave" the bins where wavy
    genomes pass ``clip`` are never recovered. Then least squares with the entries
    further than ``clip`` from the fit replaced by it, ``rounds`` times.
    ``ridge``: penalty on the loadings (see ``decompose``)."""
    missing = ~np.isfinite(y)
    y0 = np.where(missing, 0.0, y)
    k = scores.shape[1]
    eye = ridge * np.eye(k)
    gram = scores.T @ scores + eye
    load = np.linalg.solve(gram, scores.T @ np.clip(y0, -clip, clip))
    for _ in range(5):
        r = np.abs(y0 - scores @ load)
        w = np.where(r <= clip, 1.0, clip / np.maximum(r, 1e-12)) * ~missing
        lhs = np.einsum("ib,ik,il->bkl", w, scores, scores, optimize=True) + eye
        rhs = np.einsum("ib,ik->bk", w * y0, scores, optimize=True)
        try:
            load = np.linalg.solve(lhs, rhs[..., None])[..., 0].T
        except np.linalg.LinAlgError:
            break
    fit = scores @ load
    out = missing | (np.abs(y0 - fit) > clip)
    for _ in range(rounds):
        load = np.linalg.solve(gram, scores.T @ np.where(out, fit, y0))
        fit = scores @ load
        out = missing | (np.abs(y0 - fit) > clip)
    return load, out & ~missing, fit


def _scores(gram: np.ndarray, rank: int) -> np.ndarray:
    """Left singular vectors x singular values of a matrix, from its Gram matrix."""
    w, v = np.linalg.eigh(gram)
    order = np.argsort(w)[::-1][:rank]
    return v[:, order] * np.sqrt(np.maximum(w[order], 0.0))


def decompose(x: np.ndarray, fit_bins: np.ndarray, k: int, groups: np.ndarray | None = None,
              clip: float = 0.2, flag_frac: float = 0.01, rounds: int = 2) -> dict:
    """The wave components of a (genomes, wave bins) matrix of centred profiles.

    ``fit_bins``: the bins the SVD may use (autosomal, valid); ``groups``: the
    contig of each bin (ten blocks of bins without it).

    What tells a CNV from a wave is that a wave is genome-wide: the bins of a
    contig are regressed on the genomes' scores taken from the *other* contigs,
    which cannot carry a CNV of this one. The entries further than ``clip`` from
    that fit are CNVs of single genomes, replaced by the fit; the bins where
    ``flag_frac`` of the genomes or more are (common CNVs), and their
    neighbours, are left out of the decomposition.

    Returns the ``components`` (k, bins) over ``fit_bins`` (those of the bins left
    out: their regression on the scores; zero outside ``fit_bins``), the bins of the
    final ``fit``, the genomes' ``scores`` and the share of the fitted variance each
    component ``explained``."""
    n, m = x.shape
    k = max(1, min(k, n - 1, int(fit_bins.sum()) // 10))
    rank = min(k, 10)
    if groups is None:
        groups = np.arange(m) * 10 // max(m, 1)
    y = np.where(np.isfinite(x), x, 0.0)
    z, use = y.copy(), fit_bins.copy()
    ids = np.unique(groups[fit_bins])
    for it in range(rounds):
        grams = {g: z[:, use & (groups == g)] @ z[:, use & (groups == g)].T for g in ids}
        total = sum(grams.values())
        rec = np.zeros((n, m))
        out = np.zeros((n, m), bool)
        for g in ids:
            here = fit_bins & (groups == g)
            scores = _scores(total - grams[g] if len(ids) > 1 else total, rank)
            _load, out[:, here], rec[:, here] = _trimmed_lstsq(scores, x[:, here], clip)
        flag = out.sum(axis=0) >= max(2.0, flag_frac * n)
        flag = (flag | np.r_[flag[1:], False] | np.r_[False, flag[:-1]]) & fit_bins
        use = fit_bins & ~flag
        z = np.where(out | ~np.isfinite(x), rec, y)
        logger.info("wave basis round %d: %d entries replaced, %d of %d bins left out",
                    it + 1, int(out.sum()), int(flag.sum()), int(fit_bins.sum()))
    u, sing, vt = np.linalg.svd(z[:, use], full_matrices=False)
    components = np.zeros((k, m))
    components[:, use] = vt[:k]
    scores = u[:, :k] * sing[:k]
    # loadings of bins outside the SVD (regressed on the scores) are shrunk as a
    # loading of the SVD is known to be small: variance 1 / bins for a unit
    # component, against the residual variance of an entry. The leading components
    # are untouched; one at the noise level, whose scores would otherwise turn a
    # common CNV into a loading of several units, is halved
    noise = float(np.mean((z[:, use] - scores @ vt[:k]) ** 2))
    ridge = noise * int(use.sum())
    left = fit_bins & ~use
    if left.any():   # the bins left out are corrected too
        components[:, left] = _trimmed_lstsq(scores, x[:, left], clip, ridge=ridge)[0]
    explained = sing[:k] ** 2 / max(float((sing**2).sum()), 1e-12)
    return {"components": components, "fit": use, "scores": scores, "explained": explained,
            "ridge": ridge}


def build_wave_basis(pon_path: str | Path, store_paths: list[str | Path], k: int = 20,
                     res: int = 100, clip: float = 0.2, flag_frac: float = 0.01,
                     jobs: int = 1) -> dict:
    """Add (or replace) the wave basis of the panel of normals at ``pon_path``,
    from the evidence stores of the wave panel. Returns a summary."""
    root = zarr.open_group(str(pon_path), mode="r+")
    bin_size = int(root.attrs["bin_size"])
    reference_id = root.attrs.get("reference_id", "")
    contigs = [c for c in sorted(root.group_keys())
               if c != WAVE_GROUP and (is_autosome(c) or c in SEX_CONTIGS)
               and any(f"median_{s}" in root[c] for s in ("all", "female", "male"))]
    autosomes = [c for c in contigs if is_autosome(c)]
    if not autosomes:
        raise ValueError(f"{pon_path}: no autosome in the panel")
    for p in store_paths:
        s = EvidenceStore(p)
        if s.bin_size != bin_size or s.meta.get("reference_id", "") != reference_id:
            raise ValueError(f"{p}: bin size / reference mismatch with the panel")
        depth_input(s)   # refuses a store whose depth is already divided by a panel
    if len(store_paths) < 5 * 2:
        raise ValueError(f"wave basis: {len(store_paths)} genomes, at least 10 needed")

    def n_depth_bins(c: str) -> int:
        g = root[c]
        name = next(f"median_{s}" for s in ("all", "female", "male") if f"median_{s}" in g)
        return int(g[name].shape[0])

    tasks = [(str(p), str(pon_path), contigs, res) for p in store_paths]
    if jobs > 1:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            done = list(pool.map(_store_profile, tasks, chunksize=4))
    else:
        done = [_store_profile(t) for t in tasks]
    n = len(done)
    lens = {c: -(-n_depth_bins(c) // res) for c in contigs}
    off = np.r_[0, np.cumsum([lens[c] for c in contigs])]
    span = {c: slice(int(off[i]), int(off[i + 1])) for i, c in enumerate(contigs)}
    x = np.full((n, int(off[-1])), np.nan)
    for i, (_sex, prof) in enumerate(done):
        for c, v in prof.items():
            x[i, span[c]] = v
    auto = np.zeros(x.shape[1], bool)
    for c in autosomes:
        auto[span[c]] = True
    # every genome centred on its autosomes: the wave is what departs from its own level
    x -= np.nanmedian(x[:, auto], axis=1)[:, None]

    present = np.isfinite(x)
    eligible = np.ones(x.shape, bool)   # genomes expected to have a value there
    for c in contigs:
        if c in SEX_CONTIGS:
            rows = np.array([sex == "male" if SEX_CONTIGS[c] == "Y" else sex is not None
                             for sex, _ in done])
            eligible[:, span[c]] = rows[:, None]
    n_eligible = eligible.sum(axis=0)
    valid = (n_eligible >= 10) & (present.sum(axis=0) >= MIN_VALID_FRAC * np.maximum(n_eligible, 1))
    # not centred per bin: the profiles are log-ratios to the panel median, so a
    # genome at the panel's own level has coefficients 0 and is left as it is
    xc = x

    group = np.zeros(x.shape[1], int)
    for i, c in enumerate(contigs):
        group[span[c]] = i
    dec = decompose(xc[:, valid], auto[valid], k, group[valid], clip, flag_frac)
    k = dec["components"].shape[0]
    idx = np.flatnonzero(valid)
    components = np.zeros((k, x.shape[1]))
    components[:, idx] = dec["components"]
    fit = np.zeros(x.shape[1], bool)
    fit[idx[dec["fit"]]] = True
    # loadings of the bins outside the fit: common-CNV bins and sex chromosomes
    rest = valid & ~fit
    for c in contigs:
        cols = np.flatnonzero(rest[span[c]]) + span[c].start
        if not len(cols):
            continue
        rows = np.flatnonzero(eligible[:, cols[0]])
        load, _out, _fit = _trimmed_lstsq(dec["scores"][rows], xc[np.ix_(rows, cols)], clip,
                                          ridge=dec["ridge"])
        components[:, cols] = load

    if WAVE_GROUP in root:
        del root[WAVE_GROUP]
    wg = root.create_group(WAVE_GROUP)
    for c in contigs:
        g = wg.create_group(c)
        _create_array(g, "components", components[:, span[c]].astype(np.float32), 1 << 16)
        _create_array(g, "valid", valid[span[c]], 1 << 16)
        _create_array(g, "fit", fit[span[c]], 1 << 16)
    summary = {
        "k": int(k), "res": int(res), "n_samples": n, "clip": clip, "flag_frac": flag_frac,
        "n_bins_valid": int(valid.sum()), "n_bins_fit": int(fit.sum()),
        "n_bins_left_out": int((auto & valid & ~fit).sum()),
        "explained": [round(float(v), 5) for v in dec["explained"]],
    }
    wg.attrs.update(summary, samples=[Path(str(p)).name.split(".")[0] for p in store_paths])
    logger.info("wave basis: %d genomes, %d components at %d kb, %d bins fitted (%d left out), "
                "explained %s", n, k, res * bin_size // 1000, summary["n_bins_fit"],
                summary["n_bins_left_out"], np.round(np.cumsum(dec["explained"]), 3))
    return summary


def fit_coefficients(y: np.ndarray, a: np.ndarray, robust: bool = True,
                     tukey_c: float = 4.685, max_iter: int = 30) -> np.ndarray:
    """Coefficients of the profile ``y`` (bins) on the components ``a`` (bins, k):
    Huber least squares, then Tukey's biweight from there. The biweight gives no
    weight at all to the bins far from the fit, so a genome's large CNVs (tens of
    megabases, several percent of its bins) do not pull its coefficients."""
    coeffs = fit_svd_coefficients(y, np.ones(len(y), bool), a.T, robust=robust)
    if not robust:
        return coeffs
    a = a.astype(np.float64)
    for _ in range(max_iter):
        r = y - a @ coeffs
        scale = 1.4826 * float(np.median(np.abs(r - np.median(r))))
        if scale <= 0:
            break
        u = r / (tukey_c * scale)
        sw = np.where(np.abs(u) < 1.0, 1.0 - u**2, 0.0)   # sqrt of the biweight
        if (sw > 0).sum() < 10 * a.shape[1]:
            break
        new = np.linalg.lstsq(a * sw[:, None], y * sw, rcond=None)[0]
        done = np.allclose(new, coeffs, rtol=0, atol=1e-6)
        coeffs = new
        if done:
            break
    return coeffs


class WaveBasis:
    """The wave basis of a panel of normals, read at call time."""

    def __init__(self, pon_root):
        self.root = pon_root
        g = pon_root[WAVE_GROUP]
        self.meta = dict(g.attrs)
        self.res = int(self.meta["res"])
        self.k = int(self.meta["k"])
        self._contigs = {c: {a: g[c][a][:] for a in ("components", "valid", "fit")}
                         for c in g.group_keys()}
        self.fit_contigs = [c for c, a in self._contigs.items() if a["fit"].any()]

    @classmethod
    def of(cls, pon) -> "WaveBasis | None":
        """The basis of a ``PanelOfNormals`` (or of its Zarr root), None without one."""
        root = getattr(pon, "root", pon)
        return cls(root) if WAVE_GROUP in root else None

    def coefficients(self, ratio: dict[str, np.ndarray], mask: dict[str, np.ndarray],
                     k: int | None = None, exclude: tuple[str, ...] = (),
                     robust: bool = True) -> np.ndarray:
        """The genome's coefficients on the first ``k`` components, fitted on the
        fit bins of its contigs (``exclude``: those not at two copies). ``ratio``:
        GC-corrected copy ratio per contig, before any panel."""
        k = self.k if k is None else max(0, min(k, self.k))
        xs, fits, comps = [], [], []
        for c in self.fit_contigs:
            if c not in ratio or c in exclude or "median_all" not in self.root[c]:
                continue
            a = self._contigs[c]
            x = wave_profile(ratio[c], self.root[c]["median_all"][:], mask[c], self.res)
            if len(x) != len(a["fit"]):
                continue
            xs.append(x)
            fits.append(a["fit"] & np.isfinite(x))
            comps.append(a["components"][:k])
        if not xs or k == 0:
            return np.zeros(k)
        x, fit = np.concatenate(xs), np.concatenate(fits)
        if fit.sum() < 10 * k:
            return np.zeros(k)
        x = np.where(fit, x, 0.0) - float(np.median(x[fit]))
        return fit_coefficients(x[fit], np.concatenate(comps, axis=1)[:, fit].T, robust=robust)

    def log2_wave(self, contig: str, coeffs: np.ndarray, n_bins: int) -> np.ndarray:
        """The fitted wave (log2) per depth bin of ``contig``: its value at the
        centre of each valid wave bin, interpolated linearly (flat beyond the
        first and last ones). Zero for a contig without a basis."""
        a = self._contigs.get(contig)
        if a is None or not a["valid"].any() or not len(coeffs):
            return np.zeros(n_bins)
        v = a["valid"]
        wave = a["components"][: len(coeffs), v].T.astype(np.float64) @ coeffs
        return np.interp(np.arange(n_bins) + 0.5, (np.flatnonzero(v) + 0.5) * self.res, wave)

    def factor(self, contig: str, coeffs: np.ndarray, n_bins: int) -> np.ndarray:
        """What the copy ratio of ``contig`` is divided by."""
        return np.exp2(self.log2_wave(contig, coeffs, n_bins))
