"""Sample-level QC metrics computed at calling time.

Wave score: some libraries show megabase-scale sinusoidal coverage
oscillations ("waves", insert-size/GC batch artifacts) that survive GC
correction. Wavy samples fragment the CN-HMM into spurious segments, flood the
hidden-split realignment with candidate windows (5x median calling runtime on
GHFC) and carry a higher false-call rate — the score is stored in the evidence
store, exposed in the cohort report and fed to the filter model as a covariate.

The metric follows the GHFC wave-detector's dominant component: the fraction
of spectral energy at low frequencies. Depth ratio is cut into 10 Mb windows;
per window, the linearly-detrended signal's FFT energy at periods >= 200 kb is
divided by the total energy; per-contig score is the median over windows and
the sample score the mean over contigs. Range [0, 1]; flat noise ~= the
fraction of spectrum bins in the wave band (a few percent), wavy GHFC samples
reach 0.5+ on the corrected ratio.
"""

from __future__ import annotations

import numpy as np

WINDOW_BP = 10_000_000   # spectral window
# Report/QC warning threshold. Calibrated on 592 GHFC genomes against the GHFC
# wave-detector labels (AUC 0.946). Two candidates from that calibration:
# 0.145 = p95 of normal samples (sensitivity 0.80, specificity 0.95) and
# 0.128 = Youden-optimal (sensitivity 0.93, specificity 0.87). Switched to
# 0.128 on 2026-09-25: dataset_paper's top de novo outliers included two
# samples (SMP-06/X, score 0.139/0.140) that were poorly genotyped in the
# same way as a confirmed wavy sibling case (SMP-05, 0.178) but sat just
# under 0.145 — the extra false-positive rate is an acceptable trade for
# catching them. On the CORRECTED ratio the dynamic range is compressed (GC
# correction absorbs part of the artifact), hence thresholds well below the
# raw-coverage scores. See docs/wave_qc_validation.md.
WAVE_WARN = 0.128
# A store called with a panel carrying a wave basis (cohort/wave.py, attr
# wave_coeffs) has its waves divided out: what remains is read on the corrected
# depth (wave_score_pon), on another scale. Genomes without wave sit at 0.014-0.016
# there, corrected wavy ones at 0.02-0.03; of 2,960 GHFC genomes 6 stay at 0.05 or
# more (one at 0.096, whose pattern the basis does not hold). Provisional: set on
# that distribution, not on reviewed calls (docs/wave_basis.md).
WAVE_WARN_CORRECTED = 0.05


def wave_qc(meta) -> tuple[float | None, dict, float]:
    """(wave score, per-contig scores, warning threshold) the QC reads for a store:
    after the wave correction when the call applied one, else before any panel.
    The filter's features and rescue rules keep ``wave_score`` (as sequenced): the
    models are trained on it."""
    if meta.get("wave_coeffs") is not None and meta.get("wave_score_pon") is not None:
        return (float(meta["wave_score_pon"]), meta.get("wave_by_contig_pon") or {},
                WAVE_WARN_CORRECTED)
    w = meta.get("wave_score")
    return (None if w is None else float(w)), meta.get("wave_by_contig") or {}, WAVE_WARN
WAVE_MAX_K = 50          # FFT bins 1..50 = periods >= WINDOW_BP/50 = 200 kb
MIN_VALID_FRAC = 0.5     # a window needs this fraction of unmasked bins


def contig_wave_score(
    ratio: np.ndarray, mask: np.ndarray, bin_size: int
) -> float | None:
    """Low-frequency spectral energy fraction of one contig's copy-ratio track.

    Masked bins are filled with the window mean (spectrally neutral) rather
    than interpolated, so long masked stretches cannot fabricate waves.
    """
    n_win = WINDOW_BP // bin_size
    if n_win < 4 * WAVE_MAX_K or len(ratio) < n_win:
        return None
    scores = []
    x = np.arange(n_win, dtype=np.float64)
    for lo in range(0, len(ratio) - n_win + 1, n_win // 2):
        win = ratio[lo:lo + n_win].astype(np.float64)
        ok = ~mask[lo:lo + n_win] & np.isfinite(win)
        if ok.mean() < MIN_VALID_FRAC:
            continue
        w = win.copy()
        w[~ok] = win[ok].mean()
        if w.std() < 1e-6:
            continue
        # linear detrend (numpy-only)
        slope, intercept = np.polyfit(x, w, 1)
        w -= slope * x + intercept
        power = np.abs(np.fft.rfft(w)) ** 2
        total = float(power[1:].sum())
        if total <= 0:
            continue
        scores.append(float(power[1:WAVE_MAX_K + 1].sum()) / total)
    return float(np.median(scores)) if scores else None


def sample_wave_score(
    ratio_by_contig: dict[str, np.ndarray],
    mask_by_contig: dict[str, np.ndarray],
    bin_size: int,
    min_contigs: int = 10,
) -> tuple[float | None, dict[str, float]]:
    """(genome score, per-contig scores). None when too few contigs qualify
    (e.g. single-contig smoke runs — the per-contig dict is still returned)."""
    per_contig = {}
    for name, ratio in ratio_by_contig.items():
        s = contig_wave_score(ratio, mask_by_contig[name], bin_size)
        if s is not None:
            per_contig[name] = s
    if len(per_contig) < min_contigs:
        return None, per_contig
    return float(np.mean(list(per_contig.values()))), per_contig


def store_wave_score(store) -> tuple[float | None, dict[str, float]]:
    """`sample_wave_score` recomputed from an evidence store.

    The store keeps the corrected depth and the mask the call computed the
    score from; the score is a spectral fraction, blind to the depth scale,
    so it comes back exact to float32 rounding (1e-8 on two 0.4 stores). A
    store called with a PoN keeps the PoN-corrected depth: what comes back is
    then its wave_score_pon (schema 0.5 records both at call time)."""
    ratio, mask = {}, {}
    for contig in store.contigs:
        _, corr, m = store.depth(contig)
        ratio[contig] = np.asarray(corr, dtype=np.float64)
        mask[contig] = np.asarray(m, dtype=bool)
    return sample_wave_score(ratio, mask, store.bin_size)


def backfill_wave(path, force: bool = False) -> tuple[float | None, bool]:
    """(wave score, written) for one store: stores called before schema 0.4
    (2,517 of dataset_paper's 2,670) carry no wave_score, which leaves every
    wavy genome among them invisible to the report's QC. Writes wave_score and
    wave_by_contig into the store attributes, as a 0.4 call does; the schema
    version is left alone (no array changes)."""
    import zarr

    from .extract.store import EvidenceStore

    store = EvidenceStore(path)
    if store.meta.get("wave_score") is not None and not force:
        return float(store.meta["wave_score"]), False
    score, per_contig = store_wave_score(store)
    zarr.open_group(str(path), mode="r+").attrs.update(
        wave_score=score,
        wave_by_contig={k: round(v, 4) for k, v in per_contig.items()},
        wave_backfilled=True,
    )
    return score, True


# Junction density: soft clips the scan stored per Mb of autosome per 1x of
# coverage. Junction-dense libraries (normal depth, about five times the usual
# chimeric reads) take the memory and time of `call`. dataset_paper (2,670
# genomes, re-call of 2026-12-02): median 138, p95 431, p99 570; the five
# genomes `call` exceeded 24 GB on were the top five (3,145-4,011, 31-32 GB at
# their peak), the next one 1,354 (11 GB); SLURM's memory peak follows the rate
# (Spearman 0.87), not coverage (0.02).
CLIP_RATE_WARN = 1000.0
_AUTOSOMES = frozenset([f"chr{i}" for i in range(1, 23)] + [str(i) for i in range(1, 23)])


def clip_rate(root) -> float | None:
    """Clips per Mb of autosome per 1x coverage of an evidence store (a zarr
    group), from the lengths of its arrays: nothing is read. None without
    coverage or autosomes with clip arrays (bedgraph-only calls)."""
    attrs = dict(root.attrs)
    cov = attrs.get("coverage") or attrs.get("mean_depth")
    if not cov or "bin_size" not in attrs:
        return None
    n, mb = 0, 0.0
    for name in _AUTOSOMES & set(root.group_keys()):
        g = root[name]
        if "sr" not in g or "depth_raw" not in g:
            continue
        n += int(g["sr"]["pos"].shape[0])
        mb += g["depth_raw"].shape[0] * int(attrs["bin_size"]) / 1e6
    return n / mb / float(cov) if mb else None


def store_clip_rate(store) -> float | None:
    """The rate a call recorded (``clip_rate``), or the same measured from the
    arrays of a store called before it was recorded."""
    v = store.meta.get("clip_rate")
    return float(v) if v is not None else clip_rate(store.root)
