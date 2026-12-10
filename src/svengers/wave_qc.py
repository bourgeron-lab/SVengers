"""Per-genome wave QC: how wavy a genome's coverage is before and after the wave
correction, and what its wave follows.

Two covariates are read per wave bin (100 kb): the regional GC content of the
reference, and replication timing (an early-replicating region has more copies in a
dividing cell). The genome's 100 kb profile (log2 ratio to the panel median, euploid
autosomes, before the wave correction; bins of CNVs set aside) is regressed on each and
on both. Observed on GHFC genomes (docs/wave_basis.md):

- library batches (HiSeq X) follow regional GC (high GC over-covered);
- cell-line DNA (EBV-transformed lymphoblastoid lines) follows replication timing,
  early regions over-covered;
- a few genomes follow replication timing reversed, early regions under-covered (seen
  in genomes with few mitochondrial copies; cause not established).

The cause is a label read from those fits; the numbers behind it are in the row.

The fitted wave itself (the panel's wave basis, `cohort/wave.py`) is written as a 100 kb
track, log2 of the factor the copy ratio is divided by: other tools (coverage tracks,
WisecondorX) can divide their own counts by it.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

import numpy as np

from .cohort.wave import WaveBasis, is_autosome, wave_profile
from .qc import sample_wave_score

logger = logging.getLogger(__name__)

QC_VERSION = 1
CNV_CLIP = 0.3        # |log2 - median| beyond which a 100 kb bin is a CNV, not a wave
MIN_BINS = 1000       # wave bins needed for the fits
# cause thresholds, checked on 2,960 GHFC genomes (docs/wave_basis.md, Wave QC)
WAVY_SD = 0.03        # wave amplitude (robust SD of the 100 kb profile explained by the
                      # basis, log2) below which a genome has no wave to explain
EXPLAINED_R2 = 0.25   # joint R2 of GC and timing below which the wave is "unexplained"

COLUMNS = (
    "sample", "qc_version", "wave_score", "wave_score_corrected", "noise100_before",
    "noise100_after", "wave_amplitude", "gc_r2", "gc_slope", "rt_r2", "rt_slope",
    "joint_r2", "gc_unique_r2", "rt_unique_r2", "cause", "wave_k", "wave_coeffs", "n_bins",
)


def read_timing(path: str | Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """{contig: (bin starts, values)} of a replication-timing table
    (`workflows/make_replication_timing.py`: contig, start, end, value, n_points)."""
    out: dict[str, tuple[list, list]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(("#", "contig")) or not line.strip():
                continue
            f = line.split("\t")
            s, v = out.setdefault(f[0], ([], []))
            s.append(int(f[1]))
            v.append(float(f[3]))
    return {c: (np.asarray(s), np.asarray(v)) for c, (s, v) in out.items()}


def per_wave_bin(track: tuple[np.ndarray, np.ndarray] | None, n: int, span_bp: int) -> np.ndarray:
    """Mean of a (starts, values) track over each of ``n`` wave bins of ``span_bp``."""
    out = np.full(n, np.nan)
    if track is None:
        return out
    starts, vals = track
    idx = starts // span_bp
    ok = (idx >= 0) & (idx < n)
    total = np.bincount(idx[ok], vals[ok], minlength=n)[:n]
    count = np.bincount(idx[ok], minlength=n)[:n]
    has = count > 0
    out[has] = total[has] / count[has]
    return out


def gc_per_wave_bin(gc: np.ndarray, nfrac: np.ndarray, res: int, max_nfrac: float = 0.1) -> np.ndarray:
    """Mean GC fraction of the depth bins of each wave bin (bins with N left out)."""
    n = -(-len(gc) // res)
    g = np.full(n * res, np.nan)
    ok = np.isfinite(gc) & (nfrac <= max_nfrac)
    g[: len(gc)][ok] = gc[ok]
    g = g.reshape(n, res)
    count = np.isfinite(g).sum(axis=1)
    out = np.full(n, np.nan)
    has = count >= res // 2
    out[has] = np.nanmean(g[has], axis=1)
    return out


def _robust_sd(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    return float(1.4826 * np.median(np.abs(v - np.median(v)))) if len(v) else float("nan")


def _sd(v: np.ndarray) -> float:
    v = v[np.isfinite(v)]
    return float(np.std(v)) if len(v) else float("nan")


def _r2(y: np.ndarray, *xs: np.ndarray) -> tuple[float, np.ndarray]:
    """(R2, slopes) of y on the columns xs (plus an intercept)."""
    a = np.column_stack([np.ones(len(y)), *xs])
    coef, *_ = np.linalg.lstsq(a, y, rcond=None)
    resid = y - a @ coef
    tot = float(((y - y.mean()) ** 2).sum())
    return (1.0 - float((resid**2).sum()) / tot if tot > 0 else 0.0), coef[1:]


def classify(amplitude: float | None, gc_unique: float, rt_unique: float, joint: float,
             rt_slope: float) -> str:
    """The wave's likely cause from the fits (see the module docstring)."""
    if amplitude is None or not np.isfinite(amplitude) or amplitude < WAVY_SD:
        return "none"
    if not np.isfinite(joint) or joint < EXPLAINED_R2:
        return "unexplained"
    if np.isfinite(rt_unique) and rt_unique > gc_unique:
        return "replication_timing" if rt_slope > 0 else "replication_timing_reversed"
    return "gc"


def wave_qc(sample: str, ratio: dict[str, np.ndarray], mask: dict[str, np.ndarray],
            ploidy: dict[str, int], pon, gc: dict[str, np.ndarray],
            nfrac: dict[str, np.ndarray], timing: dict | None, bin_size: int,
            coeffs: np.ndarray | None = None, k: int = 10,
            wave_score: float | None = None, wave_score_corrected: float | None = None,
            ) -> tuple[dict, dict[str, tuple[np.ndarray, np.ndarray]]]:
    """(QC row, wave track) of one genome.

    ``ratio``: GC-corrected copy ratio per contig, before any panel; ``pon``: a
    ``PanelOfNormals`` (its profile is the reference; its basis, if any, gives the
    fitted wave); ``coeffs``: the genome's coefficients when the call fitted them (else
    fitted here on its first ``k`` components); ``timing``: `read_timing` or None.
    Wave scores not given are computed (after correction: ratio / fitted wave / panel
    median). The track: {contig: (wave bin starts in bp, log2 of the fitted wave)}."""
    basis = WaveBasis.of(pon) if k > 0 else None
    res = basis.res if basis is not None else 100
    span_bp = res * bin_size
    euploid = [c for c in ratio if is_autosome(c) and int(ploidy.get(c, 2)) == 2]
    if basis is not None and coeffs is None:
        coeffs = basis.coefficients(ratio, mask, k=k,
                                    exclude=tuple(c for c in ratio if c not in euploid
                                                  and is_autosome(c)))
    if coeffs is not None:
        coeffs = np.asarray(coeffs, dtype=np.float64)

    xs, ws, gcs, rts = [], [], [], []
    for c in euploid:
        prof = pon.profile(c)
        if prof is None or len(prof[0]) != len(ratio[c]):
            continue
        x = wave_profile(ratio[c], prof[0], mask[c], res)
        n = len(x)
        w = np.full(n, np.nan)
        if basis is not None and c in basis._contigs and len(basis._contigs[c]["valid"]) == n:
            a = basis._contigs[c]
            w[a["valid"]] = (a["components"][: len(coeffs), a["valid"]].T.astype(np.float64)
                             @ coeffs)
        xs.append(x)
        ws.append(w)
        gcs.append(gc_per_wave_bin(gc[c], nfrac[c], res) if c in gc else np.full(n, np.nan))
        rts.append(per_wave_bin((timing or {}).get(c), n, span_bp))
    x, w, g, t = (np.concatenate(v) if v else np.zeros(0) for v in (xs, ws, gcs, rts))
    x = x - np.nanmedian(x) if len(x) else x
    keep = np.isfinite(x) & (np.abs(x) <= CNV_CLIP)

    row: dict = {"sample": sample, "qc_version": QC_VERSION, "n_bins": int(keep.sum())}
    # noise: the plain SD of the clipped profile, what the coefficients minimise (a robust
    # SD of the bulk rises in a genome without wave, its fit being led by the tails)
    row["noise100_before"] = _sd(x[keep])
    if basis is not None and coeffs is not None:
        wk = keep & np.isfinite(w)
        row["noise100_before"] = _sd(x[wk])
        row["noise100_after"] = _sd((x - w)[wk])
        row["wave_amplitude"] = _robust_sd(w[wk])
        row["wave_k"] = len(coeffs)
        row["wave_coeffs"] = ",".join(f"{v:.4f}" for v in coeffs)
    else:
        row.update(noise100_after=None, wave_amplitude=None, wave_k=0, wave_coeffs="")

    # what the wave follows: the profile before correction against each covariate
    fit = keep & np.isfinite(g)
    have_t = timing is not None and np.isfinite(t[fit]).sum() >= MIN_BINS
    if have_t:
        fit &= np.isfinite(t)
    if fit.sum() >= MIN_BINS:
        y = x[fit]
        gz = (g[fit] - g[fit].mean()) / max(g[fit].std(), 1e-9)
        r2_gc, (s_gc,) = _r2(y, gz)
        row.update(gc_r2=r2_gc, gc_slope=float(s_gc))
        if have_t:
            tz = (t[fit] - t[fit].mean()) / max(t[fit].std(), 1e-9)
            r2_rt, (s_rt,) = _r2(y, tz)
            r2_both, _ = _r2(y, gz, tz)
            row.update(rt_r2=r2_rt, rt_slope=float(s_rt), joint_r2=r2_both,
                       gc_unique_r2=r2_both - r2_rt, rt_unique_r2=r2_both - r2_gc)
        else:
            row.update(rt_r2=None, rt_slope=None, joint_r2=r2_gc, gc_unique_r2=r2_gc,
                       rt_unique_r2=None)
    else:
        row.update(gc_r2=None, gc_slope=None, rt_r2=None, rt_slope=None, joint_r2=None,
                   gc_unique_r2=None, rt_unique_r2=None)
    amp = row["wave_amplitude"]
    if amp is None:   # no basis: what the covariates explain of the profile
        amp = (row["noise100_before"] * np.sqrt(max(row["joint_r2"] or 0.0, 0.0)))
    row["cause"] = classify(amp, _nan(row["gc_unique_r2"]), _nan(row["rt_unique_r2"]),
                            _nan(row["joint_r2"]), _nan(row["rt_slope"]))

    # wave scores and the track
    track: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    if basis is not None and coeffs is not None:
        for c, a in basis._contigs.items():
            if c not in ratio or not a["valid"].any():
                continue
            v = a["valid"]
            track[c] = (np.flatnonzero(v) * span_bp,
                        a["components"][: len(coeffs), v].T.astype(np.float64) @ coeffs)
    if wave_score is None:
        wave_score = sample_wave_score(ratio, mask, bin_size)[0]
    if wave_score_corrected is None and basis is not None and coeffs is not None:
        corrected = {}
        for c in euploid:
            prof = pon.profile(c)
            if prof is None or len(prof[0]) != len(ratio[c]):
                continue
            med = prof[0]
            ok = np.isfinite(med) & (med >= 0.25)
            r = np.where(ok, ratio[c] / np.where(ok, med, 1.0), np.nan)
            corrected[c] = r / basis.factor(c, coeffs, len(r))
        wave_score_corrected = sample_wave_score(
            corrected, {c: mask[c] | ~np.isfinite(corrected[c]) for c in corrected}, bin_size)[0]
    row["wave_score"] = wave_score
    row["wave_score_corrected"] = wave_score_corrected
    return row, track


def _nan(v) -> float:
    return float("nan") if v is None else float(v)


def format_row(row: dict) -> str:
    def fmt(v):
        if v is None or (isinstance(v, float) and not np.isfinite(v)):
            return "NA"
        return f"{v:.4f}" if isinstance(v, float) else str(v)
    return "\t".join(fmt(row.get(c)) for c in COLUMNS)


def write_track(path: str | Path, sample: str, track: dict, span_bp: int, k: int) -> None:
    """The fitted wave as a bedGraph (gzipped): contig, start, end, log2 factor."""
    with gzip.open(path, "wt") as out:
        out.write(f"# sample={sample} wave basis k={k}: log2 of the factor the copy ratio "
                  "is divided by (linear interpolation between bin centres)\n")
        for c in sorted(track, key=_contig_key):
            starts, vals = track[c]
            for s, v in zip(starts, vals, strict=True):
                out.write(f"{c}\t{int(s)}\t{int(s) + span_bp}\t{v:.5f}\n")


def _contig_key(c: str):
    s = c.removeprefix("chr")
    return (0, int(s)) if s.isdigit() else (1, s)


def store_wave_qc(store_path: str | Path, fasta: str | Path, resources_dir: str | Path,
                  pon_path: str | Path | None = None, timing: dict | None = None,
                  k: int = 10, tracks_dir: str | Path | None = None) -> dict:
    """The QC row of an evidence store (and its wave track in ``tracks_dir``).

    The depth is the GC-corrected one before any panel (``depth_gc``, else the
    ``depth_corr`` of a store called without one). The panel is ``pon_path``, else
    the one the store was called with. A store whose call applied a wave basis keeps
    its coefficients and scores (``wave_coeffs``, ``wave_score_pon``): they are read,
    not refitted, so the row describes the correction that call made."""
    from .cohort.pon import PanelOfNormals, depth_input
    from .extract.store import EvidenceStore
    from .reference import ReferenceTracks, build_tracks, read_fai

    store = EvidenceStore(store_path)
    meta = store.meta
    pon_path = pon_path or meta.get("pon")
    if not pon_path:
        raise ValueError(f"{store_path}: no panel of normals (give --pon)")
    pon = PanelOfNormals(pon_path)
    if pon.bin_size != store.bin_size:
        raise ValueError(f"{store_path}: bin size {store.bin_size} != panel {pon.bin_size}")
    source = depth_input(store)
    md = float(meta["mean_depth"])
    contigs = [c for c in store.contigs if source in store.root[c]]
    ratio = {c: np.asarray(store.root[c][source][:], np.float64) / md for c in contigs}
    mask = {c: np.asarray(store.root[c]["mask"][:], bool) for c in contigs}
    by_name = {c.name: c for c in read_fai(fasta)}
    tracks = ReferenceTracks(build_tracks(fasta, [by_name[c] for c in contigs if c in by_name],
                                          store.bin_size, resources_dir))
    applied = meta.get("wave_coeffs")
    coeffs = np.asarray(applied, np.float64) if applied is not None else None
    row, track = wave_qc(
        store.sample, ratio, mask, dict(meta.get("ploidy") or {}), pon,
        {c: tracks.gc(c) for c in contigs if c in by_name},
        {c: tracks.nfrac(c) for c in contigs if c in by_name}, timing, store.bin_size,
        coeffs=coeffs, k=len(coeffs) if coeffs is not None else k,
        wave_score=meta.get("wave_score"),
        wave_score_corrected=meta.get("wave_score_pon") if applied is not None else None,
    )
    if tracks_dir is not None and track:
        basis = WaveBasis.of(pon)
        write_track(Path(tracks_dir) / f"{store.sample}.wave.bedgraph.gz", store.sample, track,
                    basis.res * store.bin_size, int(row["wave_k"]))
    return row
