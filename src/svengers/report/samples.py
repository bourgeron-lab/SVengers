"""Per-sample QC: flags, carrier load, wave scores, large-CNV burden, sex
karyotypes and the evidence-store checks."""

from __future__ import annotations

import logging
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam

from ..qc import WAVE_WARN

# the package's logger (svengers.report), shared with generate_report
logger = logging.getLogger(__package__)


def child_quality(child: str, wave_scores: dict, low_quality_prefixes=(),
                  overloaded: dict | None = None, wave_warn: dict | None = None) -> str:
    """What makes a genome's calls less reliable, "" for a good one: a wavy
    coverage profile, an old genome (barcode prefix), an excess of carried
    sites."""
    out = []
    w = (wave_scores or {}).get(child)
    if w is not None and w >= (wave_warn or {}).get(child, WAVE_WARN):
        out.append(f"wavy {w:.3f}")
    if low_quality_prefixes and child.startswith(tuple(low_quality_prefixes)):
        out.append("génome ancien")
    if child in (overloaded or {}):
        out.append(f"charge {overloaded[child]:.1f}×")
    return ", ".join(out)


def sample_qc_flags(overloaded: dict, dn_outliers: dict) -> dict[str, list[str]]:
    """Per-sample QC alerts shown next to the carriers of a family row.

    The impact score ranks events by gene content alone, so a technically
    noisy genome floats its artefacts to the top: on dataset_paper, family
    FAM-03 held a dozen of the 57 rows at >= +1.00 (PTEN, FGFR2...).
    Carrier load and de novo count are per sample; wave is per row (see
    `row_wave_score`).
    """
    flags: dict[str, list[str]] = defaultdict(list)
    for smp, x in overloaded.items():
        flags[smp].append(f"charge {x:.1f}×")
    for smp, n in dn_outliers.items():
        flags[smp].append(f"de novo {n}")
    return dict(flags)


# Large-CNV burden alert: events >= BIG_CNV_SIZE with the carrier's own PASS
# call, per sample. dataset_paper: median 0, p99 1, max 13 (SMP-02: 13
# non-transmitted deletions >= 1 Mb on 5 chromosomes, missed by wave, carrier
# load and the de novo guard alike); >= 3 flags 2 of 2673 samples.
BIG_CNV_SIZE = 1_000_000
BIG_CNV_WARN = 3


def big_cnv_counts(events: list[dict]) -> Counter:
    """{carrier: PASS events >= BIG_CNV_SIZE backed by an own PASS call} of
    one family page (a sample belongs to one family, so it is its count)."""
    n: Counter = Counter()
    for e in events:
        if (e["filter"] == "PASS" and e.get("own") == "PASS" and e.get("svtype", "DEL") != "INV"
                and e["end"] - e["pos"] >= BIG_CNV_SIZE):
            for m in e["carriers"]:
                n[m] += 1
    return n


def row_wave_score(wave_by_contig: dict | None, sample_score: float | None,
                   contig: str, min_contigs: int = 10) -> float | None:
    """A carrier's wave score for one row: the mean of its per-contig scores
    without the row's own contig.

    The score is low-frequency spectral energy, and a large CNV is a step in
    coverage: on PMS, 26 of the 48 carriers of a >= 1 Mb chr22 deletion were
    "wavy" (54%, against 13% of parents), their chr22 alone at 0.4-0.6. Left
    out of the mean, 5 remain; a genuinely wavy genome oscillates on every
    contig and keeps its flag. Falls back to the sample score on stores
    without per-contig values.
    """
    if wave_by_contig:
        vals = [v for k, v in wave_by_contig.items() if k != contig]
        if len(vals) >= min_contigs:
            return sum(vals) / len(vals)
    return sample_score


def pass_carrier_stats(
    nalt_m: np.ndarray, gq_m: np.ndarray, pass_mask: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """(PASS carrier count, fraction of them below GQ 20) per sample.

    Vectorized over the genotype matrices the report already holds — no extra
    cohort-VCF pass. The fraction is NaN for a sample with zero PASS carriers.
    """
    pass_nalt, pass_gq = nalt_m[pass_mask], gq_m[pass_mask]
    carrier_mask = pass_nalt > 0
    n_carrier = carrier_mask.sum(axis=0)
    n_low_gq = ((pass_gq < 20) & carrier_mask).sum(axis=0)
    low_gq_frac = np.divide(
        n_low_gq.astype(np.float64), n_carrier,
        out=np.full(nalt_m.shape[1], np.nan), where=n_carrier > 0,
    )
    return n_carrier, low_gq_frac


def carrier_excess(n_carrier: np.ndarray) -> np.ndarray:
    """Per-sample PASS carrier count over the cohort median (1.0 = typical).

    The count of sites a sample carries is what actually drives runaway de
    novo counts: a child carrying 1.6x the cohort median produces thousands
    of spurious candidates even with a normal genotype-quality profile
    (dataset_paper SMP-05/U/X: 487-497k carriers vs a 308k median, Spearman
    0.69 between carrier count and de novo count among the outliers).

    Deliberately NOT the low-GQ fraction: cohort-wide, 75% of PASS carrier
    genotypes sit below GQ 20 (median 0.75, range 0.50-0.89), and those three
    samples are at 0.61-0.69 — percentiles 2-6, i.e. among the *cleanest* on
    that axis. A first version of this guard thresholded the fraction and
    flagged 2670/2670 samples.
    """
    med = float(np.median(n_carrier)) if len(n_carrier) else 0.0
    if med <= 0:
        return np.full(len(n_carrier), np.nan)
    return n_carrier / med


def _sample_karyotype(task) -> dict | None:
    """sex_chromosome_stats + classify for one sample, with the panel of
    normals its store was called with (none: no informative bins, None)."""
    import zarr

    from ..extract.store import EvidenceStore
    from ..karyotype import classify, sex_chromosome_stats

    store_path, ped_sex = task
    try:
        store = EvidenceStore(store_path)
        pon = store.meta.get("pon")
        if not pon or not Path(pon).exists():
            return None
        st = sex_chromosome_stats(store, zarr.open(pon, mode="r"))
    except (OSError, KeyError, ValueError):
        return None
    if st is None:
        return None
    return {**st, **classify(st, ped_sex)}


def sex_karyotypes(run_dir: Path, samples: list[str], ped_sex: dict[str, str | None],
                   jobs: int = 1) -> dict[str, dict]:
    """{sample: karyotype record} for the samples whose store carries a PoN."""
    from ..parallel import pmap

    tasks = [(str(run_dir / "samples" / s / f"{s}.evidence.zarr"), ped_sex.get(s)) for s in samples]
    return {s: k for s, k in zip(samples, pmap(_sample_karyotype, tasks, jobs), strict=True) if k}


STORE_SECTIONS = ("« Chromosomes sexuels » (caryotype X/Y)", "score de vague par génome "
                  "(colonne QC, alertes des lignes famille)", "bornes des lignes ajustées sur la profondeur")


def _model_version(run_dir: Path, samples: list[str]) -> str:
    """Filter model behind the per-sample calls (MODEL_VER of the first
    scored record found), "" when none is found."""
    for s in samples[:20]:
        path = run_dir / "samples" / s / f"{s}.filtered.vcf.gz"
        if not path.exists():
            continue
        try:
            with pysam.VariantFile(str(path)) as vf:
                if "MODEL_VER" not in vf.header.info:
                    continue
                for i, rec in enumerate(vf):
                    if "MODEL_VER" in rec.info:
                        return str(rec.info["MODEL_VER"])
                    if i > 1000:
                        break
        except (OSError, ValueError):
            continue
    return ""


def check_evidence_stores(run_dir: Path, samples: list[str], require: bool = True) -> list[str]:
    """The samples without an evidence store under samples/<S>/ of the run.

    Karyotypes, wave QC and depth-based row bounds read these stores and
    degrade to nothing when absent: a re-filter run (--calls_dir) published
    only the filter outputs, and the 2670-sample report of 2026-11-02 lost
    its sex-chromosome section without a word. Some missing: a warning;
    all missing: an error unless ``require`` is False."""
    missing = [s for s in samples
               if not (Path(run_dir) / "samples" / s / f"{s}.evidence.zarr").exists()]
    if not missing:
        return missing
    where = f"{Path(run_dir) / 'samples'}/<S>/<S>.evidence.zarr"
    if require and len(missing) == len(samples):
        raise FileNotFoundError(
            f"aucun store de preuves sous {where} ({len(samples)} échantillons) — sections "
            f"perdues : {'; '.join(STORE_SECTIONS)}. Liez les stores des appels "
            "(samples/<S>/ du run d'appel) ou relancez avec --allow-missing-stores"
        )
    logger.warning(
        "%d/%d échantillon(s) sans store de preuves sous %s — absents de : %s. Exemples : %s",
        len(missing), len(samples), where, "; ".join(STORE_SECTIONS),
        ", ".join(missing[:10]) + (" …" if len(missing) > 10 else ""),
    )
    return missing
