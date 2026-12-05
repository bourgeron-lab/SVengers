"""Trio-based specificity metrics as a function of the quality threshold.

For each threshold, genotypes below it (on GQ, or SQ when the cohort VCF
carries it) are treated as no-calls, then the Mendelian-violation rate and
the het transmission rate are recomputed. MVR falling and transmission
approaching 50% as the threshold rises is the headline truth-set-free
specificity figure.
"""

from __future__ import annotations

import csv
import logging
from pathlib import Path

import pysam

from ..cohort.mendel import (
    _gt_of,
    child_is_male,
    child_sexes,
    classify_trio,
    deciding_parents,
    mother_gt_of,
    site_mode,
    transmit_parents,
)
from ..ped import Pedigree
from ..vcfout import span, spec_coords

logger = logging.getLogger(__name__)

SWEEP_COLUMNS = [
    "threshold", "field", "n_genotyped", "n_carrier",
    "n_violation", "mvr", "n_transmit_opportunity", "transmission", "n_denovo",
]


def _qual_of(rec, sample: str, field: str) -> float:
    fmt = rec.samples.get(sample)
    if fmt is None:
        return 0.0
    val = fmt.get(field)
    return float(val) if val is not None else 0.0


def _sweep_region(task) -> list[dict[str, int]]:
    from ..parallel import fetch_region

    cohort_vcf, region, usable, thresholds, field, pass_only, exclude_rescue, male = task
    counters = [
        {"n_geno": 0, "n_carrier": 0, "n_viol": 0, "n_opp": 0, "n_trans": 0, "n_denovo": 0}
        for _ in thresholds
    ]
    with pysam.VariantFile(str(cohort_vcf)) as vcf:
        vcf.subset_samples(sorted({i.sample_id for t in usable for i in t}))
        records = fetch_region(vcf, region) if region is not None else vcf
        spec = spec_coords(vcf.header)
        for rec in records:
            if pass_only and set(rec.filter.keys()) - {"PASS"}:
                continue
            if exclude_rescue and rec.info.get("RESCUE"):
                continue
            mode = site_mode(rec.contig, *span(rec, spec))
            for child, father, mother in usable:
                cgt, _ = _gt_of(rec, child.sample_id)
                fgt, _ = _gt_of(rec, father.sample_id)
                mgt, _ = mother_gt_of(rec, mother.sample_id, mode)
                if cgt is None or fgt is None or mgt is None:
                    continue
                minq = min(
                    _qual_of(rec, ind.sample_id, field)
                    for ind in (child, *deciding_parents(mode, father, mother))
                )
                inheritance, violation = classify_trio(
                    cgt, fgt, mgt, mode, child_is_male(male, child.sample_id, mode)
                )
                carrier = sum(cgt) > 0
                opp = sum(1 for pgt in transmit_parents(mode, fgt, mgt) if sum(pgt) == 1)
                for k, th in enumerate(thresholds):
                    if th > minq:
                        break
                    c = counters[k]
                    c["n_geno"] += 1
                    if carrier:
                        c["n_carrier"] += 1
                        c["n_trans"] += opp
                    if violation:
                        c["n_viol"] += 1
                    if inheritance == "denovo":
                        c["n_denovo"] += 1
                    c["n_opp"] += opp
    return counters


def sweep(
    cohort_vcf: str | Path,
    pedigree: Pedigree,
    thresholds: list[float] = (0, 3, 7, 10, 13, 17, 20, 30),
    field: str = "GQ",
    out_tsv: str | Path | None = None,
    pass_only: bool = False,
    exclude_rescue: bool = False,
    jobs: int = 1,
) -> list[dict]:
    from ..parallel import pmap, split_regions

    trios = pedigree.trios()
    thresholds = sorted(thresholds)
    # single streaming pass: per (site, trio) update every threshold <= min GQ
    # (storing all trio genotypes first costs tens of GB at 2676 x 80k sites);
    # with jobs > 1, one pass per region in parallel, counters summed
    with pysam.VariantFile(str(cohort_vcf)) as vcf:
        vcf_samples = set(vcf.header.samples)
        usable = [t for t in trios if all(i.sample_id in vcf_samples for i in t)]
        if not usable:
            raise ValueError("No complete trio present in the cohort VCF")
        if field not in vcf.header.formats:
            raise ValueError(f"FORMAT/{field} absent from {cohort_vcf}")
    male = child_sexes(cohort_vcf, usable, pedigree)
    regions = split_regions(cohort_vcf, jobs)
    tasks = [
        (str(cohort_vcf), region, usable, thresholds, field, pass_only, exclude_rescue, male)
        for region in regions
    ]
    counters = [
        {"n_geno": 0, "n_carrier": 0, "n_viol": 0, "n_opp": 0, "n_trans": 0, "n_denovo": 0}
        for _ in thresholds
    ]
    for part in pmap(_sweep_region, tasks, jobs):
        for c, p in zip(counters, part, strict=True):
            for k, v in p.items():
                c[k] += v

    rows = []
    for th, c in zip(thresholds, counters, strict=True):
        n_geno, n_carrier = c["n_geno"], c["n_carrier"]
        n_viol, n_opp, n_trans, n_denovo = (
            c["n_viol"], c["n_opp"], c["n_trans"], c["n_denovo"]
        )
        rows.append({
            "threshold": th, "field": field,
            "n_genotyped": n_geno, "n_carrier": n_carrier,
            "n_violation": n_viol,
            "mvr": round(n_viol / n_geno, 5) if n_geno else "",
            "n_transmit_opportunity": n_opp,
            "transmission": round(n_trans / n_opp, 4) if n_opp else "",
            "n_denovo": n_denovo,
        })
        logger.info(
            "%s>=%s: %d genotyped, MVR %s, transmission %s, %d de novo",
            field, th, n_geno, rows[-1]["mvr"], rows[-1]["transmission"], n_denovo,
        )

    if out_tsv:
        with open(out_tsv, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=SWEEP_COLUMNS, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    return rows
