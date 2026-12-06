"""Readers of the cohort VCF into per-site records and genotype matrices."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pysam

from ..vcfout import span as vcf_span
from ..vcfout import spec_coords
from .labels import REPORT_TYPES


def _read_cohort_region(task):
    """Sites and genotype rows of one region (all of the file when the
    region is None) — see _read_cohort_vcf."""
    from ..parallel import fetch_region

    path, region, with_cn = task
    sites = []
    nalt_rows, gq_rows, cn_rows = [], [], []
    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
        n = len(samples)
        # pysam raises on rec.info.get(key) when key is undeclared in the
        # header (rather than returning the default) — these three are only
        # present on cohorts that went through the current merge/cohort-filter
        # (SQMAX/SQMEAN from merge, CARRIER_FRAC/REF_CARRIER_FRAC from
        # cohort-filter); older cohorts re-filtered without a full re-merge
        # lack SQMAX entirely.
        has_sqmax = "SQMAX" in vcf.header.info
        has_carrier_frac = "CARRIER_FRAC" in vcf.header.info
        has_ref_carrier_frac = "REF_CARRIER_FRAC" in vcf.header.info
        has_ft = "FT" in vcf.header.formats
        # site-level evidence of the family export (#8), when declared
        extra = [k for k in ("PRECISE_FRAC", "SQMEAN", "NSAMPLES", "CN_DISC", "REF_AF")
                 if k in vcf.header.info]
        lengths = {c.name: c.length for c in vcf.header.contigs.values()}
        spec = spec_coords(vcf.header)
        records = fetch_region(vcf, region) if region is not None else vcf
        for rec in records:
            if rec.info.get("SVTYPE") not in REPORT_TYPES:
                continue
            # sites merged before merge clamped END run up to one depth bin
            # past the contig end, and family rows without an own span keep
            # the site's ends (same bound as own_call_index)
            start, stop = vcf_span(rec, spec)
            if lengths.get(rec.contig):
                stop = min(stop, lengths[rec.contig])
            af = rec.info.get("AF", (0.0,))
            af = af[0] if isinstance(af, tuple) else af
            nalt = np.full(n, -1, np.int8)   # -1 = missing
            gq = np.zeros(n, np.int16)
            cn = np.full(n, -1, np.int8) if with_cn else None
            for i, s in enumerate(samples):
                fmt = rec.samples[s]
                gt = fmt.get("GT")
                if has_ft and fmt.get("FT") not in ("PASS", ".", "", None):
                    # FORMAT/FT=WeakSupport: a non-reference genotype with no read of its
                    # own (cohort-filter); ped-annotate reads it as missing, so do the
                    # pages and the export, and it carries nothing
                    gt = None
                if gt is not None and None not in gt:
                    # a haploid call (a man on chrX or chrY outside the PARs) counts as
                    # homozygous, as the report and the export showed it before v3.0
                    nalt[i] = 2 * min(gt[0], 1) if len(gt) == 1 else sum(gt)
                    gq[i] = int(fmt.get("GQ") or 0)
                if with_cn:
                    v = fmt.get("CN")
                    if v is not None:
                        cn[i] = min(int(v), 127)
            sites.append({
                "id": rec.id, "contig": rec.contig, "start": start, "end": stop,
                "svtype": rec.info.get("SVTYPE", "?"), "size": stop - start,
                "af": float(af), "ns": int(rec.info.get("NS", 0)),
                "ncarrier": int(rec.info.get("NCARRIER", 0)),
                "hwe": float(rec.info.get("HWE_P", 1.0)),
                "filter": ";".join(rec.filter.keys()) or "PASS",
                "rescue": rec.info.get("RESCUE", "") or "",
                "sqmax": rec.info.get("SQMAX") if has_sqmax else None,
                "carrier_frac": rec.info.get("CARRIER_FRAC") if has_carrier_frac else None,
                "ref_carrier_frac": rec.info.get("REF_CARRIER_FRAC") if has_ref_carrier_frac else None,
                **{k.lower(): rec.info.get(k) for k in extra},
            })
            nalt_rows.append(nalt)
            gq_rows.append(gq)
            if with_cn:
                cn_rows.append(cn)
    nalt_m = np.vstack(nalt_rows) if nalt_rows else np.zeros((0, n), np.int8)
    gq_m = np.vstack(gq_rows) if gq_rows else np.zeros((0, n), np.int16)
    cn_m = (
        np.vstack(cn_rows) if cn_rows else np.zeros((0, n), np.int8)
    ) if with_cn else None
    return samples, sites, nalt_m, gq_m, cn_m


def cohort_ploidy(path: Path) -> dict:
    """{sample: SamplePloidy} from the cohort VCF's ``##svengers_ploidy`` lines
    (cohort-filter, from v3.0); empty for an older cohort, whose genotypes are
    diploid everywhere."""
    from ..sexes import read_header

    with pysam.VariantFile(str(path)) as vcf:
        return read_header(vcf.header)


def copies_at(p, mode: str) -> int:
    """Copies of a sample of SamplePloidy ``p`` at a site of ``mode``
    (sexes.site_mode); 2 without a ploidy (a cohort VCF before v3.0)."""
    return 2 if p is None or mode == "auto" else p.at(mode)


def site_copies(ploidy: dict, sample: str, mode: str) -> int:
    """copies_at for ``sample`` of a {sample: SamplePloidy} map."""
    return copies_at(ploidy.get(sample), mode)


def _read_cohort_vcf(path: Path, with_cn: bool = False, jobs: int = 1):
    """One dict per site + compact genotype matrices.

    Dict-of-dicts genotypes cost ~80 bytes/genotype and OOM-killed the report
    on 238k sites x 2670 samples (635M genotypes); nalt/gq live in two numpy
    matrices (int8+int16 = 3 bytes/genotype, ~1.9 GB at that scale) and each
    site carries its row index. ``with_cn`` adds an int8 copy-number matrix
    (family events pages show GT:GQ:CN; 1 byte/genotype more).

    ``jobs`` > 1 (indexed VCF) decodes position-ordered regions in parallel
    — one core spent ~1.5 h in this loop on 2670 samples — and stacks them
    in file order.
    """
    from ..parallel import pmap, split_regions

    regions = split_regions(path, jobs)
    parts = list(pmap(_read_cohort_region, [(str(path), r, with_cn) for r in regions], jobs))
    samples = parts[0][0]
    sites = [site for part in parts for site in part[1]]
    for i, site in enumerate(sites):
        site["idx"] = i
    nalt_m = np.vstack([p[2] for p in parts])
    gq_m = np.vstack([p[3] for p in parts])
    cn_m = np.vstack([p[4] for p in parts]) if with_cn else None
    return samples, sites, nalt_m, gq_m, cn_m
