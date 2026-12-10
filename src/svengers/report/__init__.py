"""Self-contained HTML cohort report + per-family workspaces.

``svengers report`` reads a cohort run directory (the Nextflow wrapper layout:
cohort/cohort.vcf.gz, cohort/mendel_*.tsv, cohort/trio_sweep.tsv, genotypes/)
and writes:

- ``report.html`` — one static page, figures inlined as base64 PNG: run
  summary, size/AF spectra, per-sample table, MVR/transmission sweep,
  per-family sections with de novo candidates and violations, rare sites;
- ``families/<FID>/`` — one workspace per family: the family-subset VCF
  (carriers of at least one member) and its Mendel rows; with
  ``family_events``, an interactive ``events.html`` listing every DEL/DUP
  with chromosome/type selectors, genes, NDD impact and per-member GT:GQ:SQ.
"""

# ruff: noqa: F401
# The package re-exports every top-level name of the former report.py module
# (``from svengers.report import X`` keeps working). Run-time state stays in its
# module: _FAMILY_PAGE is set and read in .events (by the forked page workers);
# the name re-exported here is only its initial None.

from __future__ import annotations

import base64
import bisect
import csv
import html
import io
import logging
import os
import re
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pysam

from .. import __version__
from ..clingen import ClinGen, region_points
from ..export import DENOVO_RANK, majority_inheritance, qc_row, write_family_export
from ..karyotype import aneuploid_sex_chromosomes, is_anomaly
from ..ped import Pedigree
from ..qc import CLIP_RATE_WARN, WAVE_WARN, WAVE_WARN_CORRECTED
from ..vcfout import span as vcf_span
from ..vcfout import spec_coords
from .assets import _CSS, _EVENTS_CSS, _EVENTS_JS
from .cohortvcf import _read_cohort_region, _read_cohort_vcf, cohort_ploidy
from .collapse import (
    GAP_ABS,
    GAP_FRAC,
    GAP_MAX,
    _bridges,
    _reannotate,
    _sized_inh_by,
    _span,
    collapse_events,
)
from .denovo import (
    DENOVO_RECURRENT_MAX,
    DENOVO_REL,
    DENOVO_REL_MIN_CHILDREN,
    DENOVO_SMALL,
    collapse_denovo,
    denovo_alerts,
    denovo_counts,
    denovo_cutoff,
    denovo_event_count,
    denovo_family_counts,
    denovo_outliers,
    drop_karyotype_denovo,
)
from .depth import (
    REFINE_DELTA,
    REFINE_MAX_NOISE,
    REFINE_MAX_UNKNOWN,
    REFINE_MAX_WAVE,
    REFINE_MIN_SIZE,
    REFINE_NORMAL,
    REFINE_TYPES,
    REFINE_WIN,
    _DepthCache,
    refine_bounds,
)
from .events import (
    _EVENTS_MAX_MEMBERS,
    _FAMILY_PAGE,
    EXPORT_NONPASS_MAX_CF,
    _events_link,
    _FamilySpill,
    _run_family_page,
    _write_all_family_events,
    _write_events_page,
)
from .figures import _fig_to_b64, _img, _spectra_figures, _sweep_figure, _table
from .genes import _gene_points, _GeneIndex, _GeneTrek, _impact_points
from .labels import _DENOVO_FR, _INHERIT_FR, _NALT_GT, CNV_TYPES, REPORT_TYPES, _inherit_fr
from .mosaic import (
    FOLD_CN_TOL,
    FOLD_MIN_INSIDE,
    constitutional_events,
    fold_mosaic_fragments,
    mosaic_events,
    mosaic_flags,
)
from .owncalls import (
    _cohort_site_pass,
    _site_index,
    own_call_detail,
    own_call_fields,
    own_call_index,
    own_call_status,
    own_span,
)
from .samples import (
    BIG_CNV_SIZE,
    BIG_CNV_WARN,
    STORE_SECTIONS,
    _model_version,
    _sample_karyotype,
    big_cnv_counts,
    carrier_excess,
    check_evidence_stores,
    child_quality,
    pass_carrier_stats,
    row_wave_score,
    sample_qc_flags,
    sex_karyotypes,
)
from .subthreshold import (
    SUB_DUP_JOIN_FRAC,
    SUB_DUP_JOIN_MAX,
    SUB_DUP_MIN_SIZE,
    SUB_MAX_PER_SAMPLE,
    SUB_MIN_GQ,
    SUB_MIN_IMPACT,
    SUB_MIN_SIZE,
    SubCalls,
    _merge_member_rows,
    _sample_subthreshold,
    join_dup_pieces,
    subthreshold_candidates,
    subthreshold_events,
)
from .terminal import _terminal_losses, terminal_flags

logger = logging.getLogger(__name__)


def generate_report(
    run_dir: str | Path,
    pedigree: Pedigree | None,
    out_html: str | Path | None = None,
    cohort_name: str = "",
    make_family_workspaces: bool = True,
    min_denovo_gq: int = 20,
    genes_gff: str | Path | None = None,
    ndd_tsv: str | Path | None = None,
    clingen_genes: str | Path | None = None,
    clingen_regions: str | Path | None = None,
    segdup_bed: str | Path | None = None,
    lcr_bed: str | Path | None = None,
    max_denovo_per_child: int = 20,
    family_events: bool = False,
    events_pass_only: bool = False,
    export_nonpass_max_cf: float = EXPORT_NONPASS_MAX_CF,
    collapse_family_events: bool = True,
    min_carrier_gq: int = 20,
    mosaic_dir: str | Path | None = None,
    bnd_dir: str | Path | None = None,
    subthreshold: bool = True,
    low_quality_prefixes: tuple[str, ...] = (),
    jobs: int = 1,
    require_stores: bool = True,
) -> Path:
    run_dir = Path(run_dir)
    cohort_dir = run_dir / "cohort"
    vcf_path = cohort_dir / "cohort.vcf.gz"
    if not vcf_path.exists():
        raise FileNotFoundError(f"{vcf_path} absent — lancez le pipeline cohorte d'abord")
    # before the hours of VCF decoding: the header has the sample list
    with pysam.VariantFile(str(vcf_path)) as _hdr:
        check_evidence_stores(run_dir, list(_hdr.header.samples), require=require_stores)
    out_html = Path(out_html) if out_html else run_dir / "report.html"
    cohort_name = cohort_name or run_dir.name

    clingen = None
    if genes_gff and (clingen_genes or clingen_regions):
        clingen = ClinGen.load(clingen_genes, clingen_regions)
        logger.info("ClinGen: %d régions, %d gènes", clingen.n_regions, len(clingen.genes))
    gene_idx = _GeneIndex(genes_gff, ndd_tsv, clingen) if genes_gff else None
    # segdup/LCR are properties of the locus, so they are annotated here from
    # the site span rather than carried through the merge: that keeps them
    # available on already-merged cohorts. lcr_ovl was dead in the model up
    # to v5 (contig-naming bug), which is exactly why seeing it per event
    # matters for manual review.
    from ..filter.annotate import IntervalSet

    segdup_iv = IntervalSet.from_bed(segdup_bed) if segdup_bed else None
    lcr_iv = IntervalSet.from_bed(lcr_bed) if lcr_bed else None

    def _genes(contig: str, start: int, end: int) -> str:
        return gene_idx.genes(contig, start, end) if gene_idx else ""

    def _impact(contig: str, start: int, end: int, svtype: str = "DEL") -> tuple[float, str]:
        return gene_idx.impact(contig, start, end, svtype) if gene_idx else (0.0, "")

    def _gene_lists(contig: str, start: int, end: int):
        return gene_idx.gene_lists(contig, start, end) if gene_idx else ([], [])

    samples, sites, nalt_m, gq_m, cn_m = _read_cohort_vcf(vcf_path, with_cn=family_events, jobs=jobs)
    # each sample's chrX and chrY copies (cohort-filter): haploid genotypes shown haploid
    ploidy = cohort_ploidy(vcf_path)
    passing = [s for s in sites if s["filter"] == "PASS"]
    n_artifact = sum(1 for s in sites if "CohortArtifact" in s["filter"])
    # "rare" by carrier count (an AF cutoff is meaningless in small cohorts:
    # one carrier out of 44 samples is already AF 1.1%)
    rare = sorted(
        (s for s in passing if 0 < s["ncarrier"] <= 2),
        key=lambda s: (s["ncarrier"], -s["size"]),
    )

    sweep_rows, summary_rows = [], []
    if (cohort_dir / "trio_sweep.tsv").exists():
        sweep_rows = list(csv.DictReader(open(cohort_dir / "trio_sweep.tsv"), delimiter="\t"))
    if (cohort_dir / "mendel_summary.tsv").exists():
        summary_rows = list(csv.DictReader(open(cohort_dir / "mendel_summary.tsv"), delimiter="\t"))

    # sex-chromosome karyotypes before the Mendelian stream: the de novo calls
    # an aneuploidy explains leave the guard, the tables and the events pages
    ped_sex = ({i.sample_id: {1: "M", 2: "F"}.get(i.sex) for i in pedigree.individuals.values()}
               if pedigree is not None else {})
    karyo = sex_karyotypes(run_dir, samples, ped_sex, jobs=jobs)
    aneu = {c: aneuploid_sex_chromosomes(k["karyotype"]) for c, k in karyo.items()}

    # mendel_report.tsv scales with trios x sites (11 GB on dataset_paper):
    # stream it, keeping only GQ-filtered de novo rows and per-family
    # violation rows (the latter only when family workspaces are written)
    denovo_by_family: dict[str, list[dict]] = defaultdict(list)
    viol_by_family: dict[str, list[dict]] = defaultdict(list)
    viol_counts: dict[str, int] = defaultdict(int)
    # per-family (site, child, inheritance) spill for the events pages —
    # scales with trios x carried sites, so it goes to disk, not memory
    inh_spill = _FamilySpill(run_dir / "families" / ".inherit_tmp") if family_events else None
    mendel_fields: list[str] = []
    if (cohort_dir / "mendel_report.tsv").exists():
        # de novo candidacy demands a PASS site: the rescue reservoir and
        # cohort-artifact sites otherwise flood the tables (dataset_paper:
        # ~490 "de novo"/child on all sites vs a median of 2 on PASS)
        pass_ids = {s["id"] for s in sites if s["filter"] == "PASS"}
        with open(cohort_dir / "mendel_report.tsv") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            mendel_fields = list(reader.fieldnames or [])
            for r in reader:
                svtype = r.get("svtype", "DEL")
                if svtype not in REPORT_TYPES:
                    continue
                if inh_spill is not None and r.get("inheritance"):
                    inh = r["inheritance"]
                    if inh.startswith("denovo") and \
                            r["contig"].removeprefix("chr") in aneu.get(r["child"], ()):
                        inh = f'karyotype_{karyo[r["child"]]["karyotype"]}'
                    inh_spill.add(r["family_id"],
                                  f'{r["site_id"]}\t{r["child"]}\t{inh}\t{r.get("dnq") or ""}')
                if svtype not in CNV_TYPES:
                    # inversions: their inheritance on the family pages only. The
                    # trio rules were set on copy-number events; dataset_paper gets
                    # 2,404 "confirmed" de novo inversions in 75 children, 1,446 in one
                    continue
                if r["violation"] == "1":
                    viol_counts[r["family_id"]] += 1
                    if make_family_workspaces:
                        viol_by_family[r["family_id"]].append(r)
                if (
                    r["inheritance"] == "denovo"
                    and r["site_id"] in pass_ids
                    # the mother's GQ is empty on chrY outside the PARs (no genotype there)
                    and min(int(r[k]) for k in ("child_gq", "father_gq", "mother_gq") if r[k])
                    >= min_denovo_gq
                ):
                    denovo_by_family[r["family_id"]].append(r)

    karyo_dn = drop_karyotype_denovo(denovo_by_family, karyo)
    if karyo_dn:
        logger.info(
            "de novo: candidats d'une aneuploïdie des chromosomes sexuels retirés: %s",
            ", ".join(f"{c} ({k}, {n})" for c, (k, n) in sorted(karyo_dn.items())),
        )

    dn_families = denovo_family_counts(denovo_by_family)
    # ---- de novo per-child guard: technical outliers leave the family tables
    dn_counts = denovo_counts(denovo_by_family)
    dn_cut = denovo_cutoff(dn_counts, max_denovo_per_child)
    dn_outliers = {c: n for c, n in dn_counts.items() if n > dn_cut}
    if dn_outliers:
        logger.warning(
            "garde-fou de novo: %d enfant(s) au-dessus de %.0f candidats exclu(s): %s",
            len(dn_outliers), dn_cut,
            ", ".join(f"{c} ({n})" for c, n in sorted(dn_outliers.items())),
        )

    # ---- per-sample stats (vectorized over the genotype matrices), on the
    # copy-number sites they were calibrated on
    cnv_rows = np.array([s["svtype"] in CNV_TYPES for s in sites], dtype=bool)
    other_rows = np.flatnonzero(~cnv_rows)
    genotyped_per_sample = (nalt_m >= 0).sum(axis=0) - (nalt_m[other_rows] >= 0).sum(axis=0)
    carrier_per_sample = (nalt_m > 0).sum(axis=0) - (nalt_m[other_rows] > 0).sum(axis=0)
    masked_gq = np.ma.masked_array(gq_m, mask=(nalt_m < 0) | ~cnv_rows[:, None])
    median_gq_per_sample = np.ma.median(masked_gq, axis=0).filled(0)
    # per-sample carrier-load guard: samples carrying far more PASS sites than
    # the cohort median are the ones whose children's de novo counts explode,
    # whatever the site-level filters do (see carrier_excess docstring). The
    # low-GQ fraction is kept as a reported column — informative about the
    # callset as a whole — but it does not discriminate between samples.
    pass_mask = np.array([site["filter"] == "PASS" for site in sites], dtype=bool) & cnv_rows
    n_pass_carrier, low_gq_carrier_frac = pass_carrier_stats(nalt_m, gq_m, pass_mask)
    excess = carrier_excess(n_pass_carrier)
    sample_stats = {
        s: {
            "genotyped": int(genotyped_per_sample[i]),
            "carrier": int(carrier_per_sample[i]),
            "median_gq": float(median_gq_per_sample[i]),
            "low_gq_carrier_frac": (
                float(low_gq_carrier_frac[i]) if not np.isnan(low_gq_carrier_frac[i]) else None
            ),
            "carrier_excess": float(excess[i]) if not np.isnan(excess[i]) else None,
        }
        for i, s in enumerate(samples)
    }
    # Calibrated on dataset_paper (2670 samples). PASS-carrier load is wildly
    # dispersed — median 1.00 by construction, p90 4.4x, p95 6.4x, p99 9.6x,
    # max 23.5x — so a "slightly above median" threshold is meaningless here:
    #   1.3x -> 1037 flagged (38.8%), 3x -> 409 (15.3%),
    #   5x   ->  212 flagged  (7.9%), 8x ->  57  (2.1%)
    # 5x keeps 18 of the 20 worst de novo offenders while flagging under 8%
    # of the cohort (outliers' median load 1.41x vs 0.91x for the rest).
    # A cohort-relative criterion needs a real cohort behind the median: on a
    # handful of related samples everyone carries the same sites, so the
    # guard stays silent below CARRIER_EXCESS_MIN_SAMPLES.
    CARRIER_EXCESS_WARN = 5.0
    CARRIER_EXCESS_MIN_SAMPLES = 20
    overloaded = {}
    if len(samples) >= CARRIER_EXCESS_MIN_SAMPLES:
        overloaded = {
            s: v["carrier_excess"] for s, v in sample_stats.items()
            if v["carrier_excess"] is not None and v["carrier_excess"] >= CARRIER_EXCESS_WARN
        }
    if overloaded:
        logger.warning(
            "garde-fou charge de porteurs: %d échantillon(s) à >= %.1fx la médiane cohorte "
            "(%d sites PASS portés): %s",
            len(overloaded), CARRIER_EXCESS_WARN, int(np.median(n_pass_carrier)),
            ", ".join(
                f"{s} ({v:.2f}x)"
                for s, v in sorted(overloaded.items(), key=lambda kv: -kv[1])[:25]
            ),
        )

    # ---- family workspaces
    # ---- per-sample wave QC (evidence-store meta, absent on old stores)
    wave_scores: dict[str, float | None] = {}
    clip_rates: dict[str, float | None] = {}   # junction density (qc.clip_rate)
    wave_by_contig: dict[str, dict] = {}
    wave_warn: dict[str, float] = {}   # per store: on which depth its score is read
    pons: Counter = Counter()
    for s in samples:
        store_path = run_dir / "samples" / s / f"{s}.evidence.zarr"
        wave_scores[s] = None
        clip_rates[s] = None
        if store_path.exists():
            try:
                from ..extract.store import EvidenceStore
                from ..qc import store_clip_rate, wave_qc

                store = EvidenceStore(store_path)
                meta = store.meta
                if meta.get("pon"):
                    pons[meta["pon"]] += 1
                wave_scores[s], wave_by_contig[s], wave_warn[s] = wave_qc(meta)
                clip_rates[s] = store_clip_rate(store)
            except Exception:  # report survives a broken/foreign store
                pass
    n_wavy = sum(1 for s, v in wave_scores.items()
                 if v is not None and v >= wave_warn.get(s, WAVE_WARN))
    wave_warn_text = " ou ".join(f"{v:g}" for v in sorted(set(wave_warn.values()) or {WAVE_WARN}))
    n_dense = sum(1 for v in clip_rates.values() if v is not None and v >= CLIP_RATE_WARN)
    family_sections = []
    if pedigree is not None:
        fam_of = {i.sample_id: i.family_id for i in pedigree.individuals.values()}
        families = defaultdict(list)
        for s in samples:
            families[fam_of.get(s, "sans_famille")].append(s)

        # de novo table: each child's sites take its own bounds (own_span)
        site_idx = _site_index(sites)
        _own_cache: dict[str, dict] = {}
        dn_depth = _DepthCache(run_dir)

        def _own_idx_of(child: str) -> dict:
            if child not in _own_cache:
                raw = own_call_index(run_dir, [child])
                _own_cache[child] = {
                    k: [(op, oe, ok, who,
                         _cohort_site_pass(site_idx, k[0], op, oe, k[1]) if ok else None)
                        for op, oe, ok, who in v]
                    for k, v in raw.items()
                }
            return _own_cache[child]

        for fid in sorted(families):
            members = families[fid]
            _own_cache.clear()  # a child belongs to one family: keep one family's calls
            fam_dir = run_dir / "families" / fid
            fam_viol = viol_by_family.get(fid, [])
            n_viol = viol_counts.get(fid, 0)
            denovo_all = denovo_by_family.get(fid, [])
            denovo = [r for r in denovo_all if r["child"] not in dn_outliers]
            fam_outliers = sorted(
                {r["child"] for r in denovo_all} & set(dn_outliers)
            )
            fam_karyo = sorted(m for m in members if m in karyo_dn)
            if make_family_workspaces:
                fam_dir.mkdir(parents=True, exist_ok=True)
                # family-subset VCF: sites where >=1 member carries
                with pysam.VariantFile(str(vcf_path)) as vin:
                    vin.subset_samples(members)
                    with pysam.VariantFile(
                        str(fam_dir / f"{fid}.vcf.gz"), "wz", header=vin.header
                    ) as vout:
                        for rec in vin:
                            if any(
                                rec.samples[m].get("GT") and 1 in (rec.samples[m]["GT"] or ())
                                for m in members
                            ):
                                vout.write(rec)
                pysam.tabix_index(str(fam_dir / f"{fid}.vcf.gz"), preset="vcf", force=True)
                if (fam_viol or denovo) and mendel_fields:
                    with open(fam_dir / "mendel.tsv", "w", newline="") as fh:
                        writer = csv.DictWriter(fh, fieldnames=mendel_fields, delimiter="\t")
                        writer.writeheader()
                        writer.writerows(fam_viol + denovo)

            def _num_max(vals):
                nums = [float(v) for v in vals if v not in ("", None, ".")]
                return f"{max(nums):g}" if nums else ""

            dn_rows = []
            dn_depth.clear()
            for ev in collapse_denovo(denovo, _own_idx_of, site_idx):
                span = refine_bounds(dn_depth, ev["contig"], ev["pos"], ev["end"], ev["svtype"],
                                     [ev["child"]], [m for m in members if m != ev["child"]])
                if span is not None:
                    ev["pos"], ev["end"] = span
                ids = [r["site_id"] for r in ev["sites"]]
                size = ev["end"] - ev["pos"] + 1
                dn_rows.append([
                    ids[0] + (f" (+{len(ids) - 1} sites)" if len(ids) > 1 else ""),
                    f'{ev["contig"]}:{ev["pos"]}-{ev["end"]}', ev["svtype"], size,
                    _genes(ev["contig"], ev["pos"] - 1, ev["end"]),
                    _impact(ev["contig"], ev["pos"] - 1, ev["end"], ev["svtype"])[1],
                    ev["child"], child_quality(ev["child"], wave_scores, low_quality_prefixes,
                                               overloaded, wave_warn) or "—",
                    _num_max(r["child_gq"] for r in ev["sites"]),
                    _num_max(r["dnq"] for r in ev["sites"]),
                    ", ".join(denovo_alerts(size, max(dn_families.get(i, 0) for i in ids))) or "—",
                ])
            # the child's genome quality first: calls on a wavy or an old genome
            # are less often real (IGV review of sub-threshold rows, 2026-10-13:
            # true 1/10 to 1/13 against 15/28 elsewhere), whatever their impact
            dn_rows.sort(key=lambda row: (row[7] != "—", -_impact_points(row[5])))
            family_sections.append(f"""
<details><summary>Famille {html.escape(fid)} — {len(members)} membres,
{len(dn_rows)} de novo (PASS, GQ≥{min_denovo_gq}; {len(denovo)} sites), {n_viol} violations</summary>
<p>Membres : {", ".join(map(html.escape, members))} —
workspace : <code>families/{html.escape(fid)}/</code>{_events_link(fid, len(members)) if family_events else ""}</p>
{f'<p class=warn>⚠ {", ".join(map(html.escape, fam_outliers))} : plus de {dn_cut:.0f} candidats de novo ({DENOVO_REL:g}× la médiane de la cohorte) — profil technique atypique, candidats exclus du tableau.</p>' if fam_outliers else ""}
{"".join(f'<p class=warn>⚠ {html.escape(m)} : caryotype {html.escape(karyo_dn[m][0])} — {karyo_dn[m][1]} candidats de novo sur le chromosome surnuméraire ou manquant retirés (voir « Chromosomes sexuels »).</p>' for m in fam_karyo)}
{_table(["site", "locus", "type", "taille", "gènes", "impact", "enfant", "qualité enfant", "GQ", "DNQ", "alerte"], dn_rows, limit=20)
 if dn_rows else "<p>Aucun candidat de novo au seuil.</p>"}
</details>""")

    sample_qc = sample_qc_flags(overloaded, dn_outliers)
    # ---- mosaic segments (`svengers mosaic --run-dir`), when present
    from ..mosaic import read_tsv as _read_mosaic

    mosaic_by_sample: dict[str, list[dict]] = {}
    for s in samples:
        tsv = (Path(mosaic_dir) / f"{s}.mosaic.tsv" if mosaic_dir
               else run_dir / "samples" / s / f"{s}.mosaic.tsv")
        if tsv.exists():
            try:
                mosaic_by_sample[s] = _read_mosaic(tsv)
            except (OSError, ValueError, KeyError):
                pass
    # segments are window-aligned: the last 1 kb bin of a contig runs past its
    # end (chr22 50,819,000 for 50,818,468) — bound them to the real length
    with pysam.VariantFile(str(vcf_path)) as _hdr_vcf:
        _clen = {c.name: c.length for c in _hdr_vcf.header.contigs.values()}
    for segs in mosaic_by_sample.values():
        for g in segs:
            if _clen.get(g["contig"]):
                g["end"] = min(g["end"], _clen[g["contig"]])
    mosaic_rows = sorted(
        ([s, g["contig"], f'{g["start"] / 1e6:.1f}-{g["end"] / 1e6:.1f}', g["svtype"],
          f'{g["cn"]:.2f}', f'{round(100 * g["fraction"])} %',
          f'{g["baf_dev"]:.3f} / {g["baf_expected"]:.3f}']
         for s, segs in mosaic_by_sample.items() for g in segs if g["mosaic"]),
        key=lambda r: (r[0], r[1]),
    )
    n_mosaic_samples = len({r[0] for r in mosaic_rows})
    # ---- terminal losses and their mechanism (`svengers bnd --run-dir`), when present
    terminal_by_sample, terminal_section = _terminal_losses(run_dir, samples, pedigree, _clen,
                                                            bnd_dir)
    if mosaic_rows:
        mosaic_section = (
            "<p>Segments ≥ 3 Mb dont le nombre de copies est fractionnaire (perte CN = 2 − f, "
            "gain CN = 2 + f, f = fraction de cellules), confirmés par le déséquilibre allélique "
            "(|BAF − 0,5| observé au-delà du bruit / attendu pour f). Un clone présent dans une "
            "partie des cellules n'est pas constitutionnel : artefact de culture (lignée "
            "lymphoblastoïde) ou processus clonal dans le prélèvement — à vérifier avant toute "
            "interprétation de ses CNV.</p>"
            + _table(["échantillon", "chr", "Mb", "type", "CN", "fraction", "BAF obs. / att."],
                     mosaic_rows)
        )
    elif mosaic_by_sample:
        mosaic_section = "<p>Aucun segment mosaïque.</p>"
    else:
        mosaic_section = "<p>Scan non lancé (<code>svengers mosaic --run-dir</code>).</p>"
    # whole-copy segments of the same scan: aneuploidies and large constitutional
    # gains/losses, which the integer HMM calls in pieces the filter may reject
    # (a trisomy 21 and a trisomy 13 were nowhere in the reports, 2026-10-15)
    constit_rows = sorted(
        ([s, g["contig"], f'{g["start"] / 1e6:.1f}-{g["end"] / 1e6:.1f}', g["svtype"],
          f'{g["cn"]:.2f}', f'{g["baf_dev"]:.3f} / {g["baf_expected"]:.3f}']
         for s, segs in mosaic_by_sample.items() for g in segs if not g["mosaic"]),
        key=lambda r: (r[0], r[1]),
    )
    if constit_rows:
        mosaic_section += (
            "<h3>Anomalies chromosomiques constitutionnelles</h3>"
            "<p>Segments ≥ 3 Mb à un nombre de copies entier (aneuploïdie, gain ou perte "
            "d'un bras ou d'une grande région), confirmés par le déséquilibre allélique "
            "(|BAF − 0,5| observé au-delà du bruit / attendu). Autosomes seulement. Constat "
            "technique à confirmer par une méthode clinique (caryotype, ACPA).</p>"
            + _table(["échantillon", "chr", "Mb", "type", "CN", "BAF obs. / att."], constit_rows)
        )
    # sex chromosomes: the mosaic scan is autosomal, and the caller's own sex
    # inference sets the X/Y baseline — an extra or missing X otherwise shows,
    # at best, as fragmented gains (an XXX genome of dataset_paper)
    if karyo:
        kc = Counter(k["karyotype"] for k in karyo.values())
        kar_rows = sorted(
            [s_, {"M": "masculin", "F": "féminin"}.get(ped_sex.get(s_) or "", "—"),
             f'{k["x_cn"]:.2f}', "—" if k["y_cn"] is None else f'{k["y_cn"]:.2f}',
             "—" if k["x_het"] is None else f'{k["x_het"]:.2f}',
             "—" if k["x_baf"] is None else f'{k["x_baf"]:.3f}', k["karyotype"], k["note"] or "—"]
            for s_, k in karyo.items() if is_anomaly(k)
        )
        for s_, k in karyo.items():
            if is_anomaly(k):
                sample_qc.setdefault(s_, []).append(
                    k["karyotype"] if not k["note"] else f'{k["karyotype"]} ({k["note"]})')
        mosaic_section += (
            "<h3>Chromosomes sexuels</h3>"
            f"<p>{len(karyo)} génomes : " + ", ".join(f"{n} {k}" for k, n in kc.most_common())
            + ". Nombre de copies de chrX et chrY sur la profondeur brute (bins où le panel de "
            "normaux distingue les sexes : régions pseudo-autosomiques et répétitions X/Y "
            "exclues), hétérozygotie de chrX rapportée aux autosomes (un seul X : ~0 ; deux : "
            "~1), |BAF − 0,5| des sites hétérozygotes de chrX (XX ~0,06 ; XXX ~0,17). "
            "Signalés : caryotype autre que XX/XY, niveau intermédiaire (mosaïque, perte "
            "partielle du Y), un seul X hétérozygote (contamination ?), sexe du pedigree "
            "discordant ; « ? » quand un niveau anormal de X ou Y coïncide avec un fort biais "
            "GC du génome (autosomes riches en GC loin au-dessus des pauvres). Constat technique à confirmer par une méthode clinique.</p>"
            + (_table(["échantillon", "sexe pedigree", "CN chrX", "CN chrY", "hétéroz. X",
                       "BAF X", "caryotype", "remarque"], kar_rows)
               if kar_rows else "<p>Aucune anomalie.</p>")
        )

    # ---- family events pages: one sweep of the matrices, never a per-family
    # rescan of the cohort VCF (the 36 h trap on 1207-family cohorts)
    if family_events and pedigree is not None and inh_spill is not None:
        inh_spill.flush()
        sub_cands = (subthreshold_candidates(run_dir, samples, jobs=jobs, ploidy=ploidy)
                     if subthreshold else None)
        if sub_cands is not None:
            logger.info("events: %d appels sous le seuil candidats (%d échantillons)",
                        len(sub_cands), len(sub_cands.samples))
        col = {s_: i for i, s_ in enumerate(samples)}
        sample_info = {
            s_: {
                "wave_score": wave_scores.get(s_),
                "clip_rate": clip_rates.get(s_),
                "pass_sites_carried": int(n_pass_carrier[col[s_]]),
                "carrier_excess": sample_stats[s_]["carrier_excess"],
                "denovo_candidates": dn_counts.get(s_),
                "karyotype": (karyo.get(s_) or {}).get("karyotype"),
                "flags": [code for code, hit in (
                    ("carrier_load", s_ in overloaded), ("denovo_outlier", s_ in dn_outliers),
                    ("karyotype", s_ in karyo and is_anomaly(karyo[s_])),
                ) if hit],
            }
            for s_ in samples
        }
        export_meta = {"cohort": cohort_name, "model_version": _model_version(run_dir, samples),
                       "min_carrier_gq": min_carrier_gq, "events_pass_only": events_pass_only,
                       "export_nonpass_max_carrier_frac":
                           export_nonpass_max_cf if events_pass_only else None,
                       "clingen": [Path(p).name for p in (clingen_genes, clingen_regions) if p],
                       "pon": pons.most_common(1)[0][0] if pons else None}
        n_pages = _write_all_family_events(
            run_dir, dict(families), samples, sites, nalt_m, gq_m, cn_m,
            _genes, _impact, inh_spill, pass_only=events_pass_only,
            segdup_iv=segdup_iv, lcr_iv=lcr_iv, collapse=collapse_family_events,
            min_carrier_gq=min_carrier_gq, sample_qc=sample_qc,
            wave_scores=wave_scores, wave_by_contig=wave_by_contig, wave_warn=wave_warn,
            mosaic_by_sample=mosaic_by_sample, terminal_by_sample=terminal_by_sample,
            subthreshold=sub_cands,
            denovo_families=dn_families, low_quality_prefixes=tuple(low_quality_prefixes),
            jobs=jobs, gene_lists_fn=_gene_lists, sample_info=sample_info,
            export_meta=export_meta, export_nonpass_max_cf=export_nonpass_max_cf,
            ploidy=ploidy,
        )
        inh_spill.cleanup()
        logger.info("events: %d pages familles écrites", n_pages)


    # ---- HTML assembly
    svc = Counter(s["svtype"] for s in passing)
    sample_rows = sorted(
        (
            [s, st["genotyped"], st["carrier"],
             round(st["median_gq"], 1),
             ("—" if st["low_gq_carrier_frac"] is None else f"{st['low_gq_carrier_frac']:.2f}"),
             ("—" if st["carrier_excess"] is None else
              f"{st['carrier_excess']:.2f} ⚠" if s in overloaded
              else f"{st['carrier_excess']:.2f}"),
             ("—" if wave_scores[s] is None else
              f"{wave_scores[s]:.3f} ⚠" if wave_scores[s] >= wave_warn.get(s, WAVE_WARN)
              else f"{wave_scores[s]:.3f}"),
             ("—" if clip_rates.get(s) is None else
              f"{clip_rates[s]:.0f} ⚠" if clip_rates[s] >= CLIP_RATE_WARN
              else f"{clip_rates[s]:.0f}")]
            for s, st in sample_stats.items()
        ),
        key=lambda r: r[0],
    )
    def _carrier_ids(site: dict, cap: int = 6) -> str:
        ids = sorted(samples[i] for i in np.flatnonzero(nalt_m[site["idx"]] > 0))
        out = ", ".join(ids[:cap])
        if len(ids) > cap:
            out += f" (+{len(ids) - cap})"
        return out

    def _rare_rows(svtype: str) -> list[list]:
        rows = []
        for s in rare:
            if s["svtype"] != svtype:
                continue
            score, label = _impact(s["contig"], s["start"], s["end"], s["svtype"])
            rows.append((score, [
                s["id"], f'{s["contig"]}:{s["start"] + 1}-{s["end"]}', s["size"],
                _genes(s["contig"], s["start"], s["end"]), label,
                f'{s["af"]:.4f}', _carrier_ids(s),
            ]))
        # triage: NDD/exonique d'abord, puis porteurs rares, puis taille
        rows.sort(key=lambda t: (-t[0], -t[1][2]))
        return [r for _score, r in rows]
    sweep_table = _table(
        ["seuil GQ", "génotypés", "violations", "MVR", "transmission", "de novo"],
        [[r["threshold"], r["n_genotyped"], r["n_violation"], r["mvr"],
          r["transmission"], r["n_denovo"]] for r in sweep_rows],
    ) if sweep_rows else "<p class=warn>Pas de trios / sweep indisponible.</p>"

    page = f"""<!DOCTYPE html><html lang="fr"><head><meta charset="utf-8">
<title>SVengers — {html.escape(cohort_name)}</title><style>{_CSS}</style></head><body>
<h1>Rapport de cohorte SVengers — {html.escape(cohort_name)}</h1>
<p>Généré le {time.strftime("%Y-%m-%d %H:%M")} par svengers {__version__} —
répertoire : <code>{html.escape(str(run_dir))}</code></p>

<div>
<span class=kpi><b>{len(samples)}</b>échantillons</span>
<span class=kpi><b>{len(sites)}</b>sites</span>
<span class=kpi><b>{len(passing)}</b>PASS</span>
<span class=kpi><b>{svc.get("DEL", 0)}</b>DEL</span>
<span class=kpi><b>{svc.get("DUP", 0)}</b>DUP</span>
<span class=kpi><b>{svc.get("INV", 0)}</b>INV</span>
<span class=kpi><b>{n_artifact}</b>artefacts cohorte</span>
<span class=kpi><b>{len(rare)}</b>sites rares (≤2 porteurs)</span>
<span class=kpi><b>{n_wavy}</b>échantillons wavy (score ≥ {wave_warn_text})</span>
<span class=kpi><b>{n_dense}</b>échantillons denses en jonctions (≥ {CLIP_RATE_WARN:.0f} clips/Mb/x)</span>
<span class=kpi><b>{n_mosaic_samples if mosaic_by_sample else "—"}</b>échantillons avec mosaïque chromosomique</span>
<span class=kpi><b>{len(overloaded)}</b>échantillons surchargés (≥{CARRIER_EXCESS_WARN}x la médiane de porteurs PASS)</span>
<span class=kpi><b>{len(dn_outliers)}</b>enfants outliers de novo (&gt;{dn_cut:.0f})</span>
</div>

<h2>Spectres (sites PASS)</h2>
{_img(_spectra_figures(sites))}

<h2>Qualité — trios</h2>
{_img(_sweep_figure(sweep_rows)) if sweep_rows else ""}
{sweep_table}
{_table(["famille", "enfant", "génotypés", "porteur", "de novo", "violations", "MVR", "transmission"],
        [[r["family_id"], r["child"], r["n_genotyped"], r["n_child_carrier"],
          r["n_denovo"], r["n_violation"], r["violation_rate"], r["transmission_rate"]]
         for r in summary_rows]) if summary_rows else ""}

<h2>Familles</h2>
<p>Dans chaque famille, les de novo d'un enfant au génome de bonne qualité viennent en
tête, puis ceux d'un génome ondulé (wavy), ancien ou surchargé en porteurs (colonne
« qualité enfant » : moins souvent confirmés à l'IGV) ; à qualité égale, tri par impact.</p>
{"".join(family_sections) if family_sections else "<p>Pedigree non fourni.</p>"}

<h2>Sites rares (≤ 2 porteurs)</h2>
<p>Impact : points de contenu génique d'après la grille ACMG/ClinGen des CNV
(Riggs et al. 2020, sections 1-3) : carte de dosage ClinGen (régions et gènes)
quand elle est fournie, GeneTrek pour les gènes que ClinGen n'a pas notés — ce
n'est pas une classification ACMG (hérédité et phénotype non comptés).
Régions ClinGen de score 3 (HI pour une DEL, TS pour une DUP) : couverte à
≥ 90 % +1,00, à ≥ 20 % +0,45 (chevauchement partiel, gardé visible : les appels
s'arrêtent souvent dans les répétitions qui bornent les régions récurrentes) ;
entièrement dans une région « sensibilité au dosage peu probable » (score 40)
−1,00 (bénin). DEL : gène ClinGen HI 3, ou à défaut gène NDD établi à
transmission dominante, délété en entier +1,00, atteinte exonique +0,90 ; mode
inconnu +0,45 ; récessif seul +0,15 ; gène NDD candidat +0,30 (+0,45 si
contraint) ; gène contraint seul (s_het ≥ 0,1 ou LOEUF &lt; 0,35) +0,15 ;
≥ 25 / ≥ 35 gènes codants +0,45 / +0,90. DUP : gène ClinGen TS 3 dupliqué en
entier +1,00 ; duplication intragénique d'un gène NDD dominant ou HI 3 +0,45
(perte de fonction possible), duplication complète d'un gène NDD dominant de
TS non établie +0,15 ; ≥ 35 / ≥ 50 gènes codants +0,45 / +0,90. Aucun gène
codant −0,60. INV : sans changement de dosage, seuls comptent les gènes codants
qu'un point de cassure coupe, notés comme une duplication intragénique (+0,45
gène NDD dominant ou HI 3, +0,15 autre gène noté) ; aucun gène coupé −0,60.
Niveaux : élevé ≥ 0,90, modéré ≥ 0,45, bénin −1,00. Tri par impact puis taille.</p>
<h3>DEL ({sum(1 for s in rare if s["svtype"] == "DEL")})</h3>
{_table(["site", "locus", "taille", "gènes", "impact", "AF", "porteurs"], _rare_rows("DEL"), limit=40)}
<h3>DUP ({sum(1 for s in rare if s["svtype"] == "DUP")})</h3>
{_table(["site", "locus", "taille", "gènes", "impact", "AF", "porteurs"], _rare_rows("DUP"), limit=40)}
<h3>INV ({sum(1 for s in rare if s["svtype"] == "INV")})</h3>
{_table(["site", "locus", "taille", "gènes", "impact", "AF", "porteurs"], _rare_rows("INV"), limit=40)}

<h2>Mosaïques chromosomiques</h2>
{mosaic_section}

<h2>Pertes terminales</h2>
{terminal_section}

<h2>Échantillons</h2>
<p>Le score de wave mesure les oscillations mégabase de couverture survivant à la
correction GC (artefact de librairie) ; au-delà de {wave_warn_text}, les calls depth-only
de l'échantillon sont à considérer avec prudence. Avec un panel portant une base de
waves, le score est celui de la profondeur corrigée (seuil {WAVE_WARN_CORRECTED:g}) ; sinon celui de
la profondeur avant tout panel (seuil {WAVE_WARN}).</p>
{_table(["échantillon", "génotypés", "porteur", "GQ médian", "% porteurs GQ<20", "charge porteurs", "wave", "clips/Mb/x"], sample_rows)}

</body></html>"""

    out_html.write_text(page)
    logger.info(
        "rapport: %s (%d familles, %d sites rares)",
        out_html, len(family_sections), len(rare),
    )
    return out_html
