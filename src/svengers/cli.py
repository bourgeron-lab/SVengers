"""SVengers command-line interface."""

from __future__ import annotations

import logging
import shlex
import sys
from pathlib import Path
from typing import Optional

import typer

from . import __version__
from .config import load_config
from .legacy import existing_raw_calls

app = typer.Typer(
    name="svengers",
    help="SVengers: multi-evidence germline CNV caller (DEL/DUP) with calibrated filtering.",
    no_args_is_help=True,
    pretty_exceptions_show_locals=False,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    datefmt="%H:%M:%S",
)


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"svengers {__version__}")
        raise typer.Exit()


@app.callback()
def main(
    version: Optional[bool] = typer.Option(
        None, "--version", callback=_version_callback, is_eager=True
    ),
) -> None:
    pass


@app.command()
def call(
    sample: str = typer.Option(..., help="Sample identifier (matches the CRAM read group)"),
    out_dir: Path = typer.Option(..., help="Output directory (VCF + evidence store)"),
    fasta: Optional[Path] = typer.Option(None, help="Reference FASTA (with .fai)"),
    resources: Path = typer.Option(
        Path("svengers_resources"), help="Writable directory for cached reference tracks"
    ),
    cram: Optional[Path] = typer.Option(None, help="Input CRAM (self-contained path)"),
    depth_bedgraph: Optional[Path] = typer.Option(
        None, help="Precomputed dense depth bedgraph (fast path)"
    ),
    depth_allmq_bedgraph: Optional[Path] = typer.Option(
        None, help="Precomputed all-MAPQ depth bedgraph (mosdepth -Q 0, the bins of "
        "--depth-bedgraph: <ID>.by1000.q0.bedgraph.gz) for the store's depth_allmq; "
        "without it the CRAM scan counts all-MAPQ read starts per bin"
    ),
    vaf_bedgraph: Optional[Path] = typer.Option(
        None, help="Precomputed per-site VAF bedgraph (fast path BAF)"
    ),
    snv_vcf: Optional[Path] = typer.Option(None, help="Single-sample SNV VCF for BAF"),
    pon: Optional[Path] = typer.Option(
        None, help="Panel-of-normals (.zarr) for residual depth normalization"
    ),
    exclude_bed: Optional[Path] = typer.Option(None, help="Exclusion regions BED"),
    contig: Optional[list[str]] = typer.Option(
        None, "--contig", help="Restrict to contig(s), repeatable (smoke tests)"
    ),
    config_file: Optional[Path] = typer.Option(None, "--config", help="TOML configuration"),
    evidence_store: Optional[Path] = typer.Option(
        None, help="Re-call from an existing evidence store: its junction evidence replaces "
        "the CRAM scan (needs --depth-bedgraph; write to another --out-dir)"
    ),
    threads: Optional[int] = typer.Option(
        None, help="Worker processes for the CRAM scan and the hidden-split realignment "
        "(default: 8, at most the CPUs allowed to this process)"
    ),
    scan_engine: Optional[str] = typer.Option(
        None, help="Per-read loop of the CRAM scan: cython (compiled, the default) or "
        "python (the reference implementation, slower); same evidence. Overrides "
        "[extract] scan_engine"
    ),
) -> None:
    """Single-sample CNV calling: evidence extraction + segmentation -> VCF + evidence store."""
    from .call import run_call
    from .config import SCAN_ENGINES

    overrides: dict = {"reference": {}, "extract": {}}
    if fasta:
        overrides["reference"]["fasta"] = str(fasta)
    if exclude_bed:
        overrides["reference"]["exclude_bed"] = str(exclude_bed)
    if scan_engine is not None:
        if scan_engine not in SCAN_ENGINES:
            raise typer.BadParameter(
                f"must be one of {', '.join(SCAN_ENGINES)}", param_hint="--scan-engine"
            )
        overrides["extract"]["scan_engine"] = scan_engine
    config = load_config(config_file, **overrides)

    vcf, store = run_call(
        sample=sample,
        out_dir=out_dir,
        config=config,
        resources_dir=resources,
        cram=str(cram) if cram else None,
        depth_bedgraph=str(depth_bedgraph) if depth_bedgraph else None,
        vaf_bedgraph=str(vaf_bedgraph) if vaf_bedgraph else None,
        snv_vcf=str(snv_vcf) if snv_vcf else None,
        pon_path=str(pon) if pon else None,
        only_contigs=contig if contig else None,
        threads=threads,
        command=shlex.join(sys.argv),
        evidence_store=str(evidence_store) if evidence_store else None,
        depth_allmq_bedgraph=str(depth_allmq_bedgraph) if depth_allmq_bedgraph else None,
    )
    typer.echo(f"VCF:   {vcf}")
    typer.echo(f"Store: {store}")


@app.command()
def ped(
    pedigree: Path = typer.Argument(..., help="6-column pedigree TSV (header optional)"),
) -> None:
    """Parse and summarize a pedigree file (Mendelian annotation arrives with the cohort stage)."""
    from .ped import parse_ped

    p = parse_ped(pedigree)
    typer.echo(
        f"{len(p.individuals)} individuals, {len(p.families)} families, "
        f"{len(p.trios())} trios, {len(p.founders())} founders"
    )


manifest_app = typer.Typer(help="Cohort sample manifests")
app.add_typer(manifest_app, name="manifest")


@manifest_app.command("discover")
def manifest_discover(
    root: Path = typer.Argument(..., help="Samples root directory"),
    out: Path = typer.Option(..., help="Output manifest TSV"),
    layout: str = typer.Option("ghfc", help="Directory layout (currently: ghfc)"),
    pedigree: Optional[Path] = typer.Option(
        None, help="Restrict to samples of this pedigree"
    ),
) -> None:
    """Build a manifest by walking a known samples directory layout."""
    from .manifest import discover_ghfc
    from .ped import parse_ped

    if layout != "ghfc":
        raise typer.BadParameter(f"Unknown layout {layout!r}")
    ids = list(parse_ped(pedigree).individuals) if pedigree else None
    manifest = discover_ghfc(root, sample_ids=ids)
    manifest.write(out)
    typer.echo(f"{len(manifest.samples)} samples -> {out}")


@manifest_app.command("validate")
def manifest_validate(manifest: Path = typer.Argument(...)) -> None:
    """Check that every CRAM and index in a manifest exists."""
    from .manifest import Manifest

    problems = Manifest.read(manifest).validate()
    for problem in problems:
        typer.echo(problem, err=True)
    if problems:
        raise typer.Exit(code=1)
    typer.echo("OK")


def _not_yet(name: str) -> None:
    typer.echo(f"`svengers {name}` is not implemented yet in this development snapshot.", err=True)
    raise typer.Exit(code=2)


@app.command()
def filter(
    vcf: Path = typer.Argument(..., help="Single-sample SVengers VCF"),
    store: Path = typer.Option(..., help="Matching evidence store (.zarr)"),
    out: Path = typer.Option(..., help="Output filtered VCF (.vcf.gz)"),
    segdup_bed: Optional[Path] = typer.Option(None, help="Segmental duplications BED"),
    lcr_bed: Optional[Path] = typer.Option(None, help="LCR/self-chain BED"),
    exclude_bed: Optional[Path] = typer.Option(None, help="Exclusion regions BED"),
    popcov_bw: Optional[Path] = typer.Option(None, help="Population coverage stdev bigWig"),
    model_dir: Optional[Path] = typer.Option(
        None, help="Trained filter model directory (enables SQ scoring)"
    ),
    features_out: Optional[Path] = typer.Option(
        None, help="Also export the per-call feature matrix (TSV)"
    ),
    artifact_bed: Optional[Path] = typer.Option(
        None, help="Recurrent-artifact BED (from `svengers pon artifacts`)"
    ),
    config_file: Optional[Path] = typer.Option(None, "--config", help="TOML configuration"),
) -> None:
    """Tiered false-positive filtering (hard filters + calibrated SQ score)."""
    from .filter.pipeline import run_filter

    overrides: dict = {"reference": {}}
    if segdup_bed:
        overrides["reference"]["segdup_bed"] = str(segdup_bed)
    if lcr_bed:
        overrides["reference"]["lcr_bed"] = str(lcr_bed)
    if exclude_bed:
        overrides["reference"]["exclude_bed"] = str(exclude_bed)
    if popcov_bw:
        overrides["reference"]["pop_cov_stdev_bw"] = str(popcov_bw)
    config = load_config(config_file, **overrides)
    counts = run_filter(
        existing_raw_calls(vcf), store, out, config,
        model_dir=model_dir, features_out=features_out, artifact_bed=artifact_bed,
    )
    typer.echo(
        f"{counts['total']} calls: {counts['pass']} PASS, "
        f"{counts['hard_filtered']} hard-filtered, {counts['low_sq']} LowSQ -> {out}"
    )


@app.command()
def tensors(
    vcf: Path = typer.Argument(..., help="Filtered single-sample VCF (from `svengers filter`)"),
    store: Path = typer.Option(..., help="Matching evidence store (.zarr)"),
    out: Path = typer.Option(..., help="Output tensors (.npz)"),
    min_size: int = typer.Option(1000, help="Smallest call kept (bp)"),
    all_filters: bool = typer.Option(
        False, help="Keep hard-filtered calls too (default: PASS and LowSQ only)"
    ),
) -> None:
    """Per-call multi-channel tensors for the CNN second opinion, from the store."""
    from .filter.tensor import CHANNELS, L, run_tensors

    n = run_tensors(vcf, store, out, min_size=min_size,
                    filters=None if all_filters else ("PASS", "LowSQ"))
    typer.echo(f"{n} calls x {len(CHANNELS)} channels x {L} points -> {out}")


@app.command()
def merge(
    vcfs: list[Path] = typer.Argument(..., help="Filtered single-sample VCFs (or one @filelist)"),
    out: Path = typer.Option(..., help="Output sites-only VCF (.vcf.gz)"),
    fasta: Path = typer.Option(..., help="Reference FASTA (for the contig header)"),
    min_gq: int = typer.Option(0, help="Minimum GQ for a call to nominate a site"),
    include_filtered: bool = typer.Option(
        False, help="Also cluster non-PASS calls (default: PASS/LowPosterior only)"
    ),
    rescue_min_sq: float = typer.Option(
        1.0, help="LowSQ calls at or above this SQ join clusters as sub-threshold members (<0 disables)"
    ),
    rescue_min_samples: int = typer.Option(
        2, help="Distinct sub-threshold carriers required to rescue a site with no PASS member"
    ),
    rescue_total_sq: float = typer.Option(
        8.0, help="Summed best-SQ across carriers required to rescue such a site"
    ),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
) -> None:
    """Cross-sample clustering of filtered calls into cohort sites."""
    from .cohort.merge import run_merge
    from .parallel import resolve_jobs
    from .reference import read_fai

    paths: list[Path] = []
    for v in vcfs:
        if str(v).startswith("@"):
            paths.extend(Path(p) for p in Path(str(v)[1:]).read_text().split())
        else:
            paths.append(v)
    n = run_merge(
        paths, read_fai(fasta), out, min_gq=min_gq, pass_only=not include_filtered,
        rescue_min_sq=None if rescue_min_sq < 0 else rescue_min_sq,
        rescue_min_samples=rescue_min_samples, rescue_total_sq=rescue_total_sq,
        jobs=resolve_jobs(jobs), fasta=fasta,
    )
    from .cohort.merge import members_path

    typer.echo(f"{len(paths)} VCFs -> {n} sites -> {out} (members: {members_path(out)})")


@app.command()
def genotype(
    sites: Path = typer.Argument(..., help="Sites VCF from `svengers merge`"),
    store: Path = typer.Option(..., help="This sample's evidence store (.zarr)"),
    out: Path = typer.Option(
        ..., help="Output per-sample genotype table: <sample>.gt.npz (binary, one row per site "
        "in sites order) or, for debugging, a text table (*.tsv)"),
    config_file: Optional[Path] = typer.Option(None, "--config", help="TOML configuration"),
    members: Optional[Path] = typer.Option(
        None, help="sites.members.tsv.gz from `svengers merge`: at the sites this sample's own "
        "passing call nominated, a 0/0 forced by the prior becomes the best non-reference genotype",
    ),
    table_format: str = typer.Option(
        "auto", "--format",
        help="npz (binary), tsv (text, GENOTYPE_COLUMNS) or auto (tsv when --out ends in .tsv)",
    ),
) -> None:
    """Force-genotype cohort sites in ONE sample from its evidence store (no CRAM)."""
    from .cohort.genotyper import run_genotype

    n = run_genotype(sites, store, out, load_config(config_file), members=members,
                     fmt=table_format)
    typer.echo(f"{n} site genotypes -> {out}")


@app.command()
def mosaic(
    store: Optional[Path] = typer.Argument(None, help="One sample's evidence store (.zarr)"),
    out: Optional[Path] = typer.Option(None, help="Output TSV (with STORE)"),
    run_dir: Optional[Path] = typer.Option(
        None, "--run-dir",
        help="Scan every samples/<S>/<S>.evidence.zarr of a run, writing <S>.mosaic.tsv beside it",
    ),
) -> None:
    """Chromosomal-scale mosaic CNVs (fractional copy number confirmed by BAF), from the store."""
    from .extract.store import EvidenceStore
    from .mosaic import scan_store, write_tsv

    if run_dir is not None:
        n_samples = n_calls = n_carriers = 0
        for d in sorted((run_dir / "samples").iterdir()):
            path = d / f"{d.name}.evidence.zarr"
            if not path.exists():
                continue
            try:
                calls = scan_store(EvidenceStore(path))
            except Exception as exc:  # one unreadable store must not stop the batch
                typer.echo(f"{d.name}: skipped ({exc})", err=True)
                continue
            write_tsv(calls, d / f"{d.name}.mosaic.tsv")
            n_samples += 1
            n_calls += len(calls)
            n_carriers += any(c.mosaic for c in calls)
        typer.echo(f"{n_samples} samples scanned, {n_calls} segments, "
                   f"{n_carriers} samples with a mosaic segment")
        return
    if store is None or out is None:
        raise typer.BadParameter("give STORE and --out, or --run-dir")
    calls = scan_store(EvidenceStore(store))
    write_tsv(calls, out)
    typer.echo(f"{len(calls)} segments ({sum(c.mosaic for c in calls)} mosaic) -> {out}")


@app.command()
def bnd(
    run_dir: Path = typer.Option(..., "--run-dir", help="Run directory (samples/<S>/<S>.evidence.zarr)"),
    fasta: Path = typer.Option(..., help="Reference FASTA (.fai: contig order of the stores' mate index)"),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
    pedigree: Optional[Path] = typer.Option(
        None, help="PED file: a junction is recurrent in >= 5 families (1 % of them), not genomes"),
) -> None:
    """Translocation and inversion junctions and the mechanism of terminal losses, from
    the stores: <S>.bnd.tsv, <S>.bnd.vcf.gz and <S>.terminal.tsv beside each store."""
    from collections import Counter

    from .bnd import run_bnd
    from .parallel import resolve_jobs

    n, n_bnd, terminal = run_bnd(run_dir, fasta, jobs=resolve_jobs(jobs), pedigree=pedigree)
    mech = Counter(t.mechanism for t in terminal)
    typer.echo(f"{n} samples, {n_bnd} junctions kept, {len(terminal)} terminal losses "
               f"({', '.join(f'{k} {v}' for k, v in sorted(mech.items()))})")


@app.command()
def wave(
    stores: list[Path] = typer.Argument(None, help="Evidence stores (.zarr)"),
    run_dir: Optional[Path] = typer.Option(
        None, "--run-dir", help="Every samples/<S>/<S>.evidence.zarr of a run"
    ),
    force: bool = typer.Option(False, "--force", help="Recompute even where a score exists"),
    jobs: int = typer.Option(1, "--jobs", help="Stores processed in parallel"),
) -> None:
    """Write the wave QC score into stores that lack it (called before schema 0.4)."""
    from concurrent.futures import ProcessPoolExecutor

    from .qc import WAVE_WARN, backfill_wave

    paths = list(stores or [])
    if run_dir is not None:
        paths += [d / f"{d.name}.evidence.zarr" for d in sorted((run_dir / "samples").iterdir())
                  if (d / f"{d.name}.evidence.zarr").exists()]
    if not paths:
        raise typer.BadParameter("give STORE(s) or --run-dir")
    n_written = n_wavy = n_failed = 0
    with ProcessPoolExecutor(max_workers=max(1, jobs)) as pool:
        futures = {pool.submit(backfill_wave, p, force): p for p in paths}
        for fut, p in futures.items():
            try:
                score, written = fut.result()
            except Exception as exc:  # one unreadable store must not stop the batch
                typer.echo(f"{p}: skipped ({exc})", err=True)
                n_failed += 1
                continue
            n_written += written
            n_wavy += score is not None and score >= WAVE_WARN
    typer.echo(f"{len(paths)} stores: {n_written} scores written, {n_wavy} >= {WAVE_WARN} "
               f"(wavy), {n_failed} failed")


@app.command("wave-qc")
def wave_qc_cmd(
    stores: list[Path] = typer.Argument(None, help="Evidence stores (.zarr), or one @filelist"),
    run_dir: Optional[Path] = typer.Option(
        None, "--run-dir", help="Every samples/<S>/<S>.evidence.zarr of a run"
    ),
    out: Path = typer.Option(..., help="QC table (TSV, one row per genome)"),
    fasta: Optional[Path] = typer.Option(
        None, help="Reference FASTA the stores were called on (default: reference.fasta)"
    ),
    resources: Path = typer.Option(..., help="Resources directory (cached GC tracks)"),
    pon: Optional[Path] = typer.Option(
        None, help="Panel of normals (default: the one each store was called with)"
    ),
    timing: Optional[Path] = typer.Option(
        None, help="Replication timing table (default: reference.replication_timing)"
    ),
    tracks_dir: Optional[Path] = typer.Option(
        None, help="Write <sample>.wave.bedgraph.gz (fitted wave, log2) here"
    ),
    config_file: Optional[Path] = typer.Option(None, "--config", help="TOML configuration"),
    jobs: int = typer.Option(1, "--jobs", help="Stores processed in parallel"),
) -> None:
    """Wave QC per genome: wave score and 100 kb noise before and after the wave
    correction, what the wave follows (regional GC, replication timing) and a cause
    label; with --tracks-dir, the fitted wave as a 100 kb track for other tools.

    A store whose call applied a wave basis is described as that call corrected it; any
    other is fitted here on the panel's basis (segment.pon_wave_k components)."""
    from concurrent.futures import ProcessPoolExecutor

    from .config import load_config
    from .wave_qc import COLUMNS, format_row

    cfg = load_config(config_file)
    paths: list[Path] = []
    for s in stores or []:
        if str(s).startswith("@"):
            paths.extend(Path(p) for p in Path(str(s)[1:]).read_text().split())
        else:
            paths.append(s)
    if run_dir is not None:
        paths += [d / f"{d.name}.evidence.zarr" for d in sorted((run_dir / "samples").iterdir())
                  if (d / f"{d.name}.evidence.zarr").exists()]
    if not paths:
        raise typer.BadParameter("give STORE(s) or --run-dir")
    timing_path = timing or cfg.reference.replication_timing or None
    fasta = fasta or (Path(cfg.reference.fasta) if cfg.reference.fasta else None)
    if fasta is None:
        raise typer.BadParameter("give --fasta (or reference.fasta in --config)")
    if tracks_dir is not None:
        tracks_dir.mkdir(parents=True, exist_ok=True)
    n_failed = 0
    with ProcessPoolExecutor(max_workers=max(1, jobs)) as pool, open(out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        futures = {pool.submit(_wave_qc_one, p, fasta, resources, pon, timing_path,
                               cfg.segment.pon_wave_k, tracks_dir): p for p in paths}
        for fut, p in futures.items():
            try:
                fh.write(format_row(fut.result()) + "\n")
            except Exception as exc:  # one unreadable store must not stop the batch
                typer.echo(f"{p}: skipped ({exc})", err=True)
                n_failed += 1
    typer.echo(f"{len(paths) - n_failed} genomes -> {out} ({n_failed} failed)"
               + ("" if timing_path else "; no replication timing table, timing columns NA"))


_TIMING_CACHE: dict = {}


def _wave_qc_one(path, fasta, resources, pon, timing_path, k, tracks_dir):
    from .wave_qc import read_timing, store_wave_qc

    if timing_path and timing_path not in _TIMING_CACHE:
        _TIMING_CACHE[timing_path] = read_timing(timing_path)
    return store_wave_qc(path, fasta, resources, pon,
                         _TIMING_CACHE.get(timing_path) if timing_path else None, k, tracks_dir)


@app.command()
def baf(
    store: Optional[Path] = typer.Argument(None, help="Evidence store (.zarr)"),
    vcf: Optional[Path] = typer.Option(None, "--vcf", help="Single-sample SNV VCF of the store's sample"),
    manifest: Optional[Path] = typer.Option(
        None, "--manifest", help="TSV of store<TAB>vcf pairs, one per line (instead of STORE --vcf)"
    ),
    min_dp: int = typer.Option(10, "--min-dp", help="Minimum site depth (FORMAT/DP, else the sum of AD)"),
    force: bool = typer.Option(False, "--force", help="Rewrite stores whose BAF already comes from a VCF"),
    jobs: int = typer.Option(1, "--jobs", help="Stores processed in parallel"),
) -> None:
    """Rewrite the BAF of evidence stores from SNV VCFs (PASS, no QUAL threshold), without the CRAM."""
    from concurrent.futures import ProcessPoolExecutor

    from .extract.baf import backfill_baf

    pairs: list[tuple[Path, Path]] = []
    if store is not None:
        if vcf is None:
            raise typer.BadParameter("STORE needs --vcf")
        pairs.append((store, vcf))
    if manifest is not None:
        for line in manifest.read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                s, v = line.split("\t")[:2]
                pairs.append((Path(s), Path(v)))
    if not pairs:
        raise typer.BadParameter("give STORE --vcf VCF or --manifest")
    n_written = n_failed = 0
    with ProcessPoolExecutor(max_workers=max(1, jobs)) as pool:
        futures = {pool.submit(backfill_baf, s, str(v), min_dp, force): s for s, v in pairs}
        for fut, s in futures.items():
            try:
                n_sites, n_het, written = fut.result()
            except Exception as exc:  # one unreadable store or VCF must not stop the batch
                typer.echo(f"{s}: skipped ({exc})", err=True)
                n_failed += 1
                continue
            n_written += written
            if written:
                typer.echo(f"{s}: {n_sites} sites, {n_het} heterozygous")
    typer.echo(f"{len(pairs)} stores: {n_written} rewritten, {n_failed} failed")


@app.command()
def regenotype(
    vcf: Path = typer.Argument(..., help="The sample's raw calls VCF (<S>.svengers.vcf.gz)"),
    store: Path = typer.Option(..., help="The sample's evidence store"),
    out: Path = typer.Option(..., help="Output VCF (bgzipped, indexed)"),
    config_file: Optional[Path] = typer.Option(None, "--config", help="TOML configuration"),
) -> None:
    """Recompute GT, GQ, CN, CNQ, RD, BAFN, BAFDEV of a sample's calls from its store (after `svengers baf`)."""
    from .genotype.regenotype import regenotype_calls

    c = regenotype_calls(existing_raw_calls(vcf), store, out, load_config(config_file))
    typer.echo(f"{c['calls']} calls: {c['regenotyped']} re-genotyped ({c['gt_changed']} GT changed), "
               f"{c['unchanged']} unchanged (INSERT or no depth) -> {out}")


@app.command("site-map")
def site_map(
    old: Path = typer.Argument(..., help="Cohort VCF of the previous run"),
    new: Path = typer.Argument(..., help="Cohort VCF of the new run"),
    out: Path = typer.Option(..., help="Output TSV: old site -> new site(s), with the relation"),
    min_ro: float = typer.Option(0.5, help="Reciprocal overlap for two sites to be the same event"),
) -> None:
    """Correspondence of cohort sites between two runs (same, moved, split, merged, lost, new)."""
    from .cohort.sitemap import map_sites, write_map

    rows, counts = map_sites(old, new, min_ro)
    write_map(rows, out)
    order = ("same", "moved", "split", "merged", "complex", "lost", "new")
    typer.echo(", ".join(f"{counts.get(k, 0)} {k}" for k in order) + f" -> {out}")


@app.command("cohort-filter")
def cohort_filter(
    sites: Path = typer.Argument(..., help="Sites VCF from `svengers merge`"),
    genotypes: list[Path] = typer.Option(
        ..., "--genotypes",
        help="Per-sample genotype tables, .gt.npz or text (repeatable, or one @filelist)"
    ),
    out: Path = typer.Option(..., help="Output multi-sample cohort VCF (.vcf.gz)"),
    pedigree: Optional[Path] = typer.Option(
        None, help="Pedigree TSV (founder-based HWE)"
    ),
    artifact_af: float = typer.Option(0.02, help="AF above which HWE failures are flagged"),
    carrier_frac_max: float = typer.Option(
        0.85, help="HighCarrierFrac: carrier fraction at or above which a site is flagged (needs >=4 genotyped samples)"
    ),
    cn_discordant_frac: float = typer.Option(
        0.5, help="CNDiscordant: fraction of carriers whose re-genotyped CN contradicts the SV type"
    ),
    known_sites: Optional[Path] = typer.Option(
        None, help="Reference cohort VCF (e.g. a large `cohort-filter` output): annotates REF_AF/REF_CARRIER_FRAC and flags CommonRef; in a family run, the genotype priors' frequency (--hwe-priors)"
    ),
    known_common_frac: float = typer.Option(
        0.5, help="CommonRef: reference-cohort carrier fraction at or above which the site is flagged"
    ),
    known_artifacts: bool = typer.Option(
        True, "--known-artifacts/--no-known-artifacts",
        help="With --known-sites: a site common here (AF > --artifact-af) whose reference site is CohortArtifact is CohortArtifact too (INFO REF_ARTIFACT)",
    ),
    trio_min_gq: int = typer.Option(
        20, help="Trio flags: a trio counts at a site when child and parents have GQ >= this"
    ),
    trio_min_opp: int = typer.Option(
        10, help="LowTransmission: minimum trios with one heterozygous parent and the other 0/0"
    ),
    low_transmission: float = typer.Option(
        0.2, help="LowTransmission: flag when the children of those trios carry at a lower rate (0 disables)"
    ),
    denovo_excess_n: int = typer.Option(
        3, help="DeNovoExcess: minimum carrier children with both parents 0/0 (0 disables)"
    ),
    denovo_excess_frac: float = typer.Option(
        0.5, help="DeNovoExcess: ... that are at least this fraction of the carrier children"
    ),
    denovo_rd_del: float = typer.Option(
        0.75, help="DeNovoExcess: a de novo DEL child with RD at or below this has depth support (not counted)"
    ),
    denovo_rd_dup: float = typer.Option(
        1.25, help="DeNovoExcess: a de novo DUP child with RD at or above this has depth support (not counted)"
    ),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
    mmap: bool = typer.Option(
        False, "--mmap/--no-mmap",
        help="Read the genotype tables through memory maps instead of positioned reads (same speed; the mapped pages count in each worker's RSS)",
    ),
    hwe_priors: bool = typer.Option(
        True, "--hwe-priors/--no-hwe-priors",
        help="Re-weigh GT/GQ with per-site Hardy-Weinberg priors at the site's EM allele frequency (tables with genotype likelihoods); below 50 samples, at the frequency of the matching --known-sites site instead (INFO PRIOR_AF); off: the per-sample genotypes as they are",
    ),
    forced_only: bool = typer.Option(
        True, "--forced-only/--no-forced-only",
        help="ForcedOnly: flag sites whose every nominating call was non-reference only through filter's PASS forcing (sites INFO FORCED_FRAC = 1; sites merged before 3.0 lack it)",
    ),
    verify_max_frac: float = typer.Option(
        0.05, help="UnverifiedJunction: flag a DEL site when at most this fraction of its carriers' clips continue across the deletion (0 disables; tables with the srv column)"
    ),
    verify_max_size: int = typer.Option(
        1000, help="UnverifiedJunction: DEL sites shorter than this only (from 1 kb pairs and depth carry real sites)"
    ),
    verify_min_clips: int = typer.Option(
        10, help="UnverifiedJunction: minimum clips pooled over the carriers"
    ),
    verify_max_spread: int = typer.Option(
        50, help="UnverifiedJunction: not at sites whose calls' breakpoints spread more than this (bp; INFO SPREAD)"
    ),
    verify_min_precise: float = typer.Option(
        0.5, help="UnverifiedJunction: not at sites with fewer precise calls than this fraction (INFO PRECISE_FRAC)"
    ),
) -> None:
    """Assemble genotype tables into a cohort VCF with AF/HWE/artifact metrics.
    With a --pedigree, the trios flag LowTransmission and DeNovoExcess sites."""
    from .cohort.metrics import run_cohort_filter
    from .parallel import resolve_jobs
    from .ped import parse_ped

    paths: list[Path] = []
    for g in genotypes:
        if str(g).startswith("@"):
            paths.extend(Path(p) for p in Path(str(g)[1:]).read_text().split())
        else:
            paths.append(g)
    counts = run_cohort_filter(
        sites, paths, out,
        pedigree=parse_ped(pedigree) if pedigree else None,
        artifact_af=artifact_af,
        carrier_frac_max=carrier_frac_max,
        cn_discordant_frac=cn_discordant_frac,
        known_sites=known_sites,
        known_common_frac=known_common_frac,
        known_artifacts=known_artifacts,
        trio={
            "trio_min_gq": trio_min_gq, "trio_min_opp": trio_min_opp,
            # 0 disables: no rate is < 0, no count is >= a huge number
            "low_transmission": low_transmission,
            "denovo_excess_n": denovo_excess_n if denovo_excess_n > 0 else 10**9,
            "denovo_excess_frac": denovo_excess_frac,
            "denovo_rd_del": denovo_rd_del, "denovo_rd_dup": denovo_rd_dup,
            "verify_max_frac": verify_max_frac, "verify_max_size": verify_max_size,
            "verify_min_clips": verify_min_clips, "verify_max_spread": verify_max_spread,
            "verify_min_precise": verify_min_precise, "forced_only": forced_only,
        },
        jobs=resolve_jobs(jobs), mmap=mmap, hwe_priors=hwe_priors,
    )
    typer.echo(
        f"{counts['sites']} sites, {counts['pass']} PASS, {counts['artifact']} CohortArtifact "
        f"({counts['ref_artifact']} from the reference), "
        f"{counts['high_carrier']} HighCarrierFrac, {counts['cn_discordant']} CNDiscordant, "
        f"{counts['common_ref']} CommonRef, {counts['chry_no_depth']} ChrYNoDepth, "
        f"{counts['low_transmission']} LowTransmission, {counts['denovo_excess']} DeNovoExcess, "
        f"{counts['unverified']} UnverifiedJunction, {counts['forced_only']} ForcedOnly; {counts['ref_priors']} sites at reference-cohort priors -> {out}"
    )


@app.command("ped-annotate")
def ped_annotate(
    cohort_vcf: Path = typer.Argument(..., help="Multi-sample cohort VCF"),
    pedigree: Path = typer.Option(..., help="Pedigree TSV"),
    out_report: Path = typer.Option(..., help="Per-trio-site report TSV"),
    out_summary: Optional[Path] = typer.Option(None, help="Per-trio summary TSV"),
    calls_dir: Optional[Path] = typer.Option(
        None, help="Per-sample calls <DIR>/<S>/<S>.filtered.vcf.gz: a de novo without a call of the "
        "child at the site becomes denovo_genotype_only; one without a PASS call of the child, with "
        "a parental call or on a shared site becomes denovo_weak"
    ),
    max_other_carriers: int = typer.Option(
        2, help="With --calls-dir: carriers outside the child's family a confirmed de novo site may "
        "have (or --max-other-carrier-frac of the pedigree's samples, whichever is larger)"
    ),
    max_other_carrier_frac: float = typer.Option(
        0.005, help="With --calls-dir: same limit as a fraction of the pedigree's samples"
    ),
    max_other_frac_min_size: int = typer.Option(
        10_000, help="With --calls-dir: the fraction applies from this size; smaller sites keep "
        "--max-other-carriers"
    ),
    clingen_genes: Optional[Path] = typer.Option(
        None, help="With --calls-dir: ClinGen_gene_curation_list_GRCh38.tsv; no limit on carriers "
        "outside the family on a gene of HI 3 (DEL) / TS 3 (DUP): a recurrent pathogenic de novo"
    ),
    clingen_regions: Optional[Path] = typer.Option(
        None, help="With --calls-dir: ClinGen_region_curation_list_GRCh38.tsv; same, on a region "
        "of score 3 covered >= 20 %"
    ),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
) -> None:
    """Mendelian consistency, inheritance and de novo annotation on a cohort VCF."""
    from .clingen import ClinGen
    from .cohort.mendel import run_ped_annotate
    from .parallel import resolve_jobs
    from .ped import parse_ped

    stats = run_ped_annotate(
        cohort_vcf, parse_ped(pedigree), out_report, out_summary,
        jobs=resolve_jobs(jobs), calls_dir=calls_dir, max_other_carriers=max_other_carriers,
        max_other_carrier_frac=max_other_carrier_frac,
        max_other_frac_min_size=max_other_frac_min_size,
        clingen=(ClinGen.load(clingen_genes, clingen_regions)
                 if clingen_genes or clingen_regions else None),
    )
    for st in stats:
        tr = f"{st.transmission_rate:.3f}" if st.n_transmit_opportunity else "NA"
        typer.echo(
            f"{st.family_id}/{st.child}: {st.n_genotyped} genotyped, "
            f"{st.n_child_carrier} carrier, {st.n_denovo} de novo"
            + (f" (+{st.n_denovo_weak} weak, +{st.n_denovo_genotype_only} genotype-only)"
               if calls_dir else "") + ", "
            f"MVR {st.violation_rate:.3f}, transmission {tr}"
        )


pon_app = typer.Typer(help="Panel of normals: depth profile and artifact catalogue")
app.add_typer(pon_app, name="pon")


@pon_app.command("build")
def pon_build(
    stores: list[Path] = typer.Argument(
        ..., help="Evidence stores (.zarr), or one @filelist of paths"
    ),
    out: Path = typer.Option(..., help="Output PoN (.zarr)"),
    min_samples: int = typer.Option(8, help="Minimum samples per profile"),
    denoise_k: int = typer.Option(
        0, help="Also fit k SVD components for residual denoising, read in mask mode only "
        "(0 = off; 5-20 typical)"
    ),
) -> None:
    """Build a panel of normals (PoN schema 0.3) from the evidence stores of unrelated
    founders (20+): per-bin depth profiles (median+MAD and the reference group's centre
    and spread, sex-stratified on chrX/chrY) and the founders' heterozygous-site density
    per kb.

    The depth is the GC-corrected one before any panel: <contig>/depth_gc when the store has it (called with --pon by svengers >= 3.0), else depth_corr of a store called without --pon. A store called with --pon and without depth_gc (older svengers) is refused: its depth_corr is already divided by a panel. Re-call it without --pon or with svengers >= 3.0.
    """
    from .cohort.pon import build_pon

    paths: list[Path] = []
    for s in stores:
        if str(s).startswith("@"):
            paths.extend(Path(p) for p in Path(str(s)[1:]).read_text().split())
        else:
            paths.append(s)
    build_pon(paths, out, min_samples=min_samples, denoise_k=denoise_k)
    typer.echo(f"PoN ({len(paths)} samples) -> {out}")


@pon_app.command("wave")
def pon_wave(
    pon: Path = typer.Argument(..., help="Panel of normals (.zarr), modified in place"),
    stores: list[Path] = typer.Argument(
        ..., help="Evidence stores (.zarr) of the wave panel, or one @filelist of paths"
    ),
    k: int = typer.Option(20, help="Components kept (a call fits segment.pon_wave_k of them)"),
    res: int = typer.Option(100, help="Depth bins per wave bin (100 = 100 kb at 1 kb bins)"),
    jobs: int = typer.Option(1, "--jobs", help="Stores read in parallel"),
) -> None:
    """Add the coverage-wave basis to a panel of normals: the megabase-scale depth
    patterns shared by the genomes of the wave panel, which a call then fits and
    divides out (segment.pon_wave_k).

    The wave panel is not the panel of the depth profiles: it must contain the waves
    to correct, so add wavy genomes of every library batch to the founders. The
    stores are read as in `pon build` (GC-corrected depth before any panel).
    """
    from .cohort.wave import build_wave_basis

    paths: list[Path] = []
    for s in stores:
        if str(s).startswith("@"):
            paths.extend(Path(p) for p in Path(str(s)[1:]).read_text().split())
        else:
            paths.append(s)
    summary = build_wave_basis(pon, paths, k=k, res=res, jobs=max(1, jobs))
    typer.echo(f"wave basis ({summary['n_samples']} genomes, {summary['k']} components, "
               f"{summary['n_bins_fit']} bins fitted, {summary['n_bins_left_out']} left out) "
               f"-> {pon}")


@pon_app.command("artifacts")
def pon_artifacts(
    cohort_vcf: Path = typer.Argument(..., help="Cohort VCF from `svengers cohort-filter`"),
    out: Path = typer.Option(..., help="Output artifact BED"),
    min_af: float = typer.Option(0.03, help="Founder AF above which HWE failures are artifacts"),
    max_hwe_p: float = typer.Option(1e-6, help="HWE p-value below which a common site is an artifact"),
    min_gtr_disc: float = typer.Option(
        0.5, help="Share of the nominating samples (>= 3) re-genotyping must lose for an artifact "
                  "(fewer carriers than nominators only, as cohort-filter's CohortArtifact)"),
) -> None:
    """Derive the recurrent-artifact BED from a cohort VCF (cohort-filter's CohortArtifact rules)."""
    from .cohort.pon import artifacts_bed

    n = artifacts_bed(
        cohort_vcf, out, min_af=min_af, max_hwe_p=max_hwe_p, min_gtr_disc=min_gtr_disc
    )
    typer.echo(f"{n} artifact loci -> {out}")


bench_app = typer.Typer(help="Benchmark harness (truth-set evaluation, caller comparison, trios)")
app.add_typer(bench_app, name="bench")


def _stratifier(segdup_bed, lcr_bed, tr_bed):
    from .bench.truth import Stratifier

    return Stratifier(
        segdup_bed=str(segdup_bed) if segdup_bed else "",
        lcr_bed=str(lcr_bed) if lcr_bed else "",
        tr_bed=str(tr_bed) if tr_bed else "",
    )


@bench_app.command("truth")
def bench_truth(
    calls: Path = typer.Argument(..., help="Calls VCF to evaluate"),
    truth: Path = typer.Option(..., help="Truth SV VCF (e.g. GIAB v5.0q stvar)"),
    bed: Path = typer.Option(..., help="Confident-regions BED"),
    out_dir: Path = typer.Option(..., help="Output directory"),
    fasta: Optional[Path] = typer.Option(None, help="Reference FASTA (optional)"),
    segdup_bed: Optional[Path] = typer.Option(None),
    lcr_bed: Optional[Path] = typer.Option(None),
    tr_bed: Optional[Path] = typer.Option(None),
    plot: bool = typer.Option(False, help="Also write F1-by-size figure (PNG)"),
) -> None:
    """Stratified Truvari evaluation of one callset against a truth set."""
    from .bench.truth import evaluate

    rows = evaluate(
        calls, truth, bed, out_dir, reference=fasta,
        stratifier=_stratifier(segdup_bed, lcr_bed, tr_bed),
    )
    for r in rows:
        if r["stratum_kind"] == "all":
            typer.echo(
                f"{r['svtype']}: precision {r['precision']} recall {r['recall']} f1 {r['f1']}"
            )
    if plot:
        from .bench.plots import plot_size_stratified

        plot_size_stratified(rows, Path(out_dir) / "f1_by_size.png")
    typer.echo(f"table -> {out_dir}/eval_stratified.tsv")


@bench_app.command("compare")
def bench_compare(
    entry: list[str] = typer.Option(
        ..., "--entry",
        help="Caller entry name=kind=path (kind: vcf | vcf-all | wisecondorx), repeatable",
    ),
    truth: Path = typer.Option(...),
    bed: Path = typer.Option(...),
    fasta: Path = typer.Option(..., help="Reference FASTA (contig header + truvari)"),
    out_dir: Path = typer.Option(...),
    segdup_bed: Optional[Path] = typer.Option(None),
    lcr_bed: Optional[Path] = typer.Option(None),
    tr_bed: Optional[Path] = typer.Option(None),
    plot: bool = typer.Option(False, help="Also write comparison figure (PNG)"),
) -> None:
    """Run the same truth evaluation over several callers; combined table."""
    from .bench.compare import run_compare
    from .reference import read_fai

    entries = []
    for e in entry:
        parts = e.split("=", 2)
        if len(parts) != 3 or parts[1] not in ("vcf", "vcf-all", "wisecondorx"):
            raise typer.BadParameter(
                f"--entry must be name=vcf|vcf-all|wisecondorx=path, got {e!r}"
            )
        entries.append(tuple(parts))
    rows = run_compare(
        entries, truth, bed, read_fai(fasta), out_dir,
        reference=fasta, stratifier=_stratifier(segdup_bed, lcr_bed, tr_bed),
    )
    for r in rows:
        if r["stratum_kind"] == "all":
            typer.echo(
                f"{r['caller']:>14} {r['svtype']}: precision {r['precision']} "
                f"recall {r['recall']} f1 {r['f1']}"
            )
    if plot and rows:
        from .bench.plots import plot_size_stratified

        plot_size_stratified(rows, Path(out_dir) / "comparison_f1_by_size.png")


@bench_app.command("dup-truth")
def bench_dup_truth(
    truth: Path = typer.Argument(..., help="INS-represented truth VCF (e.g. GIAB v5.0q stvar)"),
    fasta: Path = typer.Option(..., help="Reference FASTA"),
    out: Path = typer.Option(..., help="Output tandem-duplication truth subset (.vcf.gz)"),
    min_identity: float = typer.Option(0.80, help="Flank identity to call an INS tandem"),
) -> None:
    """Isolate the tandem-duplication subset of an INS truth (fair DUP denominator)."""
    from .bench.dupspace import make_tandem_truth

    counts = make_tandem_truth(truth, fasta, out, min_identity=min_identity)
    typer.echo(
        f"{counts['tandem']} tandem / {counts['ins_total']} INS -> {out} "
        f"({counts['other_ins']} non-tandem insertions left out)"
    )


@bench_app.command("trios")
def bench_trios(
    cohort_vcf: Path = typer.Argument(..., help="Multi-sample cohort VCF"),
    pedigree: Path = typer.Option(...),
    out: Path = typer.Option(..., help="Output sweep TSV"),
    field: str = typer.Option("GQ", help="FORMAT field to threshold (GQ or SQ)"),
    plot: bool = typer.Option(False, help="Also write MVR/transmission figure (PNG)"),
    pass_only: bool = typer.Option(False, help="Restrict to FILTER=PASS sites"),
    exclude_rescue: bool = typer.Option(
        False, help="Also drop INFO/RESCUE sites (recurrent sub-threshold)"
    ),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
) -> None:
    """MVR and transmission rate as a function of the quality threshold."""
    from .bench.trios import sweep
    from .parallel import resolve_jobs
    from .ped import parse_ped

    rows = sweep(
        cohort_vcf, parse_ped(pedigree), field=field, out_tsv=out,
        pass_only=pass_only, exclude_rescue=exclude_rescue,
        jobs=resolve_jobs(jobs),
    )
    if plot:
        from .bench.plots import plot_trio_sweep

        plot_trio_sweep(rows, Path(out).with_suffix(".png"))
    typer.echo(f"sweep -> {out}")


@bench_app.command("cohort")
def bench_cohort(
    runs: list[str] = typer.Argument(
        ..., help="Cohort runs [name=]RUN_DIR (Nextflow layout); the FIRST is the baseline"
    ),
    out: Optional[Path] = typer.Option(None, help="Comparison table (TSV)"),
    min_gq: int = typer.Option(20, help="GQ floor on child and both parents"),
    recurrent: int = typer.Option(5, help="Children for a de novo site to count as recurrent"),
    max_increase: float = typer.Option(0.25, help="Relative rise that raises an alarm"),
    min_abs: float = typer.Option(
        2.0, help="...and absolute rise (calls per child; x10 for recurrent sites)"
    ),
    jobs: int = typer.Option(0, help="Runs loaded in parallel (0 = every allowed CPU)"),
) -> None:
    """Cohort gate before deploying a model: de novo burden per child vs a baseline.

    Exit code 1 when a candidate raises an alarm."""
    from .bench.cohort import gate, summary_lines, write_table
    from .parallel import pmap, resolve_jobs

    if len(runs) < 2:
        raise typer.BadParameter("give a baseline and at least one candidate run")
    specs = [tuple(r.split("=", 1)) if "=" in r else (None, r) for r in runs]
    stats = list(pmap(
        _load_cohort_run, [(n, p, min_gq, recurrent) for n, p in specs],
        min(resolve_jobs(jobs), len(specs)),
    ))
    for s in stats:
        typer.echo("\n".join(summary_lines(s)))
    rows, failed = [], []
    for cand in stats[1:]:
        r, alarms = gate(stats[0], cand, max_increase=max_increase, min_abs=min_abs)
        rows += r
        typer.echo(f"-- {cand.name} vs {stats[0].name}: {'ALARM' if alarms else 'OK'}")
        for a in alarms:
            typer.echo(f"   {a}")
        if alarms:
            failed.append(cand.name)
    if out:
        write_table(rows, out)
        typer.echo(f"table -> {out}")
    if failed:
        raise typer.Exit(1)


@bench_app.command("pregate")
def bench_pregate(
    runs: list[str] = typer.Argument(
        ..., help="Filter-only runs [name=]RUN_DIR (samples/<S>/<S>.filtered.vcf.gz); the FIRST is the baseline"
    ),
    out: Optional[Path] = typer.Option(None, help="Comparison table (TSV)"),
    rescue_min_sq: float = typer.Option(1.0, help="SQ from which a LowSQ call is rescuable (the merge's --rescue-min-sq)"),
    max_increase: float = typer.Option(0.25, help="Relative rise of PASS calls per genome that raises an alarm"),
    max_increase_rescuable: float = typer.Option(0.5, help="...of rescuable LowSQ calls per genome"),
    min_abs: float = typer.Option(0.5, help="...and absolute rise (calls per genome)"),
    jobs: int = typer.Option(0, help="Samples read in parallel (0 = every allowed CPU)"),
) -> None:
    """Pre-gate before the cohort run: PASS and rescuable calls per genome vs a baseline.

    Minutes on a filter-only run instead of the cohort gate's merge + genotype +
    PED. Exit code 1 when a candidate raises an alarm; an OK still needs `bench cohort`."""
    from .bench.pregate import load_filtered, pregate, summary_lines, write_table
    from .parallel import resolve_jobs

    if len(runs) < 2:
        raise typer.BadParameter("give a baseline and at least one candidate run")
    specs = [tuple(r.split("=", 1)) if "=" in r else (None, r) for r in runs]
    stats = [load_filtered(p, name=n, rescue_min_sq=rescue_min_sq, jobs=resolve_jobs(jobs)) for n, p in specs]
    for s in stats:
        typer.echo("\n".join(summary_lines(s)))
    rows, failed = [], []
    for cand in stats[1:]:
        r, alarms = pregate(stats[0], cand, max_increase=max_increase,
                            max_increase_rescuable=max_increase_rescuable, min_abs=min_abs)
        rows += r
        typer.echo(f"-- {cand.name} vs {stats[0].name}: {'ALARM' if alarms else 'OK'}")
        for a in alarms:
            typer.echo(f"   {a}")
        if alarms:
            failed.append(cand.name)
    if out:
        write_table(rows, out)
        typer.echo(f"table -> {out}")
    if failed:
        raise typer.Exit(1)


def _load_cohort_run(task):
    from .bench.cohort import load_run

    name, path, min_gq, recurrent = task
    return load_run(path, name=name, min_gq=min_gq, recurrent=recurrent)


@app.command()
def report(
    run_dir: Path = typer.Argument(..., help="Cohort run directory (Nextflow wrapper layout)"),
    pedigree: Optional[Path] = typer.Option(None, help="Pedigree TSV (enables family sections)"),
    out: Optional[Path] = typer.Option(None, help="Output HTML (default: <run_dir>/report.html)"),
    cohort_name: str = typer.Option("", help="Display name (default: run dir name)"),
    no_family_workspaces: bool = typer.Option(
        False, help="Skip writing families/<FID>/ VCF subsets"
    ),
    min_denovo_gq: int = typer.Option(20, help="GQ threshold for reported de novo candidates"),
    genes_gff: Optional[Path] = typer.Option(
        None, help="Tabix-indexed Ensembl GFF: adds a gene column to site tables"
    ),
    ndd_tsv: Optional[Path] = typer.Option(
        None, help="GeneTrek TSV: NDD tiers feed the impact score of site tables"
    ),
    clingen_genes: Optional[Path] = typer.Option(
        None, help="ClinGen_gene_curation_list_GRCh38.tsv: gene HI/TS scores for the impact score"
    ),
    clingen_regions: Optional[Path] = typer.Option(
        None, help="ClinGen_region_curation_list_GRCh38.tsv: recurrent and other dosage regions (15q11.2q13, 16p11.2, 22q11.2...) for the impact score"
    ),
    segdup_bed: Optional[Path] = typer.Option(
        None, help="Segmental-duplication BED: adds a segdup overlap column to the family events pages"
    ),
    lcr_bed: Optional[Path] = typer.Option(
        None, help="LCR/self-chain BED: adds an LCR overlap column to the family events pages"
    ),
    max_denovo_per_child: int = typer.Option(
        20, help="Children above this many de novo candidates are flagged as technical outliers and left out of family tables"
    ),
    family_events: bool = typer.Option(
        False, "--family-events",
        help="Also write families/<FID>/events.html: every DEL/DUP of the family in one page with chromosome/type filters and inheritance (works with or without family workspaces)",
    ),
    min_carrier_gq: int = typer.Option(
        20, help="Minimum GQ for a genotype to count as a carrier on the events pages (re-genotyping emits low-GQ carriers readily: apparent de novo rate 14-17% below GQ 20 vs 1-2% above)",
    ),
    mosaic_dir: Optional[Path] = typer.Option(
        None, "--mosaic-dir",
        help="Directory of <S>.mosaic.tsv (svengers mosaic); default samples/<S>/ of the run",
    ),
    bnd_dir: Optional[Path] = typer.Option(
        None, "--bnd-dir",
        help="Directory of <S>.terminal.tsv and <S>.bnd.tsv (svengers bnd); default samples/<S>/ of the run",
    ),
    no_collapse_events: bool = typer.Option(
        False, "--no-collapse-events",
        help="Keep every cohort site as its own row on the events pages (default: merge overlapping same-type events carried by exactly the same members)",
    ),
    events_pass_only: bool = typer.Option(
        False, "--events-pass-only",
        help="Restrict the family events pages to PASS sites (cohort scale: non-PASS artifacts are carried by nearly every family and make the pages unusable)",
    ),
    export_nonpass_max_carrier_frac: float = typer.Option(
        0.20, "--export-nonpass-max-carrier-frac",
        help="With --events-pass-only: the family export (<FID>.svengers.tsv) still holds the non-PASS sites carried by at most this fraction of the cohort (0 = none)",
    ),
    low_quality_prefix: list[str] = typer.Option(
        [], "--low-quality-prefix",
        help="Sample-ID prefix of older, lower-quality genomes (repeatable; IP at the GHFC): no sub-threshold rows for them",
    ),
    jobs: int = typer.Option(0, help="Worker processes (0 = every allowed CPU)"),
    allow_missing_stores: bool = typer.Option(
        False, "--allow-missing-stores",
        help="Report even when no sample has an evidence store under samples/<S>/ (no karyotype section, wave QC or depth-based bounds)",
    ),
) -> None:
    """Self-contained HTML cohort report + per-family workspaces."""
    from .parallel import resolve_jobs
    from .ped import parse_ped
    from .report import generate_report

    try:
        path = generate_report(
            run_dir,
            parse_ped(pedigree) if pedigree else None,
            out_html=out,
            cohort_name=cohort_name,
            make_family_workspaces=not no_family_workspaces,
            min_denovo_gq=min_denovo_gq,
            genes_gff=genes_gff,
            ndd_tsv=ndd_tsv,
            clingen_genes=clingen_genes,
            clingen_regions=clingen_regions,
            segdup_bed=segdup_bed,
            lcr_bed=lcr_bed,
            max_denovo_per_child=max_denovo_per_child,
            family_events=family_events,
            events_pass_only=events_pass_only,
            export_nonpass_max_cf=export_nonpass_max_carrier_frac,
            collapse_family_events=not no_collapse_events,
            min_carrier_gq=min_carrier_gq,
            mosaic_dir=mosaic_dir,
            bnd_dir=bnd_dir,
            low_quality_prefixes=tuple(low_quality_prefix),
            jobs=resolve_jobs(jobs),
            require_stores=not allow_missing_stores,
        )
    except FileNotFoundError as e:  # no cohort VCF or no evidence store: no traceback
        typer.secho(f"erreur : {e}", err=True, fg="red")
        raise typer.Exit(1) from None
    typer.echo(f"rapport -> {path}")


@app.command()
def label(
    features: Path = typer.Argument(..., help="Feature TSV from `svengers filter --features-out`"),
    calls_vcf: Path = typer.Option(..., help="The (unfiltered) calls VCF the features came from"),
    truth_vcf: Path = typer.Option(..., help="Truth SV VCF (e.g. GIAB v5.0q stvar)"),
    truth_bed: Path = typer.Option(..., help="Confident-regions BED"),
    fasta: Path = typer.Option(..., help="Reference FASTA"),
    out: Path = typer.Option(..., help="Output labeled feature TSV"),
    truvari_dir: Path = typer.Option(
        Path("truvari_bench"), help="Truvari output directory (recreated)"
    ),
    parent_mode: bool = typer.Option(
        False, help="Transmission-based semi-supervision (sample without its own truth)"
    ),
    recurrent_fp_vcf: Optional[Path] = typer.Option(
        None, help="FP calls of the truth-bearing sample (required with --parent-mode)"
    ),
) -> None:
    """Label calls TP/FP against a truth set (Truvari bench) for filter training."""
    from .train.label import label_features, run_truvari_bench

    run_truvari_bench(existing_raw_calls(calls_vcf), truth_vcf, truth_bed, fasta, truvari_dir)
    counts = label_features(
        features, truvari_dir, out,
        parent_mode=parent_mode, recurrent_fp_vcf=recurrent_fp_vcf,
    )
    typer.echo(
        f"{counts['tp']} TP, {counts['fp']} FP, {counts.get('ambiguous', 0)} ambiguous, "
        f"{counts['unlabeled']} unlabeled -> {out}"
    )


@app.command()
def labels(
    from_genetics_viz: Path = typer.Option(
        ..., "--from-genetics-viz", help="genetics-viz validations/vedette.tsv (curators' validations)"
    ),
    out: Path = typer.Option(..., help="Output TSV: one current validation per (family, variant, sample)"),
    model_version: Optional[str] = typer.Option(
        None, "--model-version", help="Keep only validations of calls made with this model (e.g. v5n)"
    ),
    features: Optional[Path] = typer.Option(
        None, help="Feature TSV of one sample (`svengers filter --features-out`) to label for training"
    ),
    sample: Optional[str] = typer.Option(None, help="With --features: the sample those features belong to"),
    labeled_out: Optional[Path] = typer.Option(None, help="With --features: labeled feature TSV"),
) -> None:
    """Curators' genetics-viz validations as labels: present = 1, absent = 0 (uncertain, different: none)."""
    import statistics

    from .train.validations import (
        breakpoint_offsets,
        label_features,
        read_genetics_viz,
        write_labels,
    )

    vals, counts = read_genetics_viz(from_genetics_viz)
    if model_version:
        vals = [v for v in vals if v.model_version == model_version]
    write_labels(vals, out)
    by = {k: sum(v.validation == k for v in vals) for k in ("present", "absent", "uncertain", "different")}
    typer.echo(f"{counts['rows']} rows ({counts['ignored']} ignored, {counts['superseded']} superseded, "
               f"{counts['unreadable']} unreadable) -> {len(vals)} validations: "
               + ", ".join(f"{n} {k}" for k, n in by.items()) + f" -> {out}")
    offs = breakpoint_offsets(vals)
    for side in ("start", "end"):
        if offs[side]:
            a = [abs(x) for x in offs[side]]
            typer.echo(f"curated {side}: n={len(a)}, median |offset| {statistics.median(a):.0f} bp, "
                       f"<= 1 kb: {sum(x <= 1000 for x in a)}")
    if features is not None:
        if not sample or labeled_out is None:
            raise typer.BadParameter("--features needs --sample and --labeled-out")
        c = label_features(features, vals, sample, labeled_out)
        typer.echo(f"{c['tp']} TP, {c['fp']} FP, {c['unlabeled']} unlabeled, "
                   f"{c['conflict']} conflicting -> {labeled_out}")


@app.command("label-trio")
def label_trio(
    features: Path = typer.Argument(..., help="Feature TSV of the truth-less (wavy) child"),
    parent_gt: list[Path] = typer.Option(
        ..., help="Parent genotype text tables from `svengers genotype --out <parent>.gt.tsv` (repeat for both parents)"
    ),
    out: Path = typer.Option(..., help="Output labeled feature TSV"),
    min_gq: int = typer.Option(20, help="Parental GQ required for carrier/confident-ref"),
    known_sites: Optional[Path] = typer.Option(
        None, "--known-sites",
        help="Reference cohort VCF: calls on artefact-flagged or common sites get no label",
    ),
    max_ref_carrier_frac: float = typer.Option(
        0.5, help="With --known-sites: drop calls whose site is carried by >= this fraction",
    ),
    parent_calls: list[Path] = typer.Option(
        [], help="Each parent's own VCF, in --parent-gt order: TP needs the carrier parent's own call, FP no call in either parent",
    ),
) -> None:
    """Transmission labels from clean parents for a truth-less child (wavy training)."""
    from .train.label_trio import label_by_transmission

    counts = label_by_transmission(
        features, parent_gt, out, min_gq=min_gq,
        known_sites=known_sites, max_ref_carrier_frac=max_ref_carrier_frac,
        parent_calls=parent_calls or None,
    )
    typer.echo(
        f"{counts['tp']} TP, {counts['fp']} FP, {counts['ambiguous']} ambiguous, "
        f"{counts['common']} common/artefact -> {out}"
    )


@app.command()
def train(
    labeled: list[Path] = typer.Argument(..., help="Labeled feature TSV(s) from `svengers label`"),
    out: Path = typer.Option(..., help="Output model directory"),
    model_version: str = typer.Option("v1", help="Version tag written to the manifest"),
    training_data: str = typer.Option("", help="Free-text provenance for the manifest"),
    allow_constant_features: bool = typer.Option(
        False, "--allow-constant-features",
        help="Train even if a feature has no variance (default: refuse — a constant feature usually means broken extraction, as lcr_ovl was through v5)",
    ),
    neutralize: list[str] = typer.Option(
        [], "--neutralize",
        help="NAME=VALUE: pin a feature to a constant at training and scoring (e.g. wave_score=-1; see filter/model.py)",
    ),
) -> None:
    """Train the calibrated DEL/DUP filter models (HistGB + isotonic, chrom-CV)."""
    from .train.train import train_models

    neutral = {}
    for item in neutralize:
        name, _, value = item.partition("=")
        neutral[name.strip()] = float(value)
    manifest = train_models(
        labeled, out, model_version, training_data,
        allow_constant_features=allow_constant_features, neutral_features=neutral,
    )
    for svtype, metrics in manifest["metrics"].items():
        typer.echo(f"{svtype}: PR-AUC(OOF) {metrics['pr_auc_oof']}, n={metrics['n']}")
    typer.echo(f"models -> {out}")


model_app = typer.Typer(help="Filter model files: portable export and verification")
app.add_typer(model_app, name="model")


@model_app.command("export")
def model_export(
    model_dir: Path = typer.Argument(..., help="Model directory with pickled models (joblib)"),
    out_dir: Path = typer.Argument(..., help="Output model directory (may be MODEL_DIR)"),
    drop_pickles: bool = typer.Option(
        False, "--drop-pickles", help="Do not copy the joblib pickles to OUT_DIR"
    ),
) -> None:
    """Convert pickled filter models to the portable format (numpy arrays + JSON).

    Needs scikit-learn 1.7 to read the pickles; refuses to write anything unless
    the portable models give the pickles' probabilities bit for bit."""
    from .filter.model import export_model

    manifest = export_model(model_dir, out_dir, keep_pickles=not drop_pickles)
    for name, digest in manifest["files"].items():
        typer.echo(f"{digest}  {name}")
    typer.echo(f"portable model -> {out_dir}")


@model_app.command("verify")
def model_verify(
    model_dir: Path = typer.Argument(..., help="Model directory"),
) -> None:
    """Check a model directory: sha256 of its files, and the portable models
    against the pickles when both are there (needs scikit-learn)."""
    from .filter.model import verify_model

    try:
        report = verify_model(model_dir)
    except ValueError as e:
        typer.echo(f"FAILED: {e}", err=True)
        raise typer.Exit(1) from e
    typer.echo(f"{len(report['files'])} files match manifest.json; loads as {report['format']}")
    if "pickle_check" in report:
        typer.echo(f"portable vs pickle: {report['pickle_check']}")


# exit status of a run whose worker process died: 128 + SIGKILL, what an
# out-of-memory kill of the whole task gives, so a scheduler retry rule keyed
# on resource exit codes also retries it with more memory
EXIT_WORKER_KILLED = 137


def run() -> None:
    """Console entry point: ``app`` with a worker killed (in practice by the
    memory limit) reported as exit status 137 instead of a Python error (1)."""
    from concurrent.futures.process import BrokenProcessPool

    try:
        app()
    except BrokenProcessPool as e:
        logging.getLogger("svengers").error(
            "a worker process died (%s): most likely killed for exceeding the memory limit", e
        )
        sys.exit(EXIT_WORKER_KILLED)


if __name__ == "__main__":
    run()
