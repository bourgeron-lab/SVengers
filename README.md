# SVengers

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24308195.svg)](https://doi.org/10.5281/zenodo.24308195)

**SVengers** is a germline copy-number variant caller (deletions and duplications), which
also calls inversions (v2.7), for short-read whole-genome sequencing, built for
**specificity** at cohort scale.

SVengers was called Vedette up to v1.16; the `vedette` command remains as an alias.

It combines read depth, discordant pairs, split reads (including "hidden" splits recovered
from soft clips), insert-size shifts and B-allele frequency per sample, filters the calls
with a calibrated machine-learning score, then re-genotypes every cohort site in every
sample and reads the result through the pedigree: inheritance, de novo candidates,
chromosomal mosaics, sex-chromosome karyotypes, and an HTML report with one interactive
page per family.

- **One CRAM pass per sample.** Calling writes a compact, schema-versioned
  [Zarr](https://zarr.dev) *evidence store* (~100 MB per genome). Filtering, cohort
  re-genotyping, mosaic scanning, karyotyping and QC all read the store and never touch
  the CRAM again.
- **Tiered filtering.** Hard filters, then a calibrated gradient-boosting score (`SQ`,
  phred-scaled probability that the call is real), then cohort metrics (recurrence,
  Hardy-Weinberg, carrier fraction, copy-number consistency), all sex-aware on chrX/chrY.
- **Built for families.** Mendelian consistency, transmission and de novo quality on
  trios, with X- and Y-linked inheritance, and guards against technically atypical genomes
  (carrier load, de novo excess, wavy coverage).
- **Scales from one genome to thousands**, through a Nextflow wrapper on SLURM; the
  cohort stages use every allocated core.

Status: **v2.8.0** (tandem-duplication junctions fixed, duplications pass from 300 bp;
deletions unchanged bit for bit since v2.6.0, inversions since v2.7.0), in production
at the GHFC lab (Institut Pasteur) on cohorts of 300 to 2,700 genomes. Not on PyPI or
Bioconda; install from source (below).

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [How it works](#how-it-works)
  - [Pipeline overview](#pipeline-overview)
  - [1. Calling (`svengers call`)](#1-calling-svengers-call)
  - [2. Filtering (`svengers filter`)](#2-filtering-svengers-filter)
  - [3. Merging (`svengers merge`)](#3-merging-svengers-merge)
  - [4. Re-genotyping (`svengers genotype`)](#4-re-genotyping-svengers-genotype)
  - [5. Cohort metrics (`svengers cohort-filter`)](#5-cohort-metrics-svengers-cohort-filter)
  - [6. Pedigree annotation (`svengers ped-annotate`)](#6-pedigree-annotation-svengers-ped-annotate)
  - [7. Chromosomal mosaics (`svengers mosaic`)](#7-chromosomal-mosaics-svengers-mosaic)
  - [8. Translocations, inversions and terminal losses (`svengers bnd`)](#8-translocations-inversions-and-terminal-losses-svengers-bnd)
  - [9. Sex-chromosome karyotype](#9-sex-chromosome-karyotype)
  - [10. Report and family pages (`svengers report`)](#10-report-and-family-pages-svengers-report)
- [Building your own panel of normals](#building-your-own-panel-of-normals)
- [Filter models](#filter-models)
- [Benchmark](#benchmark)
- [Commands](#commands)
- [Outputs and file formats](#outputs-and-file-formats)
- [Configuration](#configuration)
- [Parallelism and resources](#parallelism-and-resources)
- [Known limitations](#known-limitations)
- [Development](#development)
- [Citation and license](#citation-and-license)

## Installation

SVengers is a Python package (src layout, CLI `svengers` built with
[typer](https://typer.tiangolo.com)). It runs on Python 3.12 (`pyproject.toml` accepts
≥ 3.11) with pysam, numpy, scipy, numba, zarr, scikit-learn, typer and intervaltree;
pyBigWig is needed to read the population-coverage track, matplotlib for the report and
benchmark figures. The conda/micromamba environment in `containers/environment.yml` lists
all of them.

Installing from source compiles a Cython extension (`svengers.extract._cscan`, the
compiled part of the CRAM scan) against pysam's C API: it needs a C compiler, Cython and
setuptools (pinned in `pyproject.toml`, `[build-system]`), and pysam at build time. The
extension is required (no pure-Python fallback) and is tied to the pysam it was compiled
against: importing it with another pysam version stops with a message asking to rebuild.
`containers/build-environment.yml` adds the build tools to a conda environment, and
`--no-build-isolation` compiles against that environment's pysam:

```bash
git clone https://github.com/bourgeron-lab/SVengers.git
cd SVengers
micromamba create -n svengers -f containers/environment.yml
micromamba install -n svengers -f containers/build-environment.yml   # compiler, Cython
micromamba run -n svengers pip install --no-build-isolation -e .     # or -e ".[bigwig,dev]"
micromamba run -n svengers svengers --help
```

With uv, `uv sync` (or `uv run svengers ...`) builds it with the system compiler
(Xcode command-line tools on macOS, gcc on Linux) against the pysam of `uv.lock`
(`tool.uv.build-constraint-dependencies` in `pyproject.toml`).

On linux-64, `containers/environment.linux-64.lock` pins the exact packages the container
and CI use (`micromamba create -n svengers -f containers/environment.linux-64.lock`, then
`micromamba install -n svengers --freeze-installed -f containers/build-environment.yml`
and `pip install --no-deps --no-build-isolation -e .`); `containers/lock.sh` regenerates
it after a change to `environment.yml`. The build tools stay out of the lock and out of
the runtime images: the Dockerfile and the Apptainer definition compile the wheel in a
builder stage and install it over the lock.

A dedicated environment is recommended: the CLI and the Nextflow wrapper call the
`svengers` executable of that environment (`params.svengers_bin`).

Containers: every release is published as `ghcr.io/bourgeron-lab/svengers:<version>` (and
`:latest`), with the filter model in `/opt/svengers/models/v15` and the generic GRCh38
config in `/opt/svengers/configs/grch38.toml`; mount the resource directory built by
`workflows/build_grch38_resources.sh` ([docs/RESOURCES.md](docs/RESOURCES.md)).

```bash
docker pull ghcr.io/bourgeron-lab/svengers:latest
apptainer pull svengers.sif docker://ghcr.io/bourgeron-lab/svengers:latest
```

The recipes are `containers/Dockerfile` (`docker build -f containers/Dockerfile -t
svengers:latest .`) and `containers/svengers.def` (Apptainer/Singularity), both built from
the repository root.

Training and benchmarking (not needed to call) additionally use
[Truvari](https://github.com/ACEnglish/truvari): `pip install truvari`.

### Reference data

SVengers is set up for **GRCh38** with `chr`-prefixed contigs (calling covers chr1-22, chrX,
chrY by default; the pseudo-autosomal coordinates used for inheritance are GRCh38's). You
need:

| resource | used by | notes |
|---|---|---|
| reference FASTA + `.fai` | call, merge, label, bench | required |
| exclusion BED | call (bin mask), filter | e.g. the CNVnator 100 bp GRCh38 exclusion list |
| segmental-duplication BED | filter, report | e.g. UCSC genomicSuperDups |
| low-complexity / self-chain BED | filter, report | |
| population-coverage SD bigWig | filter (feature `popcov_stdev`) | optional, e.g. ClinSV's `popCovStdev.bw` |
| Ensembl GFF (bgzip + tabix) | report (gene column) | optional |
| GeneTrek NDD gene table (TSV) | report (impact score) | optional, not distributed here |

None of these files, and no panel of normals, ship with the repository. The exact files the
published results were produced with (sources, recipes, checksums, licences, and what a
missing track costs) are listed in [docs/RESOURCES.md](docs/RESOURCES.md);
`workflows/build_grch38_resources.sh` rebuilds them and `configs/grch38.toml` points at
them. GC content and N fraction per bin are computed from the FASTA on first use and
cached in the `--resources` directory.

## Quick start

### One sample

```bash
# 1. call: CRAM -> raw calls (VCF) + evidence store
svengers call --sample S1 --cram S1.cram --snv-vcf S1.snv.vcf.gz \
    --config my_site.toml --resources svengers_resources/ \
    --pon my_pon.zarr --out-dir out/S1

# 2. filter: hard filters + calibrated SQ score
svengers filter out/S1/S1.svengers.vcf.gz --store out/S1/S1.evidence.zarr \
    --model-dir models/v15 --config my_site.toml --out out/S1/S1.filtered.vcf.gz

# 3. optional: chromosomal-scale mosaic segments, from the store alone
svengers mosaic out/S1/S1.evidence.zarr --out out/S1/S1.mosaic.tsv
```

On a run (`samples/<S>/` directories), `svengers bnd --run-dir out --fasta ref.fa
--pedigree fam.ped` adds the translocation and inversion junctions and the mechanism of
terminal losses ([section 8](#8-translocations-inversions-and-terminal-losses-svengers-bnd));
the Nextflow workflow runs it before the report, with its `--pedigree` (`--bnd false` to skip; it needs the `filter` step in
the same run).

- `my_site.toml` holds your reference paths (see [Configuration](#configuration)); the
  default threshold, SQ ≥ 5, is the operating point of the shipped model.
- `--pon` is optional but is what production runs use; you have to build the panel
  yourself ([Building your own panel of normals](#building-your-own-panel-of-normals)).
- B-allele frequency comes from `--snv-vcf` (single-sample VCF of biallelic SNVs with
  `FORMAT/AD`; PASS or unfiltered sites with depth ≥ 8, `FORMAT/DP` when given, else the sum
  of `AD`; no QUAL threshold) or `--vaf-bedgraph`. Without either, the BAF channel is
  empty: the HMM, the genotyper, the large-duplication rescue, the mosaic scan and the
  karyotype all lose their allelic evidence.
- Smoke test: add `--contig chr20` to `call` (about a minute on the fast path).
- `--evidence-store OLD/S.evidence.zarr` (v2.2) re-calls a genome from the junction
  evidence of an earlier store instead of scanning the CRAM again (depth and BAF from the
  tracks, as on the fast path): same calls as a CRAM run of the same code, ~8 min per
  genome. Use it to re-call a cohort after a change to segmentation or the panel. Since
  3.0 the re-call reads the read length the scan stored (schema 0.8; 150 before, and for
  older stores).

**Fast path.** If your pipeline already produces a 1 kb depth track and a per-site VAF
track, pass them with `--depth-bedgraph` / `--vaf-bedgraph` alongside the CRAM: depth and
BAF are then read from the tracks, and the CRAM is scanned for junction evidence only.
Without a CRAM, calling is depth + BAF only. Our production tracks are
`mosdepth -n -m -x -Q 40 --by 1000` (median depth per 1 kb bin, bgzipped and tabix-indexed)
and DeepVariant 1.9 sites with `FILTER=PASS`, `QUAL ≥ 30`, `DP ≥ 10`, written as a
tabix-indexed bedgraph `chrom  pos0  pos0+1  vaf`. A second depth track at every MAPQ,
`mosdepth -n -m -x -Q 0 --by 1000` (`<ID>.by1000.q0.bedgraph.gz`), goes to
`--depth-allmq-bedgraph` and becomes the store's `depth_allmq`; without it the scan counts
all-MAPQ read starts per 1 kb bin instead. mosdepth writes a row for every contig of the
alignment header, so a depth bedgraph with no row for a contig being called is of another
reference or truncated, and stops the run (before 3.0 it was read as zero depth: a missing
chrX made a whole-chromosome loss and a male karyotype); `--contig` restricts the contigs
called.

The `QUAL ≥ 30` of that track is a mistake for BAF: DeepVariant 1.9 gives many true
heterozygotes a lower QUAL. On chr20, an ordinary 39× genome keeps 44k of its 56k PASS
heterozygotes, and old or deep genomes (≥ 60×) as few as 1.6k of 32k; the ones dropped have a
median VAF of 0.50. `svengers baf` rewrites the BAF of existing stores from the DeepVariant VCF
(PASS biallelic SNVs, `DP ≥ 10`, no QUAL threshold) in about a minute per genome, without the
CRAM; the previous arrays stay as `<contig>/baf_track/`:

```bash
svengers baf runs/C1/samples/S1/S1.evidence.zarr --vcf S1.deepvariant.vcf.gz
svengers baf --manifest stores_vcfs.tsv --jobs 8     # store<TAB>vcf per line
```

Only the stores change. The BAF features of the per-sample calls (`BAFN`, `BAFDEV`, used by
the filter model) were computed at calling time and stay as they are; the karyotype, mosaic
scan and tensors read the new BAF. Cohort genotyping (`svengers genotype`) keeps reading the
original one (`baf_track`) unless `[genotype] rewritten_baf = true`: its likelihood counts every
het inside a deletion as a mismap, and in paralogous loci the rewritten BAF has ~20 hets per kb,
which turned carriers of common deletions into 0/0 and made de novo calls (chr12 of
dataset_paper: 3,025 de novo with the original BAF in production, 3,653 with the rewritten one). `svengers regenotype
S1.svengers.vcf.gz --store S1.evidence.zarr --out S1.regeno.vcf.gz` recomputes the store-derived
fields of the calls (GT, GQ, CN, CNQ, RD, BAFN, BAFDEV; junction support and source kept) for
the filter to be re-run; on stores whose BAF was not rewritten it reproduces the calling-time
values (GT, CN, BAFN identical on 44,895 calls of two genomes, GQ on all but 2).

### A cohort with Nextflow

The Nextflow wrapper in `workflows/nextflow/` runs every step on SLURM from a sample
manifest and a 6-column pedigree.

1. **Manifest.** A TSV with header
   `sample_id  cram  batch  sex  depth_bedgraph  vaf_bedgraph` (the last two may be empty).
   `svengers manifest discover` builds one by walking a samples directory, but only knows
   the GHFC layout (`--layout ghfc`); elsewhere write it yourself and check it with
   `svengers manifest validate`. A `sample_id` given twice stops the workflow before any
   job (it ran twice and published over itself).
2. **Pedigree.** `family_id  sample_id  father_id  mother_id  sex  phenotype`, header
   optional, missing parents as `0`, `-9`, `NA`, `.` or empty, sex `1`/`2`/`0` (`1.0`/`2.0`,
   `M`/`F` and `male`/`female` are accepted, here and in the manifest). A parent that is the
   individual itself, or one sample given as both father and mother, is dropped with a
   warning; a father of female sex or a mother of male sex is kept, with a warning.
3. **Site parameters.** Edit `workflows/nextflow/nextflow.config` (or pass `--param value`
   or `-params-file`): `svengers_bin`, `svengers_config` (`vedette_bin`, `vedette_config`
   before v2.0, still accepted), `resources_dir`, `fasta`, `pon`,
   `model_dir`, and for the report `genes_gff`, `ndd_tsv`, `clingen_genes`, `clingen_regions`, `segdup_bed`, `lcr_bed`,
   `low_quality_prefixes`. The values in the repository point to the GHFC cluster and must
   be replaced; the SLURM profiles (`slurm`, `slurm_common`) name GHFC partitions.
4. **Run.**

```bash
cd workflows/nextflow
nextflow run main.nf -profile slurm \
    --manifest cohort.manifest.tsv --pedigree cohort.pedigree.tsv \
    --outdir results/cohort --cohort_name "My cohort" \
    --steps call,filter,merge,genotype,cohort,ped,report \
    --family_events true --events_pass_only true -resume
```

`launch_driver.sh` wraps the same command for a detached driver (`setsid nohup … &`) with
the Java and Nextflow versions pinned for the GHFC cluster; adapt its paths before use.
A `local` profile runs everything on one machine for smoke tests (`--contigs chr20`).

`--steps` must be a prefix of `call → filter → merge → genotype → cohort → ped → report`
(default: `call,filter`), or start at `filter` with `--calls_dir` pointing at published
calls (`<dir>/<S>/<S>.svengers.vcf.gz`, or `<S>.vedette.vcf.gz` for calls made before
v2.0, + `<S>.evidence.zarr`): the re-filter path after a
model update; those are symlinked into `<outdir>/samples/<S>/`, where the report reads
the stores. `ped` requires `--pedigree`; `report` runs after `ped`. Other parameters:
`--known_sites` (reference cohort VCF for `CommonRef`), `--artifact_bed`,
`--family_workspaces` (per-family VCF subsets, default `true`; disable on 1000+-family
cohorts), `--family_events`, `--events_pass_only` (needed at cohort scale), `--mosaic`
(default `true`), `--publish_mode` (`link` by default; `copy` across filesystems).

A plain SLURM-array alternative for call + filter is in `workflows/slurm/`.

## How it works

### Pipeline overview

```mermaid
flowchart LR
    subgraph sample["per sample"]
        CRAM["CRAM<br/>(+ depth / VAF tracks)"] --> CALL["call"]
        PON[("panel of normals")] -.-> CALL
        CALL --> VCF["raw VCF"]
        CALL --> STORE[("evidence store<br/>Zarr")]
        VCF --> FILTER["filter<br/>hard filters + SQ"]
        STORE --> FILTER
        STORE --> MOSAIC["mosaic"]
    end
    subgraph cohort["cohort"]
        FILTER --> MERGE["merge<br/>sites"]
        MERGE --> GENO["genotype<br/>every site x every store"]
        STORE --> GENO
        GENO --> CF["cohort-filter<br/>AF, HWE, artefacts"]
        CF --> PED["ped-annotate<br/>Mendel, de novo"]
        PED --> REPORT["report<br/>HTML + family pages"]
        MOSAIC --> REPORT
        STORE --> REPORT
    end
```

Architecture rules that hold throughout:

- the **evidence store is the contract** between `call` and every later stage: downstream
  stages never re-read a CRAM, and any change to the store's arrays or attributes bumps
  its schema version;
- the **feature schema** of the filter is append-only, and each trained model pins its
  hash;
- **copy ratio is normalized to the diploid autosomal median**: a normal autosome sits at
  1.0, a male chrX at 0.5; copy-number states are absolute integers;
- positions are **0-based half-open** internally; conversion happens only at VCF output;
- **calling is permissive** (depth-only calls are kept), and specificity is the job of the
  filter stage: hard filters, then the calibrated score, then cohort metrics.

### 1. Calling (`svengers call`)

**Evidence extraction.** With a CRAM, one coordinate-sorted pass per contig (contigs in
parallel worker processes) collects, from primary non-duplicate reads:

- binned depth (read-start counts per 100 bp bin, MAPQ ≥ 1) when no depth track is given;
- discordant pairs (MAPQ ≥ 10), classed DEL-like (fragment length, `TLEN`, beyond μ + 4σ;
  before 3.0 the start-to-start span, about one read length shorter, was compared), DUP-like
  (everted), INV-like or inter-contig, after fitting the insert-size model on 1 M proper
  pairs sampled in 200 windows spread over the genome (before 3.0: the first pairs of the
  file, the start of chr1). The store keeps every DEL-like pair; the caller and the cohort
  genotyper count those whose fragment exceeds a bound set per library (store attribute
  `pe_del_bound`): μ + 4σ, raised until the strays of the insert distribution's tail are
  rare within one pair-cluster window (`[breakpoint] pe_del_stray_per_gap`, 0.04 per
  μ + 3σ). A wide library makes many more strays: HG002's (σ 168) gets μ + 5.1σ, the
  dataset_paper and Platinum ones (σ 71-89) μ + 4.1-4.5σ;
- soft clips ≥ 15 bp with mean base quality ≥ 10, with their sequences;
- CIGAR deletions ≥ 30 bp (operations closer than 30 bp within a read are summed): the
  main evidence for 50-300 bp deletions, which aligners align through rather than clip;
- a local insert-size track (mean template length per 100 bp bin).

With the fast path, depth comes from the 1 kb bedgraph instead. BAF comes from the VAF
track or the SNV VCF.

The per-read loop of this pass is compiled (Cython, `svengers.extract._cscan`, 2.2-3x
faster than the Python loop it replaced). The Python loop stays as its reference, with the
same evidence bit for bit: `[extract] scan_engine = "python"` in the configuration, or
`svengers call --scan-engine python`, runs it (for checks and debugging; slower).

**Bin mask and GC correction.** Bins with more than 10 % N, or more than half covered by
the exclusion BED, are masked. Depth is GC-corrected with a multiplicative factor per
2 %-GC stratum (median depth of the stratum against the global median, fitted on unmasked
autosomal bins), then divided by the median corrected autosomal depth: the **copy ratio**,
1.0 for two copies.

**Sex inference and karyotype.** Without a panel of normals, the median ratio of chrX and
chrY sets the baseline ploidy: a sample is male if chrX < 0.75 or chrY > 0.25. Men get
ploidy 1 on chrX and chrY, women 2 on chrX and 0 on chrY (not called). With `--pon`, the
baseline comes from the measured sex-chromosome karyotype instead (section 9: copy number
on the panel's sex-informative bins, X heterozygosity, BAF): XXY gets chrX 2 / chrY 1, XXX
chrX 3, XYY chrY 2, X0 chrX 1 / chrY 0; an intermediate or unreadable karyotype keeps the
threshold rule. The threshold rule read an XXY as a man and an XXX as a woman, and their
extra X came out as ~170-240 fragmented chrX calls while a deletion of one X was missed.
**Pseudo-autosomal regions.** GRCh38 hard-masks the chrY PARs, so a man's chrY PAR reads map
to chrX: chrX's PARs carry the chrX and chrY copies together (two in a man and a woman,
three in an XXY, one in an X0), and the HMM and both genotypers read them at those copies
(before 3.0 a man's PARs were read at one copy, and a heterozygous deletion there fell
halfway between states). With `--pon` the stored ratio of a man's PARs stays at the male
profile's level (0.5, as the rest of his chrX) and is doubled where it is read.
**Whole autosomes** at 1 or 3 copies get their own baseline too: ≥ 85 % of the
chromosome's 1 Mb windows (≥ 20 informative, uncovered gaps skipped) at the same integer
copy number, confirmed by the BAF (median |BAF − 0.5| > 0.12 over ≥ 200 heterozygous sites
for three copies; a heterozygous-site rate < 0.15 × the genome's for one). A trisomy 12
went from 128 fragment DUPs to 13 PASS DUPs on chr12, and its deletions came back (93 ->
118 PASS DEL), a trisomy 21 lost its 15 fragments of 0.3 to 11 Mb; on 87 genomes the check found the two known trisomies (12 and 21) and
nothing else. A depth gain without the BAF of three copies (a wave, a GC bias) or over
part of a chromosome keeps the diploid baseline; the trisomy itself is reported by the
mosaic scan (constitutional anomalies). The ploidy map, `karyotype` and `aneuploidies`
are written to the store, where re-genotyping, the panel of normals and the cohort stages
find them.

**Wave QC.** Some libraries carry megabase-scale coverage oscillations that survive GC
correction. SVengers measures them per genome: the copy ratio is cut into 10 Mb windows
(half-overlapping), each window is linearly detrended, and the score is the fraction of its
spectral energy at periods ≥ 200 kb; median over windows per contig, mean over contigs.
The warning threshold, **0.128**, was calibrated on 592 genomes against an independent
wave detector (AUC 0.946; `docs/wave_qc_validation.md`). Wavy genomes fragment
the HMM, flood the split-read recovery and carry more false calls; the score is stored,
shown in the report and used by its guards. It is measured on the depth as sequenced,
before any panel of normals (every threshold is calibrated on it); with a panel, the
corrected depth is scored too (`wave_score_pon`).

**Wave correction (`svengers pon wave`).** A wave is a property of the whole genome: a
few coefficients on megabase-scale patterns that the genomes of a cohort share (library
batches following regional GC content and replication timing). A panel of normals can
carry those patterns as a *wave basis*: the leading components of a genome-wide SVD of
the panel genomes' 100 kb depth profiles. A call with such a panel fits the genome's
coefficients on its euploid autosomes (`[segment] pon_wave_k` components, 10 by default;
Huber then Tukey biweight least squares) and divides the fitted wave, interpolated to the
depth bins, out of every contig, chrX and chrY included, before the panel's per-bin
normalisation. The coefficients are kept in the store (`wave_coeffs`), and `depth_gc`
remains the depth before both corrections.

A copy-number variant cannot be absorbed: ten coefficients fitted over 26,000 autosomal
bins do not follow one locus; the sex chromosomes and the bins of common CNVs are
corrected but never fitted; and when the basis is built, the bins of a contig are
regressed on scores taken from the other contigs, so a CNV shared by panel genomes is
seen as an outlier and not as a pattern. Validation: [docs/wave_basis.md](docs/wave_basis.md).

**Wave QC (`svengers wave-qc`).** One row per genome, for sample QC dashboards: the
wave score before and after the correction (`wave_score`, `wave_score_corrected`), the
robust SD of the 100 kb profile before and after it (`noise100_*`), the amplitude of the
fitted wave, and what the wave follows. The profile before correction (CNV bins of
|log2| > 0.3 left out) is regressed on regional GC and on replication timing
(`reference.replication_timing`, built by `workflows/build_grch38_resources.sh` step 6),
alone and jointly; `cause` is `none` (no wave), `gc`, `replication_timing` (early
regions covered more: proliferating cells, LCL), `replication_timing_reversed` or
`unexplained`. `--tracks-dir` writes the fitted wave as a 100 kb bedGraph
(`<sample>.wave.bedgraph.gz`, log2 of the factor) for tools outside SVengers (coverage
tracks, WisecondorX). A call with a basis keeps its row in the store (`wave_qc`); the
pipeline's CALL step writes `<sample>.wave_qc.tsv` and the track, and the run's
`wave_qc.tsv`.

**Panel-of-normals normalization (`--pon`).** Two modes (`[segment] pon_mode`):

- **`variance`** (GHFC configuration since v2.2; needs a panel built by
  `svengers pon build` >= 2.2, PoN schema 0.2 or 0.3). Per bin and sex stratum the panel
  stores the centre and spread of the founders at the expected copy number (the
  reference group: 1.0, or 0.5 on a male chrX/chrY), not their median, so a common
  deletion whose non-carriers are a minority does not move it. Each bin's ratio is
  divided by that centre; a bin is masked only when fewer than 20 % of the founders
  form a reference group or fewer than 80 % sit at an integer copy number (a spread-out
  depth, not a CNV). Elsewhere the group's relative spread, in excess of the contig's
  typical spread (the founders' own sampling noise, already in the model), enters the
  HMM and genotyper depth likelihoods as extra variance: polymorphic bins stay callable
  instead of being masked. Bins where GRCh38 carries the minor allele (most founders
  deleted, at integer states of the reference scale) are read against the reference,
  and calls there are annotated `INFO/REFMINOR`. On HG002's fast path, DEL F1 rises
  from 0.565 to 0.705 at 1-10 kb and from 0.370 to 0.706 at 10-100 kb
  ([docs/MODEL.md](docs/MODEL.md#hg002-in-the-cohort-fast-path)).
  `pon_spread_excess = false` adds the whole spread (more damping of coverage waves,
  less recall). A schema 0.1 panel given with `variance` is read in mask mode.
- **`mask`** (built-in default, the only mode before v2.2). Each bin's ratio is
  divided by the panel's per-bin median; bins where the panel is too variable
  (MAD > 0.30 × median) or systematically low (median < 0.25 × baseline) are masked.
  If the panel carries SVD components (`pon build --denoise-k`), the sample's
  projection onto them is removed as well. Since 3.0 the coefficients are fitted on the
  sample's log-ratio centred on the panel mean (PoN schema 0.3 `svd_mean`; a 0.2 panel
  has none and is not centred), by least squares over its bins that are neither
  masked nor at zero depth, so its own homozygous deletions and dropouts (log2 of
  10⁻³ = −10 before) no longer drive them; `[segment] pon_svd_robust = true` fits them
  by Huber IRLS, which also resists large heterozygous CNVs. Variance mode never uses
  the SVD.

In both modes the sex-stratified profile is used on chrX/chrY (the male profile for one
X, the female one for two or more) and the ratio is brought back to that profile's level
(0.5 on the male chrX/chrY, 1.0 on the female chrX and the autosomes); the HMM then reads
the result against the contig's own ploidy, so an XXX chrX at 1.5 is three copies, not a
gain. This divides out residual systematic bias the GC model cannot see (mappability,
reference artefacts, batch effects, coverage waves). See
[Building your own panel of normals](#building-your-own-panel-of-normals).

**CN-HMM segmentation.** Per contig, an HMM with integer states CN 0-5 (5 = "≥ 5") runs on
the copy ratio:

- depth emission: Gaussian around CN/2 with variance growing with the mean, σ fitted per
  sample from bins near the diploid level;
- BAF emission (weight 1.0, `segment.baf_weight`): beta-mixture likelihood of clear
  heterozygous sites (VAF 0.15-0.85) under each CN (CN 2 at 1/2, CN 3 at 1/3 and 2/3, …;
  a clear heterozygous site contradicts CN ≤ 1), capped at 3 sites' weight per bin;
- masked bins are uninformative (equal emission), so segments run through gaps;
- same-CN segments split by a short interruption (≤ 3 bins and ≤ 5 % of the shorter side,
  mean ratios within 0.15: one outlier bin, or the 2 kb CN0 of a common deletion on the
  remaining allele) are joined; calls made before this existed (v1.12.0) are joined the same
  way by `svengers filter`, depth-only pieces only (never a junction-supported call nor a
  mostly masked `MaxN` piece), tagged `BRIDGED`;
- transition probability 1e-8 per bin; Viterbi path, forward-backward posteriors.

Non-baseline segments become depth candidates, tagged `NoEvidence` (< 3 bins), `MaxN`
(> 70 % masked) or `LowPosterior` (mean posterior < 0.90, over the unmasked bins) without
being dropped. Masked bins at either end of a segment are trimmed off (v2.2), and its
CIPOS/CIEND widened by as much: a deletion flanked by segmental duplications keeps its
informative core instead of extending into bins that carry no depth evidence.

**Junction evidence.**

- *Discordant pairs* are clustered (≥ 3 pairs) into imprecise junctions, refined to base
  pairs by split-read pileups (≥ 2 clipped reads within 5 bp). For a tandem duplication
  (everted pairs) the start breakpoint carries left clips and lies at most 20 bp inside the
  outermost everted read, the end breakpoint right clips (v2.8; before, it looked for the
  deletion's clip sides in windows reaching into the copy, which gave junctions too short
  or inverted under 1 kb); everted pairs less than 20 bp apart are read-through artefacts
  and are left out.
- *CIGAR deletions* shared by ≥ 3 reads form junctions of their own.
- *Hidden split reads.* A soft-clipped read is half of a split read whose other half the
  aligner dropped. The longest clips of each pileup (≥ 20 bp, up to 3) are realigned
  against the local reference (± 2 kb) with a fit alignment written in numba (no external
  aligner); concordant hits (≥ 2, identity ≥ 0.85) give a base-pair junction, and the
  direction of the hit gives the type: forward → deletion, backward → tandem duplication.
  This recovers tandem duplications **smaller than the insert**, which produce no everted
  pairs. Junction micro-homology is measured on the reference (`HOMLEN`). The number of
  alignments per contig is capped (150,000) so that wavy genomes cannot run for days.
- *Insert-size shift.* Pairs spanning a deletion shorter than the insert are individually
  concordant but collectively stretched. Runs of ≥ 3 bins whose local mean insert has
  z ≥ 3.5 (≥ 10 spanning pairs) become `SOURCE=INSERT` deletion candidates with wide
  confidence intervals, pre-genotyped heterozygous.

**Reconciliation.** A depth segment matched by a junction of the same type (within
max(2 bins, 10 % of the larger of the two sizes), widened by any masked bins trimmed off
the segment's ends) takes the junction's coordinates (`SOURCE=BOTH`, precise
when both ends have split reads). A junction alone is kept up to 10 kb
(`SOURCE=JUNCTION`); a duplication junction made of everted pairs only, without split-read
or CIGAR support, is discarded (on HG002, 37,689 false for 74 true). A segment alone stays
an imprecise `SOURCE=DEPTH` call. Junctions longer than 20 Mb are ignored; the minimum
reported size is 50 bp.

**Genotyping.** Every candidate is genotyped by one likelihood combining the copy ratio
(Gaussian, depth weight capped so megabase events do not saturate), junction-read counts
(negative binomial, overdispersion 0.75) and BAF (beta mixture over the expected allelic
ratios). It returns GT, GQ, the
most likely integer CN and its posterior (CNQ). Where the sample has one copy (a man's
chrX outside the PARs, his chrY) the genotypes are 0 or 1 copy of the variant allele,
written haploid in the sample's VCF (`0`, `1`; before 3.0 `0/0` and `1/1`, which read as two
alleles), the inversions and insertions included; `filter` writes them so whatever the call
VCF had, and the genotype tables keep the pair (`1/1`, `nalt` 2). For events of at least one bin, the integer CN reads each
edge bin as a mix of the event and the flanks' copy number (median of 5 unmasked bins on
each side) in proportion to the part of the bin the event covers: read on whole bins, a
1.7 kb homozygous deletion inside a heterozygous one came out CN 1, and a heterozygous
deletion that size CN 2.

The genotype prior (heterozygous 1e-4, `genotype.het_prior`) outweighs the two or three
junction reads of a small event on a genome sequenced at 30x: about 1,200 PASS calls per
genome came out 0/0, most of them true (on HG002, 76 % of those under 300 bp and 94 % of
those of 300 bp-1 kb). Since v2.5, `filter` gives a PASS call genotyped 0/0 its most likely
non-reference genotype instead, conditional on the event being real (`INFO/NONREF_GT`;
`filter.pass_nonref_gt`). On HG002 (fast path), the exact genotype of the PASS deletions
matched to GIAB v5.0q goes from 43 % to 65 % right (29 % to 66 % under 300 bp).
Such calls also nominate cohort sites, and a site that only they nominate is mostly noise:
on dataset_paper (2,670 genomes, v3.0), a child carrying one violates Mendelian
inheritance in 58 % of trios (50 bp-1 kb; 25 % for the sites nominated by calls with their
own non-reference genotype at 300 bp-1 kb), so `cohort-filter` flags them `ForcedOnly`
(22,434 of the 69,588 PASS DEL sites, 2,960 of 17,088 DUP). Letting the cohort's
Hardy-Weinberg posterior decide those genotypes instead doubled the PASS DEL sites: with
the weak nominators at 0/0, too few carriers' clips are left for `UnverifiedJunction`.
On Platinum the forced calls are scored whatever their genotype (Truvari counts 0/0 calls
unless `--no-ref` is set), so neither changes the benchmark.

**Evidence store.** Everything later stages need is written to `<S>.evidence.zarr`
(schema 0.8; 0.1-0.7 are still read):

```
/                          attrs: schema_version, sample, reference_id, bin_size,
                                  mean_depth, depth_mad, coverage, ploidy{contig},
                                  karyotype, karyotype_note, aneuploidies{contig},
                                  insert_mu, insert_sigma, insert_n_pairs, depth_source,
                                  wave_score, wave_by_contig, wave_score_pon, pon,
                                  read_length, complete, ...
<contig>/depth_raw         float32[n_bins]   raw binned depth
<contig>/depth_corr        float32[n_bins]   GC- (and PoN-) corrected depth
<contig>/depth_gc          float32[n_bins]   GC-corrected depth before the PoN (calls
                                             with --pon only, svengers >= 3.0)
<contig>/mask              bool[n_bins]      bins excluded from depth modelling
<contig>/baf/{pos,vaf,dp}                    per-site B-allele fraction (attr baf_source)
<contig>/baf_track/{pos,vaf,dp}              the BAF before `svengers baf` rewrote it
<contig>/pe/{pos1,pos2,mate_tid,orient,mapq} discordant pairs (+ strand, mate_mapq)
<contig>/sr/{pos,side,mapq,cliplen,seq_*}    soft clips and their sequences
<contig>/cig/{pos,svlen}                     large CIGAR deletions (+ end, net)
<contig>/cig_ins/{pos,len,seq_*}             large CIGAR insertions and their bases
<contig>/oea/{pos,strand,mapq}               one-end-anchored reads (mate unmapped)
<contig>/sa/{pos,side,sa_tid,sa_pos,sa_strand,sa_mapq}  supplementary alignments
<contig>/ins/{sum,n}                         binned insert-size track
<contig>/ref/{span,gap}                      reference-allele tracks (reads, pairs)
<contig>/depth_allmq       float32[n_bins]   depth at every MAPQ
```

Size: 80-120 MB per 35× genome at 100 bp bins, about 1 TB for 10,000 genomes.

Schema 0.8 records more of what the CRAM scan sees. Nothing reads it yet (calls, filters
and genotypes are those of 0.7); every new array is optional, absent from older stores and
from a re-call (`--evidence-store`) of one, which copies whatever its source has. Every
table is sorted by its first position.

| array | dtype | meaning |
|---|---|---|
| `pe/strand` | uint8 | bit 0: the read at `pos1` is reverse; bit 1: its mate is reverse. Tells the ++ from the -- pairs that `orient` 2 lumps together, and orients inter-contig pairs |
| `pe/mate_mapq` | uint8 | the mate's MAPQ from the `MQ` tag, 255 when absent (`extract.aux_evidence` only) |
| `cig/end` | uint32 | reference end of the merged deletion run (after its last D) |
| `cig/net` | int32 | sum of D minus the I bases between the run's first and last D (`svlen` stays the sum of D) |
| `cig_ins/{pos,len}` | uint32 | each CIGAR insertion ≥ `extract.min_cigar_ins` (20 bp): reference position of the next base, length |
| `cig_ins/{seq_offset,seq_blob}` | uint64, uint8 | the inserted bases, packed as `sr/` packs the clips |
| `oea/{pos,strand,mapq}` | uint32, uint8, uint8 | a mapped read whose mate is unmapped: start, 1 = reverse, MAPQ |
| `sa/{pos,side}` | uint32, uint8 | a primary read with an `SA` tag and a soft clip ≥ `min_clip_len`, keyed by its longer clip (left on a tie) as in `sr/` (`extract.aux_evidence` only) |
| `sa/{sa_tid,sa_pos,sa_strand,sa_mapq}` | int32, uint32, uint8, uint8 | the SA's first alignment: contig index (-1 unknown), 0-based position, 1 = '-', MAPQ |
| attr `read_length` | float | median read length of the insert-size fit (`null` without a CRAM); a re-call (`--evidence-store`) reads it, and so do the inversion genotypes |
| attr `pe_del_bound` | float | fragment length (start-to-start span + read length) a DEL-like pair must exceed to count, set by `call` from the store's own pairs (`[breakpoint] pe_del_min_z`, `pe_del_stray_per_gap`); the cohort genotyper counts the same pairs, and computes the bound the same way on a store without it (since 3.0) |
| attr `complete` | bool | `false` from the store's creation, `true` once `call` has written it and its VCF. Readers warn, never fail, on a store without it |

The discordant pairs, one-end-anchored reads, clips, CIGAR events and SA rows all come
from primary, non-duplicate, non-QC-fail reads with MAPQ ≥ `extract.min_mapq_evidence`.
`pe/mate_mapq` and `sa/` need the CRAM aux tags, which htslib decodes all or none: on a
30× bwa-mem2 + samblaster CRAM (AS, XS, MC, MQ, RG on every read, XA/SA on some) they
cost 20 % more decoding and 10-15 % more scan time, for 0.3 % (discordant) and 0.2 %
(SA-clipped) of the reads. They are off by default (`extract.aux_evidence = false`), left
for a compiled scan that can decode those two tags alone. On that genome the 0.8 arrays
add about 6 MB per genome (22 MB with `aux_evidence`), against 420 MB of existing
junction arrays.

**Reference-allele reads and all-MAPQ depth** (schema 0.8, same re-scan;
[design note](docs/design/store-0.8-reference-reads-and-depth.md)). The scan also counts
the reads and pairs that support the reference at any position, the denominator a later
genotype model needs for alt / (alt + ref), and the depth at every MAPQ (paralog-aggregate
copy number in segmental duplications, later work). No caller reads them yet.

| array | dtype | meaning |
|---|---|---|
| `ref/span` | uint8[⌈L / 25⌉] | at grid point g = 25 j (`extract.ref_span_stride`), the reads whose aligned block covers [g − 20, g + 20] (`ref_span_anchor`), saturating at 255 |
| `ref/gap` | uint8[⌈L / 100⌉] | at g = 100 j (`ref_gap_stride`), the concordant pairs whose unsequenced gap [end of the leftmost read, start of its mate) contains g, saturating at 255 |
| `depth_allmq` | float32[n_bins] | the depth at every MAPQ, in the store's bins (`depth_allmq_source`): read starts counted by the scan (`cram`: CRAM path, 100 bp bins, the reads of `depth_raw` plus those of MAPQ 0; `scan-fallback`: fast path without an all-MAPQ bedgraph, read starts per 1 kb bin, while `depth_raw` holds median coverage), or the 1 kb medians of a `mosdepth -Q 0` bedgraph (`bedgraph:<file name>`, `call --depth-allmq-bedgraph`) |
| attrs `ref_span_stride`, `ref_span_anchor`, `ref_span_min_mapq`, `ref_gap_stride`, `ref_gap_z`, `ref_gap_mate_rule` | | the tracks' definition; readers detect the tracks from them, not from the arrays |
| attrs `depth_allmq_source`, `depth_allmq_min_mapq` | | where `depth_allmq` comes from, and its MAPQ threshold (0) |

Definitions, the same in both scan engines and in the brute-force reference of the tests
(`tests/ref_tracks_bruteforce.py`):

- **counted read**: primary (not secondary or supplementary), not duplicate or QC-fail,
  MAPQ ≥ `min_mapq_evidence` (10, as the alt evidence), with a CIGAR, and **no recorded
  junction feature**: no row in `sr/` (a first or last soft clip ≥ 15 bp of mean base
  quality ≥ 10), `cig/` (a merged deletion run ≥ 30 bp) or `cig_ins/` (an insertion
  ≥ 20 bp). Its **aligned blocks** run from an aligned base (M, =, X) to an aligned base,
  across D and N operations shorter than `min_cigar_sv` and I operations shorter than
  `min_cigar_ins`; longer ones end the block.
- **reference pair**, counted once at its leftmost read: a counted read, forward, its mate
  reverse on the same contig at a position ≥ its own, |TLEN − μ| ≤ 3σ (`ref_gap_z`, the
  store's insert model), and **no junction feature on the mate**. The mate's CIGAR is not
  decoded by default, so `ref_gap_mate_rule = "span"` (default) leaves the pair out when
  the mate's aligned span `pos + TLEN − mate_pos` is at most the read length minus
  `min_clip_len` (a clip of 15 bp or more; it does not see a mate's deletion). With
  `extract.aux_evidence = true`, `ref_gap_mate_rule = "mc"` reads the mate's `MC` tag (its
  CIGAR, by the rules above but the clip quality) and `MQ` tag (MAPQ ≥ 10), the span rule
  for a mate without a usable `MC` tag; `"mc"` without `aux_evidence` is refused.
- grid point 0 of `ref/span` is always 0 (no block covers [−20, 20]); a reference read
  spans both breakpoints of a deletion shorter than about 110 bp, and counts at both.

`EvidenceStore.ref_span(contig, start, end)` and `ref_gap(...)` give the grid positions in
[start, end) and their counts, `depth_allmq(contig, start, end)` the bins as `depth()`;
each returns None on a store without them. `call --evidence-store` copies `ref/` and its
attributes, and `depth_allmq` (summed into the new bins when a CRAM-path store is
re-called on the fast path; a `--depth-allmq-bedgraph` given to the re-call replaces it).

The fast path reads `depth_allmq` from a second mosdepth run beside the 1 kb depth
bedgraph, `<ID>.by1000.q0.bedgraph.gz` (`svengers manifest discover` fills the optional
manifest column `depth_allmq_bedgraph`; the Nextflow `SVENGERS_CALL` passes it):

```bash
mosdepth -t 4 -b 1000 -n -f ref.fa -x -Q 0 -m <ID>.by1000.q0 <ID>.cram
mv <ID>.by1000.q0.regions.bed.gz <ID>.by1000.q0.bedgraph.gz && tabix -p bed <ID>.by1000.q0.bedgraph.gz
```

Size, from the design note's synthetic 30× estimate: `ref/span` ~63 MB and `ref/gap`
~15 MB per genome; `depth_allmq` ~4 MB on the fast path (1 kb), ~25 MB on the CRAM path
(100 bp).

### 2. Filtering (`svengers filter`)

For each raw call, `filter` computes 30 features from the VCF record and the evidence
store (`src/svengers/filter/schema.py`): size, type, precision and source; depth
(call/flank and call/chromosome depth ratios, residual against the called CN, coefficient
of variation, fraction of consistent bins, flank asymmetry); junction support (PE, SR,
CIGAR, insert-shift z and pairs, support relative to coverage, micro-homology); BAF
(number of heterozygous sites, mean |VAF − 0.5|); context (segmental duplication,
low-complexity, exclusion overlap, population coverage SD); genotyper internals (GQ, CN,
CNQ); and the genome's wave score.

**Tier 1, hard filters** (transparent, never silently dropping a record):

| FILTER | rule |
|---|---|
| `MinSize` | shorter than 50 bp |
| `MaxN` | > 30 % in the exclusion mask, or > 70 % masked bins |
| `LowMap` | > 70 % segmental duplication with no split-read or CIGAR support (a deletion with ≥ 500 unmasked depth bins is exempt) |
| `NoEvidence` | no PE, SR, CIGAR or insert-shift support and < 3 informative bins |
| `CohortArtifact` | > 50 % inside a recurrent-artefact BED (`--artifact-bed`) |

Tags set at calling (`LowPosterior`, …) are carried over.

**Tier 2, calibrated score.** With `--model-dir`, two gradient-boosting models (DEL, DUP)
score every call in one vectorized pass. `SQ = −10·log10(1 − P(true))`, capped at 99, where
P(true) is isotonic-calibrated: SQ 5 is P ≈ 0.68, SQ 13 is P ≈ 0.95. Calls below
`filter.low_sq_threshold` get `LowSQ`. Scoring refuses a model whose feature-schema hash
does not match the build (a model trained on a prefix of the current schema is accepted).

**Overrides.** The model has almost never seen very large events, and scores them badly.
Six rules keep them PASS whatever their SQ, recorded in `INFO/SQ_OVERRIDE`:

- `LARGE_DEL_DEPTH`: deletion ≥ 200 kb whose depth relative to its chromosome is < 0.75,
  with < 50 % masked bins or ≥ 500 unmasked bins (`informative_core_bins`: a 1q21.1 or
  16p11.2 deletion flanked by segmental duplications keeps its informative core). Without it, half of the 1-10 Mb deletions of a family cohort
  were rejected, causal terminal deletions included; on every labelled call available, it
  retains 131/131 true and no false.
- `LARGE_DUP_BAF`: duplication ≥ 100 kb at CN ≥ 3 whose heterozygous sites show the
  allelic imbalance of a gain (≥ 30 sites, mean |VAF − 0.5| ≥ 0.12), with < 50 % segmental
  duplication and < 50 % masked bins. Depth alone cannot vouch for a gain (coverage waves
  mimic them); allelic balance can. A trisomy 21, two 15q11-q13 duplications, a 7q11.23
  duplication, a trisomy 13 and a trisomy X were `LowSQ` before it; it rescues one
  duplication per genome in median.
- `TERMINAL_DEL_DEPTH`: depth-only deletion ≥ 100 kb that reaches a chromosome end (within
  300 kb of it, ≤ 10 kb of callable sequence left beyond), at CN ≤ 1, depth ratio ≤ 0.65,
  ≥ 90 % consistent bins and < 50 % masked bins. A terminal deletion has no far junction to
  read, and the model, which weighs junction evidence above all, scored the 134 kb 22q13.3
  deletion (SHANK3) of eleven children at SQ ≈ 1. On the two production cohorts it touches
  14 calls per 2,670 genomes and leaves the de novo gate unchanged.
- `UNIQUE_DEL_DEPTH`: depth-only deletion ≥ 10 kb (no junction evidence) outside repeats
  (segmental duplication and low-complexity overlap < 0.2), at CN ≤ 1, depth ratio ≤ 0.65,
  ≥ 90 % consistent bins, < 50 % masked bins, in a genome of wave score < 0.20. The model
  scores such a loss like a coverage dip, yet in trios whose parent and child sit on
  different flowcells (so that no batch artefact can pass for transmission), the parents'
  calls of this class at SQ < 5 are transmitted at 0.45, against 0.07 in unrelated genomes
  of other flowcells: ~85 % real, no worse than those already PASS. In repeats the same
  class is ~60 % real at any SQ, which no threshold can sort, and it is left to the model.
  A genome where the rule would fire more than 20 times
  (`unique_del_rescue_max_per_genome`) has a genome-wide noise the wave score misses
  (one gave 894 such losses, chr4-heavy, against 1-11 elsewhere): there the rule is off.
  It adds 1-2 PASS deletions per genome in median.
- `JUNCTION_DUP_DEPTH` (v2.2): duplication of 1-100 kb (300 bp-100 kb since v2.8; below
  1 kb it also needs ≥ 6 everted pairs and < 0.2 segmental-duplication and low-complexity
  overlap) seen by both depth and junction reads (`SOURCE=BOTH`), at CN ≥ 3, in a genome
  of wave score < 0.20. Of the duplications
  of 10-100 kb curated by eye in IGV, SVengers called 170 of 173 and passed none, 125 of
  them with junction evidence. Their cohort sites need junction-supported carriers (see
  `FT=WeakSupport` below).
- `UNIQUE_DUP_DEPTH` (v2.4): duplication ≥ 10 kb outside repeats (segmental duplication
  and low-complexity overlap < 0.2), with a depth ratio ≥ 1.35, ≥ 90 % consistent bins and
  < 50 % masked bins, in a genome of wave score < 0.20; at most 20 per genome, as
  `UNIQUE_DEL_DEPTH`. The depth ratio, not the CN state, gates it, so that the gains of a
  male chrX (CN 2, ratio ≈ 2) qualify. The duplications of ≥ 10 kb curated by eye in IGV
  that the model missed were textbook depth gains (ratio 1.5, 97 % consistent bins) scored
  SQ ≈ 0.1; the rule raises the curated DUP recall from 306 to 362 of 410 on autosomes and
  from 25 to 54 of 72 on the sex chromosomes, and adds ~3.5 PASS duplications per genome.

`--features-out` also writes the feature matrix (TSV), the input of model training.

#### Inversions (v2.7)

`filter` also calls inversions from the evidence store (`svengers.inv`, off with
`[filter] call_inversions = false`) and writes them among the DEL/DUP records, which they
leave unchanged. An inversion of `[A, B)` joins `ref[..A)` to the reverse complement of
`ref[..B)` (junction J1) and the reverse complement of `ref[A..)` to `ref[B..)` (J2): reads
clipped on their right at A or B and same-strand `++` pairs witness J1, reads clipped on
their left and `--` pairs J2. The store keeps every soft clip's sequence, so each junction
is verified to the base without the CRAM: the reverse complement of a clip must sit in the
reference at the other breakpoint (a unique 20-mer anchor next to the junction, then 40
clip bases with ≤ 10 % mismatches). Clip pileups are searched within 2 kb (inversions
smaller than an insert make few discordant pairs) and in the partner window of each
same-strand pair cluster; verified clips of one junction agreeing within 20 bp (at least 2)
make it, and J1 and J2 at the same breakpoints (within 200 bp) a reciprocal inversion.
Pair clusters without a verified clip give `IMPRECISE` calls.

Hard filters only, no model (there are no inversion labels to train on; the DEL/DUP
feature schema and models are untouched): `InvLowSupport` (< 2 verified clips; an imprecise
call, < 3 pairs on a junction), `InvLowMapQ` (mean MAPQ < 30), `InvHighPairDepth` (more
same-strand pairs than 3× the coverage: a repeat), `InvRepeat` (a breakpoint in the exclude
track, or both in segmental duplications), `InvOneJunction` (one junction only, with
< 5 verified clips or < 3 pairs; imprecise, < 4 pairs or MAPQ < 50) and `InvInsertion`: a
J1 and a J2 sharing only one breakpoint are the two junctions of an inverted copy inserted
there (a dispersed inverted duplication), not an inversion. A true inversion often shows a
single junction, the other lying in the repeat that mediated it, hence the strong-single
exemption.

`InvLowPairs` (v3.0): fewer same-strand pairs, both junctions together, than 0.125× the
coverage, half of what a heterozygous inversion gives (`PE_HET` below). The other pair
thresholds are counts, so in a deeper genome the same 3-4 pairs are a smaller share of what
a real inversion would give, and PASS inversions per genome grew with coverage (Spearman
0.5 on dataset_paper, 34-49×). On the children of 665 dataset_paper trios, PASS calls under the
floor broke Mendelian inheritance 85-96 % of the time (imprecise) and 54-73 % (precise),
against 6-14 % and ≤ 5 % above 0.3×. The floor applies to precise calls too: on Platinum the
precise calls under it with ≥ 10 verified clips were 31 with 2 true, although in trios they
look inherited (5 % violation; the trio test cannot see an artifact the parents share).
Platinum: inversion calls 297 → 234, Truvari precision 0.354 → 0.423, recall 0.416 →
0.410 (dysgu 0.342, 0.466). dataset_paper: PASS inversions per genome 249 → 214 (median),
PASS inversion sites 111,806 → 53,839, de novo inversions in 665 children 18,520 → 6,864.
Still open: two-thirds of the remaining PASS sites are private imprecise calls, and a carrier
child breaks inheritance at 65 % of them.

The genotype counts the verified clips at the two breakpoints (uncapped, within 30 bp):
a homozygous inversion is crossed at its two junctions by E = 2 × coverage ×
(read length − 50) / read length reads with a verifiable clip, and the observed medians are
0.28 E at 0/1 and 0.47 E at 1/1 (NA12878's true inversions), taken as Poisson means against
a noise of 0.3 at 0/0; `GQ` is the posterior of the other genotypes (flat prior). A whole
genome adds ~1.5 min to `filter`.

#### Insertions (v3.0)

`filter` also calls insertions of ≥ 50 bp from the evidence store (`svengers.ins`, off with
`[filter] call_insertions = false`) and writes them among the other records as `<INS>`
(`END` = `POS`, `SVLEN` the inserted length). Short reads do not hold a whole insertion
and bwa-mem2 writes almost none as CIGAR `I`, but each leaves two clip pileups: reads of
the left flank clipped on their right (the clip starts with the inserted bases) and reads
of the right flank clipped on their left (the clip ends with them), a target-site
duplication apart, or at the two ends of a repeat in an expansion. A candidate is a
pileup of ≥ 2 left clips (MAPQ ≥ 20) and the next pileup of ≥ 2 right clips at most
100 bp after it. Then, cheapest first:

- allele fraction `INS_AF` = clipped reads / (clipped reads + 2 × reference reads spanning
  the pileups, store track `ref/span`; from the coverage on a store before schema 0.8):
  candidates below 0.15 are dropped, below 0.25 filtered `InsLowAF`;
- clip agreement `INS_AGREE`: on each side, the share of clips sharing ≥ 2 13-mers with
  another clip of that side, ≥ 0.6 on both. A real insertion's reads carry the same bases,
  noise clips do not;
- length: clips that rejoin the reference (a 13-mer unique within 200 bp of the pileup,
  found within 40 bp of it) give the inserted length (`INS_REJOIN` clips); otherwise the
  longest clip is a lower bound (`INS_LEN_MIN`). Below 50 bp the candidate is a small
  insertion and is not reported: most agreeing candidates are.

Most insertions whose length stays a lower bound are Alu elements (~300 bp), longer than
the clips (75-100 bp at those calls). Their clips are mapped to the AluY consensus (Dfam
DF000000002.4, CC0, 311 bp; 13-mers found once in it, both strands): the side reading the
Alu's 5' end gives its truncation, the other side the poly-A length (20 bp when no clip
there maps), and `SVLEN` = body (281 bp) − truncation + poly-A + target-site duplication,
flagged `INS_LEN_ALU`. It applies only where the length was a lower bound, needs the 5'
end, and keeps the longer of the two lengths. On HG002 it corrects 733 of the 734 calls
near a 280-350 bp insertion of the truth (median 1.00 of the true length) and 63 in the
neighbouring size classes, against 6 made wrong (50-150 bp). This is sizing only:
SVengers does not type mobile elements, the call set and genotypes are unchanged, and
there is no L1 or SVA consensus. Mobile-element insertions are called by MEGAnE in
ghfc-ngs; where both report one, MEGAnE's call gives its type and length.

The genotype is a beta-binomial of the clipped reads among clipped + 2 × spanning reads,
with means 0.03, 0.50 and 0.95 at 0/0, 0/1 and 1/1 and overdispersion 0.1, fit on HG002's
true insertions (allele fraction medians 0.44 at 0/1, 0.85 at 1/1). The two overlap
(quartiles 0.33-0.72 and 0.57-1.0), so a carrier's `GQ` stays below ~20 however many reads
support it. The cohort genotyper's `RQ` is therefore the quality of the carrier status
alone: as for the other types at a 0/0 (phred of the insertion being present), phred of
0/0 at a carrier; the trio checks read it at insertion sites. A whole genome adds ~3 min of
one core to `filter`.

On HG002 (GIAB v5.0q insertions ≥ 50 bp in the benchmark regions, Truvari matching by
position, `--pctsize 0 --pctseq 0`, since the length is often a lower bound; PASS calls):

| | precision | recall | F1 | GT concordance |
|---|---|---|---|---|
| SVengers insertions | 0.650 | 0.187 | 0.291 | 0.726 |
| SVengers duplications (as insertions, before) | 0.853 | 0.056 | 0.105 | 0.658 |
| both | 0.657 | 0.233 | 0.344 | 0.718 |
| Manta 1.6 `INS` | 0.990 | 0.112 | 0.202 | 0.717 |
| Manta 1.6 `INS` + `DUP` | 0.942 | 0.127 | 0.223 | 0.714 |

Recall is 0.46 on novel sequence and ~0.08 on tandem copies of the flanking sequence
(68 % of the truth): those reads realign to the copy and are a later step. Before the
Alu sizing, the length agreed within 30 % for few calls (F1 0.079 with `--pctsize 0.7`).
On Platinum (Truvari with `--pctsize 0.7`), the Alu sizing raises insertion precision from
0.211 to 0.325 and recall from 0.103 to 0.164 (100-500 bp: 0.076 to 0.172), and the F1 over
all types from 0.308 to 0.346 (Dysgu 0.354, Manta 0.397); nothing else changes.

In 30 trios (90 genomes; ~6,700 PASS insertions per genome, 90,448 sites, 59,459 PASS
after `cohort-filter`), a PASS insertion site carried by a member of a trio, all three
genotyped, is inherited from a heterozygous parent at a rate of 0.49 and violates Mendelian
inheritance at a rate of 0.10, against 0.18 (DEL), 0.20 (DUP) and 0.43 (INV) for the same
30 trios in a 2,670-genome cohort run, counted the same way (no quality threshold). Most
violations are apparent de novo, ~2,800 per child. With `RQ` ≥ 20 in all three members,
4 % of these trio-sites remain (7.5 times as many as with `GQ` ≥ 20); they violate at a rate
of 0.010, ~2 apparent de novo per child, and are inherited at a rate of 0.34. That rate
is a bias of the gate: a carrier reaches `RQ` ≥ 20 about half as often as a 0/0 (on HG002,
27 % of true insertions against 51 % of 0/0 sites), so requiring it of the child keeps
untransmitted alleles preferentially; gated on the parents alone, the rate is 0.58 (the
child's clip noise then counts as transmission). A noise level fit per site over the
cohort does not change it (0.33) and costs concordance. `cohort-filter` flags 2 insertion sites
`LowTransmission` and none `DeNovoExcess`; `ped-annotate` finds 2 confident de novo
insertions in the 30 children (17 genotype-only, 36 weak).

### 3. Merging (`svengers merge`)

Filtered calls of all samples are clustered into cohort sites, DEL, DUP and INV
separately, contig by contig. A call joins a cluster only if it is compatible with the cluster's
running **centroid** (median start and end of its members), never by transitive chaining,
so that nearby distinct events are not fused. A site is written at the median of its precise
members (of all of them when none is precise): an imprecise call's ends are off by up to an
insert size or a depth bin, and the median over all members put inversion sites past the
30 bp within which their carriers' clips are verified. Calls are swept in (start, end,
sample) order, so the sites do not depend on the order of the input VCFs (before 3.0, ties
at one start were swept in input order):

- precise calls: reciprocal overlap ≥ 0.8 and both ends within max(150 bp, min(10 % of the
  size, 1 kb));
- imprecise calls: reciprocal overlap ≥ 0.7 and both ends within max(2 kb, 20 % of the size).

Only carrier records that PASS (or carry only `LowPosterior`) nominate sites. **Recurrence
rescue:** a call rejected by `LowSQ` alone with SQ ≥ 1 (`--rescue-min-sq`) joins clusters
as a sub-threshold member; a cluster with no passing member is still emitted, as
`RESCUE=RECURRENT`, when ≥ 2 distinct samples carry it (`--rescue-min-samples`) with summed
best SQ ≥ 8 (`--rescue-total-sq`). A familial CNV in a hard region that scores SQ ~2 in
every carrier would otherwise disappear. Inversion and insertion sites are numbered on
their own (`svengers_inv_site_N`, `svengers_ins_site_N`), so the DEL/DUP site ids of a run
do not move. An insertion joins the cluster whose median position is within 50 bp of
its own; the site's `SVLEN` is the members' median length. The output is a sites-only VCF with `NMEMBERS`,
`NSAMPLES`, `SPREAD`, `PRECISE_FRAC`, `JUNC_FRAC`, `FORCED_FRAC` (members whose genotype
`filter` forced to non-reference, `INFO/NONREF_GT`), `SQMAX`, `SQMEAN`, and beside it
`sites.members.tsv.gz` (`site_id`, `sample`: the samples whose passing call nominated
each site). `REF` is the reference base at `POS`, read from `--fasta` (`N` before 3.0); calls
on a contig absent from that reference's index stop the merge (VCFs called on another
reference).

### 4. Re-genotyping (`svengers genotype`)

Every site is genotyped in every sample from its evidence store alone, with the same
likelihood as at calling: copy ratio over the site, discordant pairs and split reads
supporting that adjacency (split reads within 100 bp of the breakpoints, clipped on the
junction's sides: a deletion's on the right at its start and on the left at its end, a
tandem duplication's the other way round, as at calling; before 3.0 the deletion's sides
were counted at duplication sites too; pairs within μ + 3σ), CIGAR deletions and BAF. Carriers missed at the single-sample stage are recovered
without reading any CRAM; chrY is skipped in women. One job per sample, I/O-light
(~100 MB per store), so it parallelizes widely. With `--members sites.members.tsv.gz`, a
site the sample's own passing call nominated keeps a non-reference genotype when the prior
alone makes it 0/0, as at the filter stage (table column `own`). Each genotype also
carries `rq`, the reference quality from the likelihood alone (flat prior), for the de
novo check. Inversion sites are genotyped from the verified clips and same-strand pairs
at their breakpoints, with the model of the filter stage (`cn` -1, `rd` empty); insertion
sites from the left clips within 10 bp of the site, the largest right-clip pileup within
100 bp after it and the reference reads spanning them (`sr` = clipped reads).

### 5. Cohort metrics (`svengers cohort-filter`)

The per-sample tables are assembled into a multi-sample VCF (`GT:GQ:CN:RD:PE:SR:RQ`, and `FT`,
below; two tables of one sample stop it, where the second replaced the first before 3.0) with `AC`, `AN`, `AF`, `NS`, `NCARRIER`, `CARRIER_FRAC`, `HWE_P`, `GTR_DISC`, `CN_DISC`, and
six site filters, plus two from the trios with a `--pedigree`:

| FILTER | rule (defaults) |
|---|---|
| `CohortArtifact` | AF > 0.02 (`--artifact-af`) and founder HWE p < 1e-6; or ≥ 3 nominating samples and re-genotyping finds > 50 % fewer carriers than were nominated; or, with `--known-sites`, AF > 0.02 here and the matching reference site is `CohortArtifact` (INFO `REF_ARTIFACT`; `--no-known-artifacts` to turn off): a small cohort has neither the power nor the stability of the founders' HWE test |
| `HighCarrierFrac` | carried by ≥ 0.85 of the genotyped samples (`--carrier-frac-max`, needs ≥ 4 samples): reference or mappability artefacts that HWE cannot see |
| `CNDiscordant` | ≥ 0.5 of the carriers (`--cn-discordant-frac`, ≥ 2 carriers) have a re-genotyped CN that contradicts the type: a DUP below, or a DEL above, the carrier's own baseline |
| `CommonRef` | with `--known-sites` (a reference cohort VCF, e.g. a large `cohort-filter` output), the matching site (same type, reciprocal overlap ≥ 0.5) is carried by ≥ 0.5 of that cohort (`--known-common-frac`); `REF_AF`, `REF_CARRIER_FRAC`, `REF_FILTER` are annotated whenever a match exists |
| `ForcedOnly` | every call that nominated the site was 0/0 by its genotype prior and non-reference only through `filter`'s PASS forcing (`FORCED_FRAC` = 1; `--no-forced-only` to turn off; sites merged before 3.0 lack it) |
| `ChrYNoDepth` | chrY outside the PARs: shorter than one depth bin (1 kb), or fewer than half of the carriers have a CN that supports the type (a DUP above, a DEL below their baseline) |
| `LowTransmission` | autosomes, with a pedigree: ≥ 10 trios (`--trio-min-opp`; child and parents GQ ≥ 20, `--trio-min-gq`) with one heterozygous parent and the other 0/0, whose children carry the site at a rate < 0.2 (`--low-transmission`; INFO `TR_OPP`, `TR_RATE`) |
| `DeNovoExcess` | autosomes, with a pedigree: ≥ 3 carrier children (`--denovo-excess-n`), at least half of them (`--denovo-excess-frac`), have both parents 0/0 (INFO `DN_TRIO`, `DN_FRAC`); a de novo child whose copy ratio supports the type (DEL RD ≤ 0.75, DUP RD ≥ 1.25) does not count (`DN_NODEPTH`), so true recurrent de novo deletions stay PASS |

HWE is the Wigginton exact test on the founders of the pedigree (on every sample without
one). Genotype discordance is **directional**: only "fewer carriers than nominations" is
suspicious; more carriers is re-genotyping doing its job.

**Sex chromosomes.** Each sample's chrX and chrY copies outside the pseudo-autosomal
regions come from its store: the genotype table records the ploidy `call` set from the
karyotype (section 9), not the pedigree sex, which can be wrong. A table without it (a text
table, or one written before 3.0 without chrY) falls back to the copy number of the sample's
reference genotypes on chrX (median of ≥ 10 sites below 1.5 → one X, XY; else XX), then to
the pedigree sex. `cohort-filter` writes one header line per sample, which `ped-annotate` and
`bench` read back:

```
##svengers_ploidy=<ID=S1,chrX=1,chrY=1,Source=store,PedigreeSex=1,Mismatch=0>
```

`Source` is `store`, `genotypes` or `pedigree`; `Mismatch=1` marks a pedigree sex the chrY
contradicts (a man without one, a woman with one), and the log names those samples. Then:

- a man's genotype on chrX and chrY outside the PARs is **haploid** (`0` or `1`) and counts
  one allele in `AN` and `AC`; a woman has no genotype on chrY outside the PARs (`.`, not in
  `NS` or `AN`); in the PARs every sample is diploid (an XXY too: `AN` counts the alleles of
  the written GT). Before 3.0 a man's `1/1` counted twice and women were 0/0 on chrY. The
  family pages and the export show the genotypes as written (`1`; `1/1` before 3.0);
- HWE on chrX is tested on **female founders only**, and in the PARs on the founders whose
  genotype was called at two copies: men too, once their tables come from `genotype` ≥ 3.0
  (`ploidy_par` in the table); on chrY there is no HWE test;
- `HighCarrierFrac` uses **each sex's carrier fraction**: pooled, a junction artefact
  carried by 96 % of the women and half of the men sat at 0.6-0.75 of the cohort, under
  the threshold;
- `CNDiscordant` is **ploidy-relative**: a man's CN 1 on chrX is his reference, not a
  deletion;
- on chrY outside the PARs, a site needs **copy-number support** (`ChrYNoDepth`): small
  junction-only calls in the Y repeats were carried by up to two thirds of the men at
  their baseline CN, and a son disagreed with his father in 40-54 % of the pairs carrying
  them (20 % on the deletions the CN supports). Below one depth bin the carriers' CN comes
  from the junctions: on the sites left, father/son discordance 34 % (DEL) and 86 % (DUP)
  under 1 kb, 10 % and 24 % above, so those sites are flagged too.

The trio flags catch the genotyping misses a site-level test cannot see: a polymorphism the
re-genotyping misses in the parents comes out de novo in many children, and an artefact
in the parents is rarely transmitted. On dataset_paper (665 trios) they remove 8,232 DEL
and 581 DUP sites that were otherwise PASS, and the median raw de novo burden per child
falls from 27 to 19 (197 to 103 in the children at wave ≥ 0.20).

**Weakly supported genotypes (`FORMAT/FT`).** Most of the de novo left in batch-affected
or wavy children are not depth artefacts but genotypes held by split reads alone: no
discordant pair and a copy ratio that hardly departs from 1 (DEL 1-10 kb de novo: PE 0,
RD ~0.75; inherited: PE ~10, RD ~0.6), up to thousands per child on one flowcell. A
carrier genotype ≥ 1 kb with no discordant pair and a copy ratio that does not support
its type (DEL RD > 0.75, > 0.62 from 10 kb; DUP RD < 1.25) gets `FT=WeakSupport`; at such
a record the other samples get `FT=PASS` (or `.` when not genotyped). `GT` is unchanged and
the site filters above use it, so the PASS site set is the same; `ped-annotate`'s trios,
the trio benchmarks, `bench cohort`, and from 3.0 the report and the family export read a
`WeakSupport` genotype as missing (`ped-annotate`'s count of carriers in other families
does not: see below). On dataset_paper
this takes the median de novo per child from 19 to 15 (103 to 65 at wave ≥ 0.20) and the
recurrent de novo sites from 1,401 to 1,012, for 2-8 % of the inherited genotypes ≥ 1 kb.
Below 1 kb split reads are the main evidence and no genotype is flagged.
At a duplication site of 1-100 kb whose member calls mostly carry junction evidence
(`INFO/JUNC_FRAC` ≥ 0.5, set by `merge`), a carrier genotype with fewer than two
discordant pairs is `WeakSupport` whatever its copy ratio: a real tandem duplication shows
everted pairs (91 % of the transmitted carriers with a call of their own at 1-10 kb do),
a coverage wave raises the ratio without them.

`svengers pon artifacts` turns a cohort VCF into a recurrent-artefact BED, which
`filter --artifact-bed` applies to later runs. It uses cohort-filter's `CohortArtifact` rules:
founder AF > 0.03 with HWE p < 1e-6, or ≥ 3 nominating samples of which re-genotyping keeps
fewer than half as carriers. More carriers than nominators does not count: that is the
genotyper being more sensitive than per-sample calling (before 3.0 the absolute discordance
counted, and flagged PMS's causal SHANK3 deletion: 6 nominators, 64 carriers).

### 6. Pedigree annotation (`svengers ped-annotate`)

For every complete trio of the pedigree present in the cohort VCF, each site is classified
from the three genotypes: `none`, `paternal`, `maternal`, `biparental`, `denovo` or
`denovo_lowconf`, with a Mendelian-violation flag. A de novo candidate needs child
GQ ≥ 30 and both parents GQ ≥ 20; its `DNQ` is the lowest of the three GQs; below that it is
`denovo_lowconf`. A parent's 0/0 is read at min(`GQ`, `RQ`): the heterozygous prior alone
gives GQ ~45 to a parent without a junction read at a 200 bp deletion, where ~2 split
reads were expected and `RQ` is ~10 (v2.5). At insertion sites every genotype is read at
`RQ`, the quality of the carrier status (insertions, above). Per trio, the summary gives genotyped sites, carrier sites, de novo
candidates, the **Mendelian-violation rate** and the **transmission rate** (expected ~50 %
from a heterozygous parent). Both are specificity metrics that need no truth set.

**De novo and the child's own call** (`--calls-dir DIR`, the per-sample
`DIR/<S>/<S>.filtered.vcf.gz`; the Nextflow pipeline passes its `samples/`). The cohort
genotyper re-genotypes every site in every sample, so a child can come out a carrier at a
site other samples nominated while the caller found nothing in that child. A true de novo
is private to the child, which should hold a call there. A de novo whose child has no call
of the same type at the site (reciprocal overlap ≥ 50 %, any FILTER, carrier genotype) is
labelled `denovo_genotype_only` and leaves the `n_denovo` count (summary column
`n_denovo_genotype_only`); the report's `child_call` column gives the FILTER of the
child's call (`none` without one). Low-GQ de novo keep `denovo_lowconf`, so `denovo` +
`denovo_genotype_only` (+ `denovo_weak`, below) is the former de novo count. On
dataset_paper (665 trios), 57,705 of the 63,934 de novo at PASS sites with GQ ≥ 20 in the trio had no call of the child,
leaving a median of 7 per child (DEL 6, DUP 1) instead of 27. In a blind image review of
40 of them, none of the 26 without a call was a de novo at the site (3 were fragments of a
larger event the child's own call covers), and 10 of 14 were with a PASS call of the
child, no parental call and a site private to the child; a call of the child is necessary,
not sufficient (the 7 per child still hold inherited variants mis-genotyped in a parent
and recurrent sites).

A de novo is therefore **confirmed** (`denovo`, counted in `n_denovo`) only when the three
properties of the true ones hold: the child's own call is PASS; neither parent holds a call
of the same type at the site (any FILTER: a LowSQ parental call is the evidence the forced
0/0 missed; report column `parent_call`); and at most max(`--max-other-carriers` 2,
`--max-other-carrier-frac` 0.005 × pedigree samples) samples outside the family carry the
site (`other_carriers`: any non-reference genotype, a low GQ or `WeakSupport` included,
since a site many unrelated samples carry weakly is shared; counting only the confident
ones confirmed 11 more PASS deletions and duplications on dataset_paper, every one at such
a site), the fraction holding only from 10 kb (`--max-other-frac-min-size`;
a smaller site with carriers in other families is a polymorphism both parents' calls
missed: 262 of 275 deletions under 1 kb confirmed on dataset_paper before this limit had 6
to 10). The other GQ-confident de novo with a call of the child are
`denovo_weak` (`n_denovo_weak`). On dataset_paper this leaves 180 confirmed de novo
(DEL 151, DUP 29) in 665 children (202 before the `WeakSupport` genotype flag, which removed
26 split-read-only deletions of wavy children and GC-rich regions).

At an established **ClinGen dosage-sensitive locus** (`--clingen-genes`,
`--clingen-regions`: a gene of haploinsufficiency score 3 for a deletion,
triplosensitivity 3 for a duplication, or such a region covered ≥ 20 %) a pathogenic de
novo recurs across families by construction, so the carrier limit is lifted, as long as
at most `--max-other-carriers` of the outside carriers are parents in the pedigree (the
recurrence must come from children; small polymorphic deletions in 3q29, 22q11.2 or BRSK2
have 8 to 92 parent carriers). The report names the locus (`dosage_locus`). In a
Phelan-McDermid cohort (94 trios) this takes the confirmed de novo from 29 to 113, 84 of
them the terminal 22q13.3 deletion over SHANK3 (17 to 74 carriers per site outside the
family); dataset_paper is unchanged. The Nextflow ped step passes the ClinGen lists
configured for the report.

**X- and Y-linked inheritance.** The child's chrX and chrY copies are those of the cohort
VCF's `##svengers_ploidy` lines (cohort VCFs before 3.0: the ploidy its own genotypes show
on chrX outside the pseudo-autosomal regions, pedigree sex as fallback). A child with one
chrX is a son at chrX sites, a child with a chrY a son at chrY sites (an XXY son counts as
a daughter on chrX):

- chrX, son: his only X comes from his mother; a carrier son with a 0/0 mother is de novo,
  a non-carrier son of a 1/1 mother is a violation; the father contributes nothing;
- chrX, daughter: she receives her father's only X, so a carrier father must transmit and
  a 1/1 daughter needs both parents to carry;
- chrY: father to son only; a carrier son with a non-carrier father is de novo. The
  mother has no genotype there (`.` in the trio report) and the confidence and `DNQ` read
  the son and his father; a daughter has no chrY trio-sites;
- pseudo-autosomal regions (GRCh38 PAR1/PAR2 on chrX and chrY): only "carrier child, both
  parents 0/0" counts as a violation;
- transmission opportunities follow the same rules: none from a hemizygous father.

Read as autosomes, every son 1/1 on chrX with a 0/1 mother and a 0/0 father was a
violation. `svengers bench trios` uses the same classification to sweep the violation and
transmission rates against a GQ or SQ threshold (`trio_sweep.tsv`, optional PNG).

### 7. Chromosomal mosaics (`svengers mosaic`)

The HMM has integer states; a loss or gain present in a fraction of the cells makes it
alternate between neighbouring states (a two-thirds-clonal 50 Mb terminal loss came back
as 57 CN 1 fragments). The mosaic scan works at chromosomal scale, from the store alone:

1. the diploid-normalized ratio is summarised in 1 Mb windows (≥ 50 % unmasked bins);
2. each autosome is segmented by binary segmentation on the window levels;
3. a segment ≥ 3 windows away from CN 2 (|CN − 2| ≥ 0.15) gets a cell fraction f, assuming
   a single-copy change (loss CN = 2 − f, gain CN = 2 + f);
4. it must be homogeneous: a blend of integer levels (a constitutional duplication next to
   a deleted window) is not a clone;
5. it is kept only if the BAF of its heterozygous sites departs from 0.5 as f predicts,
   against a **depth-aware null** measured on the sample's own sites (a shallower region
   has a wider BAF spread without any imbalance), window by window.

Segments with f between 0.15 and 0.85 are mosaics; segments at a whole copy number are
constitutional anomalies (aneuploidies, arm-level or large gains and losses, BAF-confirmed),
which the report lists separately. `--run-dir` scans every store of a run.

### 8. Translocations, inversions and terminal losses (`svengers bnd`)

A terminal deletion has a single breakpoint, and what lies past it tells how the
chromosome was rescued: a new telomere added at the break (telomere healing), the end of
another chromosome (an unbalanced translocation, whose partner end is then gained), or an
inverted copy of the retained end (inv-dup del). `svengers bnd --run-dir` reads this from
the evidence stores of a whole run, without the CRAMs:

1. **Junctions.** Inter-chromosomal pairs are clustered per contig pair, and same-strand
   pairs spanning ≥ 1 kb per contig (inversions); each end is placed on its strongest
   split-read pileup, which also gives its orientation. Pairs are stored without read
   strands, so an inversion junction is *reciprocal* when its pairs lie on both sides of
   the breakpoints and a *fold-back* when on one side only (one junction of an inverted
   duplication). Junctions need 4 pairs of mean MAPQ ≥ 20.
2. **Run-level flags.** A 10 kb locus joined to ≥ 10 distinct loci over the run is a
   repeat (`promiscuous`), and two loci joined in ≥ 5 families (or 1 % of them;
   `--pedigree`, each genome its own family without one) an artefact or a common variant
   (`recurrent`); a translocation is private or shared by a family, whose sequenced
   relatives counted one each before 3.0. A
   recurrent same-strand junction with ≥ 12 pairs is a common inversion (`common`, kept):
   on 633 trios, 74 % of them sit at loci a child without a carrier parent carries at
   most a quarter as often as the run (17q21.31 H2 among them), 4 % at loci it carries as
   often as anyone.
   Counting genomes per locus instead does not work: a 30× genome has ~13,000 raw
   junction clusters, nearly all in repeats, and a median locus has some in 7 of 319
   genomes. Ends within 500 kb of a contig end are `subtelomeric`, ends on unplaced
   contigs or decoys `unplaced`.
3. **Terminal losses.** A PASS deletion of ≥ 100 kb (abutting deletion pieces joined) or a
   mosaic loss reaching a contig end, with ≤ 10 kb of callable sequence past it, gets the
   mechanism read at its breakpoint, in this order: a junction to another chromosome
   (`translocation`, with the partner end's gain when the sample has it), a fold-back on
   the retained side (`inv-dup`, with the adjacent inverted duplication), TTAGGG repeats
   clipped on the retained side within 30 kb or a subtelomeric junction (`telomere`),
   a junction to a repeat within 2 kb (`repeat`: rDNA, acrocentric short arms, decoys),
   or `unknown`.

On the 63 terminal losses of a 319-genome Phelan-McDermid cohort (22q13.3): 9
translocations (6 with the partner end gained), 5 inv-dup (3 with the inverted
duplication called), 29 healed telomeres, 6 junctions to a repeat and 14 unknown (5 of
them mosaic). Standalone junctions are written as VCF breakend pairs; on 100 trios,
inter-chromosomal junctions found in the child and in neither parent number ~180 per trio
with 4-7 pairs, 2.9 with 8-11 and 0.13 with ≥ 12 (PASS; ~2.2 per genome). Same-strand
junctions pass at ≥ 12 pairs too: on 637 + 94 trios, 1.3 per child are in a parent and
0.03-0.07 in the child alone. Their noise sits in a few genomes (chimeric libraries): a
median genome has 7-11 kept same-strand junctions, and a genome with more than 500 has its
same-strand junctions filtered `NoisyGenome` (67 of 2,670); so do its inter-chromosomal ones
when it has more than 100 at ≥ 12 pairs (5 genomes of one sequencing batch, against 47 at most in
the 2,984 others). At a loss's breakpoint any support counts: a chance
junction within 10 kb is about one in a thousand. The scan takes ~20 s per genome.

### 9. Sex-chromosome karyotype

With a panel of normals, the caller sets the X/Y baseline from this karyotype (see "Sex
inference and karyotype" above); the report shows it, read from the store, per genome:

- `x_cn`, `y_cn`: twice the median **raw** depth of chrX / chrY over the bins where the
  panel of normals tells the sexes apart (X bins at ~1.0 in women and ~0.5 in men, Y bins
  at ~0.5 in men and ~0 in women; PARs, X-transposed and ampliconic repeats drop out),
  relative to the autosomal median;
- `x_het`: heterozygous-site rate on those chrX bins over the autosomal rate (~0 for one
  X);
- `x_baf`: median |BAF − 0.5| of those sites (~0.07 for XX at 30×, ~0.17 for XXX).

These classify XX, XY, X0, XXY, XXX, XYY or an intermediate level (mosaic such as
45,X/46,XX, partial loss of Y), and flag a heterozygous single X (possible DNA
contamination), two X without heterozygosity, and pedigree-sex discordances. Raw depth
carries the genome's GC bias, and chrX, AT-rich, reads like the AT-rich autosomes: when
the median copy number of the GC-rich autosomes (16, 17, 19, 22) exceeds that of the
AT-rich ones (4, 5, 13, 18) by more than 0.5, an abnormal X/Y reading is reported as `?`
(an XX/XY reading is kept). On dataset_paper and PMS this voided exactly two false
"mosaics" (a man at chrX 0.84 / chrY 0.65, a woman at chrX 1.70) and none of the other 25
flagged genomes; a single trisomic autosome does not move the medians. The
karyotype needs a panel of normals: it is computed for genomes whose store records the
path of the PoN they were called with, and the PoN must still exist at that path.

### 10. Report and family pages (`svengers report`)

`svengers report <run_dir>` reads a run in the Nextflow layout and writes a self-contained
`report.html` (figures inlined; labels are in French): run summary, size and frequency
spectra of PASS sites, the trio sweep and per-trio table, family sections with de novo
candidates (children above max(`--max-denovo-per-child`, 5× the cohort median; the
median rule from 20 children on) are flagged as technical outliers and left out of the
tables; the others are listed good genomes first, then wavy, old or overloaded ones, then
by impact), rare sites (≤ 2 carriers) with genes and
impact, chromosomal mosaics, terminal losses and their mechanism (when `svengers bnd` has
run; a parent with the same junction is named as a balanced carrier, and the family rows
of the loss say it), constitutional chromosome anomalies, sex chromosomes, and a
per-sample table (carrier load, GQ, wave score). The sex chromosomes, wave scores and
depth-based bounds come from the evidence stores at `samples/<S>/<S>.evidence.zarr`: the
report warns about samples without one and stops when none has one
(`--allow-missing-stores` to report anyway).

With `--family-events`, each family of ≤ 20 members gets `families/<FID>/events.html`: one
row per biological event carried by a member, filterable by chromosome, type, validation
status and own-call status, sortable, opened from disk. From 3.0 the pages hold the
inversion sites as well as the deletions and duplications (dataset_paper: a median of 63
confident PASS inversions per genome, against 757 deletions and 72 duplications); the
cohort tables of the report (de novo per family, carrier load, rare sites aside) stay on
the copy-number events their thresholds were set on, since the trio rules have not been
calibrated on inversions (dataset_paper: 2,404 confirmed de novo inversions in 75
children, 1,446 in one). Insertions are not shown yet. Each row has:

- **one row per event**: overlapping or adjacent sites carried by the same members are
  merged (`--no-collapse-events` keeps one row per site), inversions excepted: what an
  inversion does is at its breakpoints, which a merged span would move; mosaic fragments
  fold into their mosaic segment's row. The row's inheritance is that of its sites: the GQ-confident de
  novo labels vote as one, weighted by length, and when they cover at least as much of the
  row as the leading other label the row shows the strongest of them (`denovo` before
  `denovo_weak` and `denovo_genotype_only`); otherwise the vote is by count, a low-GQ
  de novo counting only when nothing else does;
- **bounds** from the carriers' own chained PASS calls; for deletions ≥ 50 kb on carriers
  with wave < 0.2, set on the carriers' depth against the family's non-carriers, as one
  would do by eye in IGV (start error from a median 0.5 Mb to a few kb on reviewed rows);
- **genes** (`--genes-gff`) and an **impact score** after the ACMG/ClinGen CNV grid
  (Riggs et al. 2020, sections 1-3): the ClinGen dosage map when given
  (`--clingen-regions`, `--clingen-genes`: recurrent regions such as 15q11.2q13, 16p11.2 or
  22q11.2, and gene HI/TS scores), GeneTrek NDD tiers (`--ndd-tsv`) for the genes ClinGen
  has not scored; high ≥ 0.90, moderate ≥ 0.45, benign −1.00 (inside a region curated
  "dosage sensitivity unlikely"). It is not an ACMG classification. An inversion changes no
  dosage: only the coding genes one of its breakpoints cuts score, each as an intragenic
  duplication (a possible loss of function: 0.45 for an HI 3 or dominant NDD gene);
- **inheritance**, carrier genotypes `GT:GQ:SQ` per member, haploid where the member has
  one copy (a carrier needs GQ ≥ `--min-carrier-gq`, 20; a `WeakSupport` genotype reads as
  missing), whether a member has its **own call** or only a re-genotyped one,
  re-genotyped CN support against the carrier's copies (a man's chrX deletion is CN 0; none
  for an inversion), segmental-duplication and LCR overlap
  (`--segdup-bed`, `--lcr-bed`), cohort carrier fraction and reference-cohort frequency;
- **carrier QC alerts**: wave above 0.128 (computed without the row's chromosome, which a
  large CNV can make oscillate on its own), PASS carrier load ≥ 5× the cohort median, de
  novo outlier, large-CNV burden (≥ 3 events ≥ 1 Mb with an own PASS call), mosaic
  segment, sex-chromosome anomaly;
- **de novo alerts**: "< 1 kb" and "recurrent (n families)" below 10 kb, which covered all
  7 false high-impact de novo rows of a 63-row IGV review and none of the 56 true ones;
- an optional **sub-threshold NDD tier**: own calls rejected by SQ alone with a clear copy
  number (DEL CN ≤ 1 or DUP CN ≥ 3, CN 0 or ≥ 2 on a man's chrX and chrY outside the
  PARs, GQ ≥ 90, ≥ 1 kb) in an established NDD gene, private to
  the family, shown greyed for review; at most 3 per genome, none for wavy genomes or for
  genomes whose ID starts with a `--low-quality-prefix`. The same tier keeps **large
  duplications** whatever their genes: a carrier's sub-threshold DUP pieces joined across
  gaps of at most 10 % of the joined span (and 1 Mb), ≥ 100 kb, private to the family, not
  on a sex chromosome the carrier's karyotype changes ("SOUS-SEUIL GRANDE DUP"; 12 of 15
  true in a blind IGV review);
- **« CHROMOSOMIQUE » (chromosomal) rows** for constitutional whole-copy segments of the mosaic scan that no
  PASS row covers;
- an **IGV button** that sends the locus (± 20 %) to a running IGV desktop on its batch port
  (`localhost:60151`; enable the port in IGV's advanced preferences and load the family's
  CRAMs);
- **manual validation**: three exclusive boxes per row (vrai / faux / incertain, i.e.
  true / false / uncertain), remembered in the browser, **exported as TSV** (one line per
  validated row: `site_id`, locus, type, size, filter, SQmax, carrier fractions, repeat
  overlaps, inheritance, carriers, own-call, support and carrier-QC columns, then
  `validation`) and re-imported from any TSV with `site_id` and `validation` columns.

Each page comes with a **machine-readable export** for curation tools: `<FID>.svengers.tsv`
(the page's rows with typed, coded columns: `kind`, 1-based inclusive `start`/`end`, the
impact split into score, level and reason, complete exonic and intronic gene lists with
Ensembl ids, per-member `GT`/`GQ`/`CN`, each child's inheritance code and DNQ, each
member's own call behind the row with its source, precision and SQ, the cohort site's key
and INFO evidence), `<FID>.svengers.qc.tsv` (per-member QC: wave, carrier load, de novo
count, karyotype, flag codes), `<FID>.svengers.json` (schema and caller versions) and, with
pyarrow (`pip install svengers[parquet]`), `<FID>.svengers.parquet` (the same rows in long
form, one line per row × member, typed, with the own call's full evidence: PE, SR, CG, RD,
CNQ, CIPOS/CIEND); its rows follow the karyotype order of the contigs (chr1, chr2, ...,
chr10; a string order before 3.0). `svengers site-map OLD.vcf.gz NEW.vcf.gz` follows cohort sites across a
re-merge (same, moved, split, merged, lost, new), for validations keyed on a site. Format:
[docs/EXPORT.md](docs/EXPORT.md).

`--events-pass-only` restricts the pages to PASS sites, which is required at cohort scale
(non-PASS artefacts are carried by nearly every family); the family export still holds the
non-PASS sites carried by at most 20 % of the cohort (`--export-nonpass-max-carrier-frac`,
0 for none), for a reader to show behind a toggle. Without `--no-family-workspaces`,
each family also gets `families/<FID>/<FID>.vcf.gz` (sites carried by a member) and its
Mendelian rows (`mendel.tsv`).

## Building your own panel of normals

**Production quality depends on a panel of normals, and none is shipped**: it must be
built from genomes sequenced and processed like yours. On the production family cohort,
re-calling with a 300-founder panel took cohort sites from 104,498 to 75,335, the median
apparent de novo per child from 67 to 52 and the Mendelian-violation rate from 3.13 % to
2.61 %, with every reviewed causal deletion kept. The karyotype section of the report
also needs it. Without a panel, SVengers behaves as v1.1.0 did.

1. **Choose the founders.** At least **20 unrelated individuals** (founders of the
   pedigrees, one per family, no relatives of each other); production uses 300. The
   per-bin median has a 50 % breakdown point: with few or related samples, inherited CNVs
   leak into the median and are normalized away (a trio-only panel erased the trio's own
   heterozygous deletions). Include both sexes: chrX/chrY profiles are built per sex
   (by default ≥ 8 samples for an autosome, ≥ 4 per sex for chrX/chrY). Use the same
   sequencing and processing as the genomes to be called.
2. **Call them without `--pon`**, with the same configuration and depth source as the
   cohort (the panel's bin size and reference must match the run's: 1 kb for the fast path,
   100 bp for the CRAM path unless `extract.bin_size` is set):

   ```bash
   svengers call --sample F1 --cram F1.cram --snv-vcf F1.snv.vcf.gz \
       --config my_site.toml --resources svengers_resources/ --out-dir pon_calls/F1
   ```

   With Nextflow: `--steps call` and `--pon ""` on a manifest of the founders.
3. **Build the panel** from their stores (streamed block by block; memory stays flat at
   any panel size):

   ```bash
   ls -d pon_calls/*/*.evidence.zarr > founders.txt
   svengers pon build @founders.txt --out my_pon.zarr
   ```

   The panel is built from the GC-corrected depth before any panel. A call with `--pon`
   overwrites `depth_corr` with the normalized depth; since 3.0 it also keeps the depth
   before the panel as `<contig>/depth_gc`, and `pon build` reads that array when it is
   there. So the founders' stores from step 4 can be used to rebuild the panel later.
   A store called with `--pon` by an earlier version has no `depth_gc` and is refused
   with an error (building from it would divide by a panel twice): re-call it without
   `--pon`, or with svengers >= 3.0.

   Optionally add the **wave basis** (coverage-wave correction, see *Wave correction*
   above):

   ```bash
   svengers pon wave my_pon.zarr @wave_panel.txt --jobs 16
   ```

   It is written into the panel (group `wave/`), from the same kind of stores. The wave
   panel is not the founders' list: it must contain the waves to correct, so add wavy
   genomes of every library batch to the founders (GHFC: the 299 founders and 72 wavy
   genomes). Relatedness matters little there, since CNV-like entries are set aside.
   Calls made with the panel then apply it; `[segment] pon_wave_k = 0` turns it off.

   Besides the depth profiles, a schema 0.3 panel stores the founders' heterozygous-site
   density per bin (`het_density_<stratum>`: mean heterozygous sites per kb, VAF strictly
   between 0.15 and 0.85, over the founders that have BAF; per sex on chrX/chrY). It is
   the expected density a loss-of-heterozygosity term needs, and calling does not read it
   yet. The panel's attributes record each input store's schema version, depth array
   (`depth_inputs`, summarized as `depth_input`) and BAF source.

   | PoN 0.3 array (`<contig>/`) | dtype | content |
   |---|---|---|
   | `{median,mad,centre,spread,modal_frac,consistent_frac}_<s>` | float32[n_bins] | depth profiles (as in 0.2) |
   | `refminor_<s>` | uint8[n_bins] | GRCh38 carries the minor allele (as in 0.2) |
   | `het_density_<s>` | float32[n_bins] | founders' heterozygous sites per kb (new) |
   | `svd_bins`, `svd_components` | uint32[n], float32[k, n] | SVD (with `--denoise-k`, as in 0.2) |
   | `svd_mean` | float32[n] | panel mean the SVD was centred on (new, with `--denoise-k`) |

   `<s>` is `all` on autosomes, `male` / `female` on chrX/chrY. Schema 0.1 and 0.2
   panels are still read.

   `--denoise-k K` adds K SVD components of residual variation (autosomes only, 5-20
   typical; read in mask mode only). Production does **not** use it: an SVD on top of
   the median erased part of a trisomy 13, which the median alone cannot do (it divides
   every genome by the same profile).
4. **Re-call every genome with `--pon my_pon.zarr`**, the founders included (Nextflow:
   `params.pon`), with `[segment] pon_mode = "variance"` in the configuration (the
   GHFC setting; the built-in default is still `mask`). Keep the panel at a stable path:
   the store records it, and the report's karyotype reads it from there.

**Semantics.** With a panel, depth reports deviation from the population norm. In mask
mode, common CNVs, frequent enough to move the median or variable enough to trip the MAD
mask, leave the depth channel; they remain detectable through junctions when a CRAM is
scanned. In variance mode they stay in the depth channel, read against the reference
group, with a likelihood widened by the population's spread. Use the panel for
rare-variant work (de novo, case-control); build frequency catalogues without it, or
check them against a run without it.

## Filter models

The production model is **`models/v15`** (since v2.3.0): two gradient-boosting classifiers
(DEL, DUP) with isotonic calibration, trained on GIAB HG002/HG003/HG004 (labels from the
GIAB v5.0q truth with Truvari, and by transmission for the parents), once with depth
counted from the CRAM and once re-called on the cohort fast path (1 kb bedgraph depth,
panel of normals in variance mode), and on 16 children with wavy coverage (transmission
labels from clean parents), with the per-genome `wave_score` feature pinned to −1 at
scoring (`neutral_features` in its manifest). **Operating point: SQ ≥ 5**, the built-in
default (`[filter] low_sq_threshold` to change it, e.g. for a model of your own).

`v15` is `v12b` (the model frozen with v2.1.0 for the paper, kept in `models/v12b`) with
the fast-path GIAB rows added. `v12b` had only seen CRAM depth: on the fast path, where a
deletion of a few kb spans few informative 1 kb bins, it gave many true deletions a low
SQ. On HG002 out of sample (fast path, GIAB v5.0q), DEL F1 at 1-10 kb goes from 0.705 to
0.820 (recall 0.557 -> 0.714, precision 0.960 -> 0.964); on the CRAM path the two models
are equal (DEL F1 0.513 vs 0.515). Details: [docs/MODEL.md](docs/MODEL.md).

Training data, access and the public-data ablation: [docs/MODEL.md](docs/MODEL.md). The
weights ship with the code; the 16 children's genomes are under controlled access. A model
retrained on GIAB alone matches `v12b` on HG002 but no longer rejects coverage-wave
artefacts in wavy genomes, so the wavy children stay in the training data.

`v12b` has the labels and recipe of `v5n`, trained on the copy number the genotyper now
gives (edge bins read with their flanks, see [Calling](#1-calling-svengers-call)). It needs calls
genotyped by this version: re-run `call`, or `svengers regenotype` the existing calls,
before filtering with it. Against `v5n`'s estimators retrained without HG002, on HG002
out of sample: DEL F1 0.514 vs 0.511 (GIAB v5.0q), 0.582 vs 0.563 (CMRG, recall 0.446
vs 0.413). On the 665 trios of dataset_paper the cohort gate is quiet in every wave
stratum (de novo per child: median 27 as in production; recurrent de novo sites 2,483 vs
2,480).

`v5n` (production 2026-10-08 to v1.15) is v5 with `wave_score` pinned: v5 had learned a step
on it and passed 10 to 18 thousand calls on genomes with strong coverage waves instead of
about 5 thousand. `models/v1` to `v6` and `v5n` are kept for history; `docs/ROADMAP.md`
records why later models were not retained.

A model directory holds `model_del.npz` / `model_del.json` and `model_dup.npz` /
`model_dup.json` (the portable model: numpy arrays read without pickle or scikit-learn),
the same models as scikit-learn pickles (`model_*.joblib`, deprecated, read only when the
portable files are absent) and `manifest.json` (version, feature list and schema hash,
neutral features, training provenance, out-of-fold metrics, an SQ → kept / FDR / recall
table, the sha256 of every model file, checked at loading, and the library versions).
`svengers model export` converts a pickled model directory; see
[docs/MODEL.md](docs/MODEL.md#model-files).

### CNN tensors (`svengers tensors`, groundwork for a second opinion)

The model above reads summaries of each call and never its *shape*: a clean deletion (two
steps down to half depth, flat flanks, no heterozygous site inside) and a GC wave can share
the same summaries — a 9 kb deletion over SHANK3, obvious in IGV, scores SQ 0.38.
`svengers tensors` turns every call of a filtered VCF (default: PASS and LowSQ, ≥ 1 kb) into
a 13-channel track of 256 points over the call and one call length of flank on each side,
read from the evidence store only: log2 copy ratio and masked fraction, the panel of
normals' median and MAD on the same bins (the cohort context: dips and scatter every genome
shares), heterozygous-site density and BAF deviation, DEL/DUP-oriented pair ends, soft
clips by side, CIGAR deletions, insert-size shift, and the call's footprint; plus 12
scalars (size, type, source, ploidy, context annotations, wave score, coverage). Output:
one compressed `.npz` per genome (~1 MB, ~20 s). Channel and scalar lists are a model
contract (`filter/tensor.py`, `TENSOR_VERSION`). No model reads them yet: a 1D CNN trained
on the IGV labels is the next step (`docs/ROADMAP.md`, 1sexdecies).

```bash
svengers tensors out/S1/S1.filtered.vcf.gz --store out/S1/S1.evidence.zarr --out out/S1/S1.tensors.npz
```

### Training your own

1. **Calls and features.** Call truth-bearing genomes (e.g. GIAB) and filter them without
   a model, exporting features. `configs/giab.toml` sets `extract.bin_size = 1000` so that
   CRAM-scanned stores match fast-path cohort stores.

   ```bash
   svengers call --sample HG002 --cram HG002.cram --config giab.toml --out-dir giab/HG002
   svengers filter giab/HG002/HG002.svengers.vcf.gz --store giab/HG002/HG002.evidence.zarr \
       --config giab.toml --out giab/HG002/HG002.tier1.vcf.gz \
       --features-out giab/HG002/HG002.features.tsv
   ```

2. **Truth labels** with Truvari (DUP calls matched against insertion-represented truth):

   ```bash
   svengers label giab/HG002/HG002.features.tsv --calls-vcf giab/HG002/HG002.svengers.vcf.gz \
       --truth-vcf HG002_GRCh38_v5.0q_stvar.vcf.gz \
       --truth-bed HG002_GRCh38_v5.0q_stvar.benchmark.bed \
       --fasta GRCh38.fa --out HG002.labeled.tsv
   ```

   For relatives without their own truth set, `--parent-mode --recurrent-fp-vcf` labels by
   transmission against the truth-bearing child's false positives.

3. **Optional transmission labels** for technically atypical (e.g. wavy) children whose
   parents are clean: genotype the parents at cohort sites (`svengers genotype`), then

   ```bash
   svengers label-trio child.features.tsv --parent-gt father.gt.tsv --parent-gt mother.gt.tsv \
       --parent-calls father.filtered.vcf.gz --parent-calls mother.filtered.vcf.gz \
       --known-sites reference_cohort.vcf.gz --out child.labeled.tsv
   ```

   TP = a cohort site carried by a parent (with `--parent-calls`, the carrier parent must
   have its own call); FP = both parents confidently 0/0; with `--known-sites`, calls on
   artefact-flagged or common sites get no label (recurrent artefacts are "transmitted"
   too).

   **Curators' validations.** Validations made in genetics-viz (the GHFC curation tool,
   `validations/vedette.tsv`: `FID Variant Sample … Validation CuratedStart CuratedEnd …
   Ignore Timestamp SiteId CallerVersion ModelVersion`, append-only) become labels too:

   ```bash
   svengers labels --from-genetics-viz validations/vedette.tsv --out labels.tsv \
       --model-version v5n --features child.features.tsv --sample CHILD \
       --labeled-out child.curated.labeled.tsv
   ```

   The last row of a (family, variant, sample) not marked `Ignore` wins; `present` = 1,
   `absent` = 0 (`events.html`'s vrai / faux); `uncertain` and `different` (wrong type or
   breakpoints) are listed but give no training label. A feature row takes the label of
   the validations it overlaps (same type, reciprocal overlap ≥ 0.5). `labels.tsv` adds the
   curated-minus-called breakpoint offsets, summarised on the terminal.

4. **Train:**

   ```bash
   svengers train HG002.labeled.tsv HG003.labeled.tsv child.labeled.tsv \
       --out models/my_model --model-version my1 --training-data "GIAB + 12 trios" \
       --neutralize wave_score=-1
   ```

   Monotone constraints where the physics is unambiguous (more split reads never make a
   call less credible), leave-chromosome-groups-out cross-validation, isotonic
   calibration on the out-of-fold probabilities, final refit on all data. Training
   refuses a constant feature unless `--allow-constant-features` (a constant feature
   usually means broken extraction).

**Before deploying a model**, re-filter a whole cohort with it and compare the PASS calls
per genome, apparent de novo per child, Mendelian-violation and transmission rates with
the model in place (`--steps filter,… --calls_dir`). A better holdout is not enough: two
later models with better holdout figures raised the median apparent de novo per child on
full cohorts (27 → 63 for one of them) and were not retained.

## Benchmark

**HG002 (GIAB v5.0q stvar and CMRG v1.00), deletions, Truvari, frozen method (v2.6.0):**
model `v15` retrained without HG002 (its parents' labels remain, so this is not a strict
out-of-sample estimate; see `docs/ROADMAP.md`). SVengers is read on both inputs: depth
counted from the CRAM, and the cohort fast path (1 kb mosdepth bedgraph normalized by a
panel of normals).

| truth | caller | recall | precision | F1 |
|---|---|---|---|---|
| GIAB v5.0q | **SVengers, CRAM** | 0.361 | 0.886 | 0.513 |
| GIAB v5.0q | **SVengers, cohort fast path** | 0.344 | 0.900 | 0.498 |
| GIAB v5.0q | Manta | 0.376 | 0.935 | 0.536 |
| GIAB v5.0q | dysgu | 0.388 | 0.892 | 0.541 |
| GIAB v5.0q | DELLY | 0.283 | 0.836 | 0.423 |
| GIAB v5.0q | ClinSV | 0.270 | 0.732 | 0.395 |
| CMRG v1.00 | **SVengers, CRAM** | 0.402 | 0.841 | 0.544 |
| CMRG v1.00 | **SVengers, cohort fast path** | 0.380 | 0.875 | 0.530 |
| CMRG v1.00 | Manta | 0.489 | 0.978 | 0.652 |
| CMRG v1.00 | dysgu | 0.446 | 0.837 | 0.582 |
| CMRG v1.00 | DELLY | 0.261 | 0.857 | 0.400 |
| CMRG v1.00 | ClinSV | 0.315 | 0.659 | 0.427 |

F1 by size on GIAB v5.0q:

| size | SVengers, CRAM | SVengers, cohort | Manta | dysgu | DELLY | ClinSV |
|---|---|---|---|---|---|---|
| 50-300 bp (7,256) | 0.392 | 0.379 | **0.458** | 0.454 | 0.259 | 0.191 |
| 300 bp-1 kb (2,085) | **0.716** | 0.704 | 0.679 | 0.711 | 0.665 | 0.671 |
| 1-10 kb (744) | **0.843** | 0.820 | 0.769 | 0.778 | 0.800 | 0.691 |
| 10-100 kb (66) | **0.743** | 0.706 | 0.595 | 0.500 | 0.456 | 0.534 |

SVengers leads from 300 bp to 100 kb on both inputs. It trails Manta and dysgu on
deletions of 50-300 bp: of the 739 such deletions Manta finds and SVengers misses, 452
have no SVengers call at all (Manta assembles each candidate locus, SVengers reads
junctions from split reads and CIGAR deletions) and 237 are scored below the threshold
(the evidence store holds no count of reads spanning the reference allele). Older tables
for earlier models: `docs/benchmark_hg002_v1.tsv` to `_v6.tsv`.

**Events curated by eye in IGV** (GHFC cohorts, 475 genomes, candidates from WisecondorX,
so depth-detectable events), autosomes, genomes of wave score < 0.128: SVengers PASS
recall 92.7 % of 455 deletions and 90.5 % of 315 duplications (ClinSV 98.2 % and 99.0 %);
the duplications missed lie mostly in segmental duplications (no split read, the
`LowMap` filter) or are called in fragments in low-copy repeats. A trisomy is reported
by the mosaic scan, not as a duplication.

On real cohorts the decisive metrics are trio-based (apparent de novo rate, Mendelian
violations), which the report shows for every family.

The harness: `svengers bench truth` (stratified Truvari evaluation by size, segdup / LCR /
tandem-repeat context), `bench compare` (several callers, VCF or WisecondorX entries),
`bench dup-truth` (tandem-duplication subset of an insertion-represented truth, a fair
denominator for DUP recall), `bench trios` (violation / transmission sweep), `bench cohort`
(the gate before deploying a model, below) and `bench pregate` (its quick first step). A one-page
illustrated overview is in `docs/svengers_overview.html`.

**Deploying a new filter model.** A truth-set holdout, the per-genome PASS median of a
panel and trio checks at the call level ("does the child's call overlap a parent's
call?") can all look fine while a model passes a family-shared artifact class (GC waves,
segdup depth shifts): such calls overlap a parent's call in every family. Re-run the
whole cohort (filter, merge, genotype, cohort-filter, ped) with the candidate model, then

```bash
svengers bench cohort prod=runs/COHORT new=runs/COHORT_candidate --out gate.tsv
```

compares, per child, the de novo calls at PASS sites with GQ >= 20 in the child and both
parents, by type and size, and the recurrent de novo sites (de novo in >= 5 children). A
median rise of 25 % and at least 2 calls per child in any class, or of 25 % and 20 sites
in recurrence, raises an alarm (exit code 1). The same rule runs within the children's
wave strata (< 0.128, 0.128-0.20, >= 0.20; read from `<run>/samples/<S>/<S>.evidence.zarr`,
strata of >= 10 children): the few strongly wavy children can take most of a model's
extra calls while the cohort median stays flat. On dataset_paper, a candidate that kept
the cohort medians took the 27 children at wave >= 0.20 from 18 to 34 de novo DEL
>= 10 kb each.
The gate counts `denovo`, `denovo_weak` and `denovo_genotype_only` alike, so runs annotated
with and without the child's own calls compare: it measures a burden that is mostly
genotyping artifact, and prints the confirmed de novo (PASS call of the child, no parental
call, private site) beside it.

The cohort run takes hours; its first step, the per-sample filter, takes minutes and is
where these floods start. Run it alone (`--steps filter`), then

```bash
svengers bench pregate prod=runs/COHORT new=runs/COHORT_candidate --out pregate.tsv
```

compares, per genome, the carrier calls the candidate PASSes and the LowSQ-only calls at
SQ >= 1 that the merge loads as sub-threshold members (enough of them rescue a site with
no PASS member, so a model that only lifts the SQ of the calls it rejects still floods
the cohort). A rise of the mean per genome of 25 % for PASS calls, 50 % for rescuable
ones, and at least 0.5 call per genome, in any type and size class, over all genomes or
within a wave stratum, raises an alarm. On dataset_paper (2,670 genomes) it gives the
cohort gate's verdict for all seven candidates the gate had judged, among them one that
took the DUP 1-10 kb PASS calls from 812 to 5,482 (de novo median per child 1 -> 7)
while the panel showed its DUPs falling by 11 % per genome. An OK at the pre-gate still
needs `bench cohort`.

### Tandem duplications (Platinum Pedigree, v2.8)

Same data and protocol as the inversions below. The truth has no duplication record: a
duplication is an insertion (`END = POS`) whose sequence is a copy of the flanking
reference. Truth insertions are classed by sequence (a tandem duplication when ≥ 80 % of
the inserted k-mers lie in the reference within the insertion's length + 50 bp of the
insertion point), and a PASS DUP call finds one when it overlaps the copy interval
reciprocally by ≥ 50 % (Truvari cannot pair an interval with a point insertion beyond
its reference distance). Most truth duplications ≥ 500 bp are VNTR expansions that leave
the short-read depth flat; the table counts the 68 that raise it (depth over the copy ≥
1.3 × the flanks), in the four genomes.

| PASS DUP recall, depth-visible tandem duplications | 500 bp-1 kb (18) | 1-5 kb (25) | ≥ 5 kb (25) |
|---|---|---|---|
| SVengers v2.7 | 0.06 | 0.32 | 0.32 |
| **SVengers v2.8** | 0.39 | 0.28 | 0.36 |
| Manta / DELLY / SvABA | 0.61 / 0.72 / 0.78 | 0.32 / 0.44 / 0.44 | 0.32 / 0.32 / 0.36 |
| ClinSV / dysgu / smoove | 0.67 / 0.67 / 0.67 | 0.52 / 0.40 / 0.44 | 0.32 / 0.24 / 0.32 |
| CNVpytor / WisecondorX | 0 / 0 | 0 / 0 | 0.20 / 0 |

On the test genomes (NA12879, NA12881, NA12882) v2.8 finds 18 of 54 (v2.7: 12). Of the
PASS duplications under 1 kb v2.8 adds, 68-90 % per genome have a truth SV record within
500 bp. Junction callers still lead under 1 kb: a short duplication raises the depth of
less than one 1 kb bin, and SVengers needs depth and junction together. In the cohort gate
(dataset_paper, 2,670 genomes) v2.8 adds ~39 PASS duplications under 1 kb per genome (+7 %),
deletions unchanged; the new duplication sites are transmitted to 0.34-0.44 of the children
of a heterozygous parent (existing sites 0.32-0.46), and the de novo median of children
with normal coverage stays the same.

### Inversions (Platinum Pedigree, v2.7)

Data: the CEPH-1463 Platinum Pedigree genomes (Illumina 30×, DRAGEN alignments on
GRCh38), the evidence store made by `svengers call` from each BAM. Truth: the Platinum
truth set's inversion records of 50 bp to 50 kb (the scope of the Truvari defaults), NA12878
within its high-confidence regions; a truth inversion is found when a call has both
breakpoints within max(500 bp, 10 % of its size). The truth writes an inversion as
`END = POS` with its size in `SVLEN`, and often also as a DEL + INS pair from assemblies,
which defeats a Truvari `--typeignore` run; the strict precision counts calls matching a
truth inversion, the loose one also calls whose two breakpoints both have a truth SV
record within 500 bp. Thresholds were set on NA12878 and the GIAB trio (HG002/HG003/HG004);
the test set is NA12879, NA12881 and NA12882, NA12878's children (they carry half of her
inversions, so it is not fully independent; no rule is locus-specific). Other callers:
their own `SVTYPE=INV` PASS calls, run as in Genome Biology 2026
(doi:10.1186/s13059-026-04219-3).

| Test set (120 truth inversions) | Recall | Precision, strict | Precision, loose |
|---|---|---|---|
| **SVengers v2.7** | 0.508 | **0.291** | 0.427 |
| DELLY 1.1.3 | 0.633 | 0.227 | 0.316 |
| GRIDSS 2.13.2 | 0.642 | 0.246 | 0.414 |
| dysgu 1.6.2 | 0.567 | 0.243 | 0.419 |
| SvABA 1.2.0 | 0.492 | 0.294 | 0.400 |
| TIDDIT 3.6.1 | 0.475 | 0.215 | 0.404 |
| smoove 0.2.8 | 0.292 | 0.686 | 0.706 |

Strict F1: SVengers 0.370, SvABA 0.368, GRIDSS 0.356, dysgu 0.340, DELLY 0.334, smoove
0.410. Many "false" inversions of every caller are real inverted insertions the truth
records as insertions; SVengers flags those (`InvInsertion`). In the GIAB trio, 96 % of
HG002's 233 PASS inversions have a call in a parent, and in a trio cohort run the PASS
inversion sites violate Mendelian inheritance at a rate of 0.090 (deletions 0.062,
duplications 0.083).

## Commands

| command | role |
|---|---|
| `svengers call` | per-sample calling: CRAM (and optional tracks) → raw VCF + evidence store |
| `svengers filter` | hard filters + calibrated `SQ` score → filtered VCF (and feature matrix) |
| `svengers tensors` | per-call multi-channel tracks from the store (`.npz`), input of the planned CNN second opinion |
| `svengers mosaic` | chromosomal-scale mosaic and constitutional segments from a store, or a whole run (`--run-dir`) |
| `svengers bnd` | translocation and inversion junctions of a run, and the mechanism of its terminal losses (`--run-dir`, `--fasta`, `--pedigree`, `--jobs`) |
| `svengers wave-qc` | wave QC table (scores before/after correction, GC / replication-timing fit, cause) and fitted wave tracks (`--tracks-dir`, `--pon`, `--timing`, `--jobs`) |
| `svengers wave` | write the wave QC score into stores called before schema 0.4 (`--run-dir`, `--force`, `--jobs`) |
| `svengers baf` | rewrite the BAF of stores from SNV VCFs, PASS, no QUAL threshold (`STORE --vcf`, `--manifest`, `--min-dp`, `--force`, `--jobs`) |
| `svengers regenotype` | recompute GT/GQ/CN/CNQ/RD/BAFN/BAFDEV of a sample's calls from its store (after `svengers baf`) |
| `svengers merge` | cluster filtered calls across samples into cohort sites |
| `svengers genotype` | re-genotype every cohort site in one sample, from its evidence store |
| `svengers cohort-filter` | cohort VCF with AF, HWE, artefact and consistency metrics |
| `svengers ped-annotate` | Mendelian consistency, inheritance, de novo annotation |
| `svengers ped` | parse and summarise a pedigree |
| `svengers report` | self-contained HTML cohort report and per-family pages |
| `svengers manifest discover` / `validate` | build (GHFC layout) or check a cohort sample manifest |
| `svengers pon build` / `wave` / `artifacts` | panel of normals from stores; its coverage-wave basis; recurrent-artefact BED from a cohort VCF |
| `svengers label` / `label-trio` | training labels: Truvari against a truth set, or transmission in trios |
| `svengers labels` | curators' genetics-viz validations as labels, with curated breakpoint offsets |
| `svengers site-map` | correspondence of cohort sites between two runs (same, moved, split, merged, lost, new) |
| `svengers train` | train the calibrated DEL/DUP models (`--neutralize` pins a feature) |
| `svengers bench truth` / `compare` / `dup-truth` / `trios` / `cohort` / `pregate` | benchmark harness; `cohort` = de novo gate before a model change, `pregate` = its quick first step on filter-only runs |

Every command has `--help`. Lists of files can be passed as `@filelist` (one path per
line) to `merge`, `cohort-filter --genotypes` and `pon build`.

## Outputs and file formats

A Nextflow run writes, under `--outdir`:

```
samples/<S>/<S>.svengers.vcf.gz       raw calls (+ .tbi)
samples/<S>/<S>.evidence.zarr        evidence store
samples/<S>/<S>.filtered.vcf.gz      filtered calls: FILTER, SQ (+ .tbi)
samples/<S>/<S>.features.tsv         per-call feature matrix
samples/<S>/<S>.mosaic.tsv           mosaic and constitutional segments
samples/<S>/<S>.bnd.tsv, .bnd.vcf.gz junctions (`svengers bnd`)
samples/<S>/<S>.terminal.tsv         terminal losses and their mechanism (`svengers bnd`)
genotypes/<S>.gt.npz                 re-genotyped cohort sites (binary, one row per site; `svengers genotype --format tsv` for text)
cohort/sites.vcf.gz                  cohort sites (sites-only)
cohort/sites.members.tsv.gz          samples whose passing call nominated each site
cohort/cohort.vcf.gz                 re-genotyped cohort VCF with metrics
cohort/mendel_report.tsv             per-trio, per-site inheritance and de novo
cohort/mendel_summary.tsv            per-trio violation and transmission rates
cohort/trio_sweep.tsv / .png         violation / transmission vs GQ threshold
report.html                          cohort report
families/<FID>/events.html           interactive family page (--family_events)
families/<FID>/<FID>.svengers.tsv, .qc.tsv, .json   machine-readable family export (docs/EXPORT.md)
families/<FID>/<FID>.vcf.gz, mendel.tsv   family workspace
reports/timeline.html, report.html, trace.txt   Nextflow execution reports
```

**Per-sample VCF** (VCF 4.3, symbolic `<DEL>` / `<DUP>`, and `<INV>` from `filter`; `REF` the
reference base at `POS`, `N` on an IUPAC code): `INFO` `SVTYPE`, `END`,
`SVLEN`, `CIPOS`, `CIEND`, `SOURCE` (`DEPTH`, `JUNCTION`, `BOTH`, `INSERT`), `NBINS`,
`MASKFRAC`, `IMPRECISE`, `HOMLEN`; `FORMAT` `GT`, `GQ`, `CN`, `CNQ`, `RD` (mean copy
ratio), `PE`, `SR`, `CG` (CIGAR reads), `IZ` / `IP` (insert shift), `BAFN`, `BAFDEV`.
`filter` adds `FORMAT/SQ`, `INFO` `SEGDUP_OVL`, `LCR_OVL`, `EXCLUDE_OVL`, `POPCOV_SD`,
`MODEL_VER`, `SQ_OVERRIDE`, `NONREF_GT`, and the filters above. Inversion records carry
`INFO` `INV_SR_J1`, `INV_SR_J2` (verified clips of each junction), `INV_PE_J1`,
`INV_PE_J2` (same-strand pairs), `INV_MAPQ`, `INV_ALT_SR`, `INV_HOM_RATIO` (genotype
evidence), `INV_ONEJUNCTION`, `IMPRECISE` / `CIPOS` / `CIEND`, and `FORMAT` `GT`, `GQ`; POS
is the base before the first inverted one, END the last inverted base. `SVLEN` and `HOMLEN`
are `Number=.`, as the VCF 4.3 specification declares them (`Number=1` before 3.0). `CIPOS` /
`CIEND` are the interval of an imprecise call and, on a precise junction with
micro-homology, the bases the junction can slide over: `(-b, f)` with `b` and `f` the
homology to the left and to the right of the placed junction, `HOMLEN` = `b + f` (the
junction is placed where the split reads put it, not left-aligned as Manta and DELLY do);
a precise call without homology has neither.

**Genotype table** (`genotype`): `site_id contig start end svtype sample gt gq cn cnq rd pe
sr cig baf_n baf_dev own rq`.

**Cohort VCF**: see [Cohort metrics](#5-cohort-metrics-svengers-cohort-filter); sites INFO
from `merge` (`NSAMPLES`, `SQMAX`, `RESCUE`, …) is carried over.

**Mendelian report**: `site_id contig start end svtype family_id child child_gt child_gq
father_gt father_gq mother_gt mother_gq inheritance violation dnq child_call parent_call
other_carriers dosage_locus`; only informative rows (child carrier or violation); the
last four are filled for de novo rows with `--calls-dir`. **Summary**: `family_id child
n_genotyped n_child_carrier n_denovo n_violation violation_rate transmission_rate
n_denovo_genotype_only n_denovo_weak` (the last two `NA` without `--calls-dir`).

**Mosaic TSV**: `sample contig start end svtype cn fraction baf_dev baf_expected n_windows
mosaic` (`mosaic` = 1 for a fractional segment, 0 for a whole-copy one).

**Junction TSV** (`<S>.bnd.tsv`, the junctions flagged `""` or `subtelomeric`; the raw scan
is cached in `<S>.junctions.tsv`): `sample contig_a pos_a side_a contig_b pos_b side_b pe
sr_a sr_b mapq flag kind`. `pos` is the split-read pileup position (a clip on the right
starts there, a clip on the left has its first aligned base there); `side` `R` when the
sequence left of `pos` is joined, `L` when the sequence right of it, `?` without split
reads; `kind` `TRA`, `INV` or `FOLD`. **Junction VCF** (`<S>.bnd.vcf.gz`): the junctions
with split reads at both ends as breakend pairs (`SVTYPE=BND`, `MATEID`, `EVENT`, `KIND`;
`FORMAT` `GT` `0/1`, `1` on a one-copy contig (chrX, chrY of an XY genome; zygosity is
not estimated, and before 3.0 it was missing), `PE`, `SR`; `REF` `N` on an IUPAC code);
`FILTER` `PASS` (≥ 12 pairs), `LowSupport`,
`NoisyGenome` (same-strand junctions of a genome with more than 500; inter-chromosomal ones
of a genome with more than 100 PASS-level ones), `Common` (common
inversions, ~60-70 per genome; ~110-140 in the TSV, ends without split reads included),
`Subtelomeric`.

**Terminal-loss TSV** (`<S>.terminal.tsv`): `sample contig start end source mechanism
partner partner_gain telo_clips junction_pe`; `source` `call` or `mosaic`; `mechanism`
`translocation`, `inv-dup`, `telomere`, `repeat`, `unknown`; `partner` the junction's other
end (`chr:pos`), `partner_gain` the sample's gain there (`chr:start-end`).

Coordinates in the TSV outputs are 0-based half-open, except the family export
(1-based inclusive, see docs/EXPORT.md). VCFs follow the VCF 4.3 rule for symbolic
alleles: `POS` is the base before the event, `END` its last base (header line
`##svengers_coords=padded`, `##vedette_coords=padded` before v2.0; VCFs written before
v1.4.0 had both one base to the right, and are still read correctly). A sample VCF called with a panel records the karyotype that set
its chrX/chrY baseline (`##svengers_karyotype=XXY`) and any whole-autosome baseline
(`##svengers_aneuploidy=chr21:3`).

## Configuration

All tunable parameters live in one TOML file passed with `--config` to `call`, `filter`
and `genotype`, with six sections; unknown keys are rejected. Defaults target 30-40×
Illumina PCR-free WGS on GRCh38. A minimal site file:

```toml
[reference]
fasta = "/path/to/GRCh38.fa"
exclude_bed = "/path/to/exclude.GRCh38.bed"
segdup_bed = "/path/to/segdups.bed.gz"
lcr_bed = "/path/to/selfchain_lcr.bed"
pop_cov_stdev_bw = "/path/to/popCovStdev.bw"     # optional

[filter]
low_sq_threshold = 5.0                           # operating point of models/v15
```

Main keys (defaults):

| section | keys |
|---|---|
| `[reference]` | `fasta`, `exclude_bed`, `segdup_bed`, `lcr_bed`, `pop_cov_stdev_bw`, `call_contigs` (chr1-22, chrX, chrY) |
| `[extract]` | `bin_size` (100, CRAM path), `fast_bin_size` (1000, bedgraph path), `min_mapq_depth` (1), `min_mapq_evidence` (10), `min_clip_len` (15), `min_cigar_sv` (30), `min_cigar_ins` (20), `aux_evidence` (false), `scan_engine` (cython; python: the reference loop), `insert_z_discordant` (4.0), `baf_min_dp` (8), `ref_span_stride` (25), `ref_span_anchor` (20), `ref_gap_stride` (100), `ref_gap_z` (3.0), `ref_gap_mate_rule` (span; mc needs `aux_evidence`) |
| `[segment]` | `max_cn` (5), `transition` (1e-8), `min_bins` (3), `min_cn_posterior` (0.90), `max_masked_frac` (0.7), `baf_weight` (1.0), `pon_mode` (mask; GHFC: variance), `pon_spread_excess` (true), `pon_svd_robust` (false), `pon_wave_k` (10; components of the panel's wave basis, 0 = off), `bridge_max_gap_bins` (3) |
| `[breakpoint]` | `min_pe` (3), `min_sr` (2), `min_cigar_support` (3), `dup_junction_requires_sr` (true), `insert_shift_z` (3.5), `min_size` (50), `junction_only_max_size` (10000), `max_junction_size` (20 Mb), `hidden_splits` (true), `resolve_window` (2000), `resolve_min_identity` (0.85), `resolve_max_alignments` (150000) |
| `[genotype]` | `junction_overdispersion` (0.75), `baf_overdispersion` (50), `het_prior` (1e-4), `hom_prior` (1e-6) |
| `[filter]` | `min_size` (50), `max_excluded_overlap` (0.30), `lowmap_segdup_frac` (0.70), `low_sq_threshold` (5.0), `large_del_rescue_*`, `large_dup_rescue_*` |

The full list with comments is `src/svengers/config.py`. Reference paths given on the
command line (`--fasta`, `--exclude-bed`, `--segdup-bed`, `--lcr-bed`, `--popcov-bw`)
override the file. `configs/grch38.toml` is the generic GRCh38 file for the resource
directory of `workflows/build_grch38_resources.sh`; `configs/ghfc.toml` and
`configs/giab.toml` are complete examples from the GHFC site (their paths are cluster
paths, to be replaced); the Nextflow parameters are
in `workflows/nextflow/nextflow.config`.

## Parallelism and resources

`merge`, `cohort-filter`, `ped-annotate`, `bench trios` and `report` take `--jobs N`
(default 0 = every CPU the process may use, i.e. the SLURM allocation on a compute node).
The work is split by contig (merge), by block of sites (cohort-filter), by 10 Mb region
(ped-annotate and bench trios, which need the VCF index) or by family (report), and
stitched back in file order: the outputs are identical to a serial run. On a ~300-genome
family cohort with 16 cores: merge 7 min → 70 s, cohort-filter 17 min → 86 s,
ped-annotate 3.5 min → 19 s, report 12 min → 3 min. `svengers wave --jobs` processes stores
in parallel (default 1). `call` scans contigs in up to 8 worker processes.

Nextflow resources (`workflows/nextflow/nextflow.config`, scaled with the retry attempt):

| process | cpus | memory | time |
|---|---|---|---|
| `SVENGERS_CALL` | 8 | 24 GB, then 48 GB × (attempt − 1) | 12 h × 2^(attempt − 1), 3 retries |
| `SVENGERS_FILTER` | 2 | 8 GB × attempt | 24 h |
| `SVENGERS_GENOTYPE` | 2 | 8 GB × attempt | 24 h |
| `SVENGERS_MERGE` | 16 | 16 GB × attempt | 24 h |
| `SVENGERS_COHORT_FILTER` | 16 | 32 GB × attempt | 24 h |
| `SVENGERS_PED` | 16 | 16 GB × attempt | 24 h |
| `SVENGERS_MOSAIC` | 1 | 4 GB × attempt | 1 h |
| `SVENGERS_REPORT` | 16 | 48 GB × attempt | 12 h |

24 GB covers 2,665 of 2,670 genomes of the largest cohort (median 4 GB, p99 7 GB);
junction-dense genomes (normal depth but many more chimeric, supplementary-aligned reads,
hence millions of clip pileups per chromosome) peak at 31-32 GB: they are killed at 24 GB
after about 9 minutes and finish on the 48 GB retry. Their clip rate (soft clips per Mb of
autosome per 1× coverage, store attribute `clip_rate`; the report's samples table and the
export's `clip_rate` column) is 3,100-4,000 against a median of 138; the report flags 1,000
and above. Only resource failures are retried
(exit status 104, 130-145 or 247; `svengers` exits 137 when one of its worker processes is
killed); a Python error fails the task at once. The Nextflow trace's `peak_rss` adds up
the memory of every process of a task, counting the pages forked workers share with their
parent once per worker: on 2,670 genomes it reports 394 GB for a cohort-filter that ran
within its 32 GB. Size requests from SLURM's accounting, not from the trace. Each profile
caps requests with `process.resourceLimits` (8 CPUs, 32 GB, 24 h for `local`). The SLURM
executor submits at most 200 jobs at a time.

## Known limitations

- **DEL, DUP and INV calls.** Translocations come as junctions (`svengers bnd`),
  calibrated as standalone calls from ≥ 12 pairs and read at terminal losses.
- **Inversions** have hard filters only, no calibrated score. Those flanked by long inverted
  repeats or segmental duplications (most inversions above ~10 kb) show no uniquely mapped
  junction read: neither junction is seen, as with every short-read caller. Their genotype
  rests on clip counts (Platinum truth: 17 of 23 right on NA12878, where it was set, 47 of
  54 on its three children). Insertions and complex rearrangements
  beyond inv-dup del are out of scope; balanced events are seen only through their
  junctions.
- **GRCh38, `chr`-prefixed contigs.** Pseudo-autosomal coordinates are GRCh38's; defaults
  are tuned for 30-40× PCR-free Illumina WGS.
- **Weak spots**: deletions of 50-300 bp (no local assembly, no count of reads spanning
  the reference allele; F1 0.39 against 0.46 for Manta on HG002) and events in segmental
  duplications. For small deletions, run an assembly-based caller beside SVengers.
- **Carriers assigned by cohort re-genotyping alone** (no own call) have low specificity;
  the family pages show the own-call status and filter on it by default. Such a carrier
  keeps the cohort site's breakpoints, which can overshoot its own event.
- **Panel of normals**: common CNVs leave the depth channel (see above); no panel ships
  with the repository. Stores and calls made with a panel by versions before the male
  chrX/chrY baseline fix (see `CHANGELOG.md`) must be re-called for men.
- **Mosaics**: autosomes only, segments ≥ 3 Mb; complete losses cannot be confirmed by
  BAF (no heterozygous sites left).
- **Karyotype**: only for genomes called with a panel of normals that is still at its
  recorded path; without one the chrX/chrY baseline comes from the threshold rule, and an
  XXY or XXX is called against XY or XX. Mosaic aneuploidies (45,X/46,XX, a mosaic
  trisomy) keep the euploid baseline: they are reported, not used as a baseline.
- **Impact score**: no triplosensitivity (gains of dosage-sensitive genes are
  under-scored), no 5'/3' distinction for partial deletions; inheritance and phenotype are
  not counted.
- The stored wave score is inflated by large CNVs; the report corrects it per row only.
- **Without BAF input** (`--snv-vcf` or `--vaf-bedgraph`) the allelic channel is empty
  everywhere downstream.
- `svengers manifest discover` only knows the GHFC directory layout.
- The HTML report and family pages are in French.

## Development

```bash
micromamba run -n svengers python -m pytest tests/ -q
micromamba run -n svengers ruff check src tests
```

or, with uv, `uv run --extra dev pytest tests/ -q`.

A checkout is used through an editable install, which compiles the Cython extension
(`src/svengers/extract/_cscan.pyx`) in place; a C compiler is needed (see
Installation). After editing a `.pyx` file, rebuild: `uv sync` does it by itself (the
`.pyx` files are in `tool.uv.cache-keys`), with pip rerun `pip install
--no-build-isolation -e .`. After a pysam upgrade in the environment, rebuild too (the
import of `svengers.extract.cscan` says so). `uv build` (or `python -m build`) makes the
sdist (Cython source, no generated C) and a platform wheel carrying the compiled module.
The scan's per-read loop is compiled (`scan_records`); its Python reference
(`extract.scan_engine = "python"`) is kept, and `tests/test_scan_engines.py` checks that
both give the same evidence bit for bit. Design and measurements:
[docs/design/cython-scan.md](docs/design/cython-scan.md).

Design notes, the decisions behind each component and the open work are in
`docs/ROADMAP.md`; release notes are in `CHANGELOG.md`.

Invariants worth knowing before contributing:
- downstream stages never re-read a CRAM: the evidence store is the contract;
- any change to the store's arrays or attributes bumps its schema version
  (`SCHEMA_VERSION` in `src/svengers/extract/store.py`);
- the feature schema (`src/svengers/filter/schema.py`) is append-only: trained models pin
  its hash;
- copy ratio is normalized to the diploid autosomal median (male chrX baseline 0.5) and
  copy-number states are absolute integers;
- positions are 0-based half-open internally; conversion happens only at VCF output;
- depth-only calls stay permissive at calling; specificity belongs to the filter stage.

## Citation and license

If you use SVengers, please cite it with the metadata in `CITATION.cff`.

MIT License — Alexandre Mathieu, Institut Pasteur (GHFC lab).
