# Changelog

## Unreleased (3.0.0, `dev/3.0`)

Development branch of the improvement plan; method changes land here and are listed by
milestone.

Pre-release **3.0.0.dev1** (2026-12-02): `dev/3.0` as of M2 (store schema 0.8, PoN 0.3, Cython
scan), published as `ghcr.io/bourgeron-lab/svengers:3.0.0.dev1` for the ghfc-ngs pilot. Calls
and filters are those of 2.8.0; not for production cohorts. Its GitHub release also carries
a stray `default.gitignore` (the `.gitignore` uv build writes in `dist/`); the release workflow
now uploads `dist/svengers-*` only.

Pre-release **3.0.0.dev2** (2026-12-10): `dev/3.0` as of M3 and the coverage-wave work below
(store schema 0.8, PoN 0.3 with an optional wave basis), published as
`ghcr.io/bourgeron-lab/svengers:3.0.0.dev2` for ghfc-ngs's wave QC and corrected coverage.
Calls differ from 3.0.0.dev1 (every M3 entry below); not for production cohorts.

- **Portable filter models** (M1): `models/v15` and `models/v12b` now ship
  `model_{del,dup}.npz` + `.json` (tree node arrays, baseline, isotonic thresholds), read
  with numpy alone, no pickle and no scikit-learn; scores are bit for bit those of the
  scikit-learn 1.7 pickles (SQ unchanged). `FilterModel.load` prefers them and falls back
  to the pickles with a deprecation warning. `manifest.json` gains the sha256 of every
  model file (checked at loading, before any unpickling), the library versions of training
  and export, and the format. `svengers model export <model_dir> <out_dir>` converts a
  pickled model directory and refuses to write unless the portable models reproduce the
  pickles exactly on 20,000 probe rows; `svengers model verify` re-checks a directory;
  `svengers train` writes both formats. `svengers filter` no longer imports scikit-learn.
  The pickles stay next to the new files for now. Tests: `tests/test_model_portable.py`.
  Format and verification: [docs/MODEL.md](docs/MODEL.md#model-files).
- **Reference caches on shared storage**: the GC/N and mappability caches in
  `--resources` are no longer renamed over an existing file. A replacement made the
  reads of jobs holding the old file open fail with "Stale file handle" on NFS (four
  Platinum benchmark jobs starting together on an empty resources directory); the
  first finished copy now stays (`os.link`, atomic, no replace), and temporary names
  are unique across nodes, not only per PID.
- **Benchmark**: the HG002 evaluation job creates `hg002/eval/` before writing its
  logs there (every `bench compare` failed on the first run of a tag).
- **Mappability per bin** (M2, design D-B1). New `[reference] mappability_bedgraph`: a
  GenMap bedGraph (k 100, E 2) of the reference FASTA, recipe in step 5 of
  `workflows/build_grch38_resources.sh`. When set, `call` caches per bin the mean GenMap
  value and the fraction of uniquely mappable positions in `--resources`, like the GC/N
  tracks (`reference.build_mappability`, `MappabilityTracks`); nothing in the store and
  no calling change yet. `configs/ghfc.toml` points at the GHFC build. Details and the
  cross-check against GIAB: [docs/RESOURCES.md](docs/RESOURCES.md#mappability-30-optional).
- **Production panel rebuilt as PoN 0.3**: `dp_founders299.pon03.zarr`, from the same 299
  stores as the 0.2 panel; the 182 profile arrays are identical to the 0.2 panel's and a
  real call gives the same VCF and store with either. The Nextflow default `params.pon`
  now points at it.
- **Panel of normals schema 0.3** (M2). `call` with `--pon` keeps the GC-corrected
  depth before the panel as `<contig>/depth_gc` (its `depth_corr` is the PoN-normalised
  depth; without a PoN nothing changes and no `depth_gc` is written). `pon build`
  reads `depth_gc` when the store has it, else `depth_corr` of a store called without
  a PoN as before, and refuses a store called with a PoN that has no `depth_gc`
  (before, it built silently from depth already divided by a panel). The panel adds
  `het_density_<stratum>` (founders' heterozygous sites per kb per bin, VAF in
  (0.15, 0.85), per sex on chrX/chrY; not read by calling yet) and the attributes
  `input_schemas`, `depth_inputs`, `depth_input`, `baf_sources`, `het_vaf`. The depth
  profiles are computed as before: built from the same stores without a PoN, a 0.3
  panel's profile arrays are identical to a 0.2 panel's, and `call` in variance mode
  (production) gives the same depth, masks, spreads and calls with either. Schema 0.1
  and 0.2 panels are still read. **SVD denoising** (`pon build --denoise-k`, read in mask
  mode only; off by default and never used in variance mode, so production is
  unaffected): the sample's log-ratio is centred on the panel mean (new `svd_mean`)
  before projecting, the coefficients are fitted by least squares on the sample's bins
  neither masked nor at zero depth (its zero-depth bins entered at log2(10⁻³) = −10
  and drove the fit), optionally by Huber IRLS (`[segment] pon_svd_robust`, default
  false); at build time a founder's masked and zero-depth bins enter the SVD at the
  panel median. Tests: `tests/test_pon03.py`.
- **Evidence store schema 0.8** (M2): the CRAM scan records more of what it sees, and no
  caller reads it yet: every VCF and table is unchanged (golden test: only the new store
  arrays and the schema version moved). New, all optional for readers (absent from older
  stores, which 0.1-0.7 readers still accept): `pe/strand` (both reads' strands: ++ vs
  -- pairs, inter-contig orientation), `oea/` (one-end-anchored reads, which were
  dropped), `cig_ins/` (CIGAR insertions ≥ `extract.min_cigar_ins`, 20 bp, with their
  bases), `cig/end` and `cig/net` (a deletion run's reference end and D minus I; `svlen`
  keeps its sum-of-D meaning), attributes `read_length` and `complete` (true once `call`
  finished; `EvidenceStore.complete`, readers warn on a store without it). The mate MAPQ
  (`pe/mate_mapq`, `MQ` tag) and supplementary alignments of clipped reads (`sa/`, first
  `SA` alignment) need the CRAM aux tags (+20 % decoding, +10-15 % scan time on a
  bwa-mem2 + samblaster CRAM): off by default, `extract.aux_evidence = true` turns them
  on. `call --evidence-store` copies the new arrays when its source has them, and still
  re-calls from 0.7 stores. `svengers baf` no longer stamps a store with the current
  schema: it keeps a 0.7+ store's version (older ones move to 0.7 as before). Layout:
  README, [Evidence store](README.md#1-calling-svengers-call). Tests:
  `tests/test_scan_evidence.py`. The 0.8 layout also includes `<contig>/depth_gc`
  (PoN 0.3 below), written by `call --pon`.
- **Reference-allele tracks and all-MAPQ depth** (M2, store schema 0.8, no version bump:
  0.8 is unreleased and readers treat the arrays as optional; decisions in
  [docs/design/store-0.8-reference-reads-and-depth.md](docs/design/store-0.8-reference-reads-and-depth.md)).
  The CRAM scan (both engines, bit for bit) writes `<contig>/ref/span`, uint8 every 25 bp:
  the reads (MAPQ ≥ 10, no clip, CIGAR deletion or insertion recorded in `sr/`, `cig/`,
  `cig_ins/`) whose aligned block covers 20 bp on each side of the grid point; and
  `<contig>/ref/gap`, uint8 every 100 bp: the concordant FR pairs (|TLEN − μ| ≤ 3σ, counted
  at the leftmost read, no junction feature on either mate) whose unsequenced gap covers
  it; both saturate at 255. The mate's feature test is its aligned span
  (`pos + TLEN − mate_pos` ≤ read length − 15 means clipped) by default, its `MC` and `MQ`
  tags with `extract.aux_evidence` and `ref_gap_mate_rule = "mc"`. New
  `<contig>/depth_allmq` (float32, the store's bins): on the CRAM path the scan counts read
  starts at every MAPQ beside `depth_raw`; on the fast path it is read from a
  `mosdepth -Q 0` 1 kb median bedgraph (`call --depth-allmq-bedgraph`, manifest column
  `depth_allmq_bedgraph`, discovered as `<ID>.by1000.q0.bedgraph.gz`, passed by the
  Nextflow `SVENGERS_CALL` and the SLURM array script), else the scan counts all-MAPQ read
  starts per 1 kb bin (`depth_allmq_source = "scan-fallback"`: read starts, not median
  coverage). Attributes `ref_span_stride`, `ref_span_anchor`, `ref_span_min_mapq`,
  `ref_gap_stride`, `ref_gap_z`, `ref_gap_mate_rule`, `depth_allmq_source`,
  `depth_allmq_min_mapq`; configuration `[extract] ref_span_stride` (25),
  `ref_span_anchor` (20), `ref_gap_stride` (100), `ref_gap_z` (3.0), `ref_gap_mate_rule`
  (span). Readers: `EvidenceStore.ref_span`, `ref_gap`, `depth_allmq`,
  `ref_tracks_meta` (None on a store without them). `call --evidence-store` copies them.
  No caller reads them yet: every VCF and table is unchanged (golden test: only the store
  digests moved, by the new arrays and attributes). Tests: `tests/test_ref_tracks.py`
  (a brute-force pysam reference, `tests/ref_tracks_bruteforce.py`, checked by hand and on
  simulated reads; both engines equal to it), `tests/test_scan_engines.py`.
- **Reproducible environment**: `containers/environment.linux-64.lock`, an explicit lock
  (140 packages with URLs and md5) generated from `environment.yml` by `containers/lock.sh`.
  The Docker and Apptainer images and CI's conda job install from it; svengers is added with
  `pip install --no-deps`; the base image is pinned by digest.
- **Images usable from Nextflow and Apptainer**: the Docker image puts its environment on
  `PATH` (`/opt/conda/bin`), so `svengers` runs without the micromamba entrypoint, which
  `apptainer exec` and Nextflow tasks never run; the lock gains `procps-ng` (added by
  `containers/lock.sh`, not `environment.yml`, since it is Linux-only) for the `ps` Nextflow
  reads task metrics with, nothing else re-resolved. CI, the release smoke test and the
  Apptainer `%test` run `svengers` and `ps` without the entrypoint.
- **Pre-release images**: a tag such as `v3.0.0.dev1` or `v3.0.0rc1` is published to ghcr
  under its own tag for pipelines to pin, but marked a pre-release on GitHub and never pushed
  as `:latest`. Any release tag must now equal the package version (`pyproject.toml` and
  `svengers.__version__`), or the release stops before building.
- **Cython build** (M2, groundwork for porting the CRAM scan): the package is built with
  setuptools + Cython (pinned: setuptools 84.2.1, Cython 3.3.2) instead of hatchling,
  and carries a first compiled module, `svengers.extract._cscan`, which cimports pysam
  and reads htslib's `bam1_t` directly: `clip_lengths(rec)` (the leading and trailing
  soft clips as `scan_contig` reads them) and `count_flags(af, contig, start, stop)`
  (records of a region by flag category, iterated in C; `n_reads` is the scan's).
  Not used by the scan yet: calls are unchanged. Tests against the pure-Python
  equivalents on synthetic BAM and CRAM files: `tests/test_cscan.py`. The extension is
  required (no fallback) and is refused at import (`svengers.extract.cscan`) when built
  against another pysam version. Installing from source now needs a C compiler; uv
  builds against the pysam of `uv.lock`, conda environments add
  `containers/build-environment.yml` (compiler, Cython) and install with
  `--no-build-isolation`. The Docker and Apptainer images compile the wheel in a builder
  stage and install it over the unchanged runtime lock (no compiler in the image). CI
  builds the extension in the conda and uv jobs, and a `wheel` job checks the wheel
  carries the compiled module and the sdist the `.pyx` only. The bioconda recipe is no
  longer `noarch`. Plan: [docs/design/cython-scan.md](docs/design/cython-scan.md).
- **Compiled CRAM scan** (M2): the per-read loop of `scan_contig` runs in Cython
  (`svengers.extract._cscan.scan_records`), reading flags, positions, CIGAR, sequence,
  qualities and the MQ/SA tags from htslib's `bam1_t` without an `AlignedSegment` per
  record, and filling the same typed buffers as before. Evidence, store and calls are
  unchanged: the Python loop is kept as the reference (`[extract] scan_engine = "python"`,
  or `svengers call --scan-engine python`; default `"cython"`), and
  `tests/test_scan_engines.py` checks the two give every array bit for bit on BAM and
  CRAM, aux on and off, with and without the read-start depth (hand-written edge cases
  and randomized records); MQ and SA tags in unusual forms go through the Python helpers.
  Scan time per record on a synthetic 30x contig (one process): BAM 844 → 353 ns, CRAM
  747 → 260 ns (aux off) and 861 → 338 ns (aux on), 2.2-3x; what is left is htslib's
  decoding (the loop adds 7-10 ns to it). Design and measurements:
  [docs/design/cython-scan.md](docs/design/cython-scan.md).
- CI on `dev/**` branches, uv-locked tests on Python 3.11 and 3.13; golden-output test on a
  simulated trio (`tests/test_golden.py`); `svengers.report` split into modules (pure move);
  one-command benchmark (`workflows/benchmark/`).
- **Junction support per size class** (M3, plan item 4.1a): a carrier's expected junction
  reads (discordant pairs, split reads and CIGAR gaps) per unit of haploid coverage were
  0.12 × dosage, 5-15× too low; they are now fitted on HG002 per size class (< 150 bp,
  150-300 bp, 300 bp-1 kb, 1-5 kb, ≥ 5 kb) and genotype, with a negative-binomial overdispersion per class:
  `[genotype] junction_size_edges`, `junction_rate_het`, `junction_rate_hom`,
  `junction_overdispersion`. 6-17 % of HG002's true carriers have no junction read; the
  CRAM and the fast path agree within 0.01. Tests: `tests/test_junction_rates.py`.
- **Reference channel for 0/1 vs 1/1** (M3, plan item 4.2a, store schema 0.8): `call`
  counts the reads (`ref/span`) and concordant pairs (`ref/gap`) spanning both breakpoints
  of each call, refined to the genome's own clip pileup (`svengers.genotype.refcounts`),
  and writes them as `FORMAT/RR` and `FORMAT/RP`. A beta-binomial on alt / (alt + reference),
  fitted on HG002 per size class (`[genotype] ref_size_edges`, `ref_rho_*`, `ref_kappa_*`,
  `ref_eps2_*`; pairs from 1 kb only, `ref_pair_min_bp`), decides het against hom only;
  carrier status stays with the alt-count model (a beta-binomial alone called 95 % of
  carriers 0/0). Only where the event cannot slide along a tandem repeat by more than
  20 bp (`ref_max_slide`): 39 % of HG002's deletions under 300 bp slide further, and an
  alt read there matches the reference. `[genotype] ref_channel = false` turns it off;
  stores before 0.8 have no reference counts and genotype as before. HG002, genotypes
  forced at the true deletions: accuracy 0.487 → 0.501 (het → hom errors 450 → 27);
  called-and-matched deletions on the fast path 0.649 → 0.654 (1-5 kb 0.736 → 0.782).
  Calls and F1 unchanged on Platinum and HG002. Tests: `tests/test_ref_genotype.py`.
- **Per-site Hardy-Weinberg genotype priors** (M3, plan item 4.3a, C.2): the genotype
  tables keep each sample's genotype likelihoods (`pl0`-`pl2`, phred, flat prior), and
  `cohort-filter` runs an EM over them per site and re-weighs GT and GQ at Hardy-Weinberg
  priors at the site's frequency (`INFO/EM_AF`), in runs of at least 50 genomes
  (`--hwe-priors/--no-hwe-priors`). The likelihoods' 0/0 junction term is a background
  fitted on HG002 at dataset_paper PASS deletion sites (`junction_rate_ref`,
  `junction_overdispersion_ref`; a non-carrier collects 0.06-0.10 junction reads per unit
  of coverage there, against the 0.01 of `mismap_rate`, which made the EM frequency run
  away); GT, GQ and RQ keep the mismap term. Tables written before keep their genotypes.
  dataset_paper (2,670 genomes, re-genotyped): Mendelian violation rate 3.61 % → 2.62 % of
  carrier genotypes, transmission 0.760 → 0.810, genotype-only de novo 16,479 → 10,838,
  PASS sites 392,106 → 385,345. Tests: `tests/test_hwe.py`,
  `tests/test_junction_background.py`.
- **UnverifiedJunction** (M3, small deletions): `genotype` checks, at DEL sites below
  1 kb (`[genotype] clip_verify_max_size`, needs `[reference] fasta`), whether the 25 bases
  of each counted clip nearest the junction align across the deletion (± 15 bp, ≤ 2
  mismatches), and stores the verified clips in the table column `srv` (65535: not
  measured, as in older tables); `genotype` 4.8 → 7.0 min per genome, genotypes unchanged.
  `cohort-filter` pools them over the carriers (`INFO/JUNC_VCLIPS`, `JUNC_VERIFIED`,
  `JUNC_VCARRIERS`) and flags `UnverifiedJunction` where ≥ 10 clips over ≥ 3 carriers are
  verified in ≤ 5 % of cases (`--verify-max-frac`, 0 disables; `--verify-max-size`,
  `--verify-min-clips`). Exempt: sites with no clip verified, a breakpoint spread over
  50 bp (`--verify-max-spread`), fewer than half precise calls (`--verify-min-precise`)
  or rescued: their clips place at a size of their own, and HG002 carries them as often as
  real sites. On 100 dataset_paper genomes, at matched frequency, the verified fraction
  separates sites HG002 carries from the others with AUC 0.90 at 50-150 bp and 0.79 at
  150-300 bp. dataset_paper: PASS sites 385,345 → 198,482; HG002 carries the removed
  sites at 3 % of their cohort carrier frequency (real sites ~60-70 %, the breakpoint
  matching loss). Tests: `tests/test_clipverify.py`.
- **Family runs at a reference cohort's frequency** (M3, plan item 4.3b): in runs of fewer
  than 50 genomes, which cannot estimate a frequency, `cohort-filter --known-sites` takes
  the genotype priors from the matching reference site, at (AC + ½) / (AN + 1)
  (`INFO/PRIOR_AF`); unmatched sites keep the per-sample genotypes, `--no-hwe-priors`
  turns it off. HG002 alone against dataset_paper (HG002 not in it), deletions in the GIAB
  regions at reference-PASS sites: carrier precision 0.37 → 0.60, zygosity 0.945 → 0.975.
  30 trios alone against the other 2,580 genomes: Mendelian errors per deletion site
  0.082 → 0.063, genotypes equal to the full-cohort run's 0.74 → 0.96. Tests:
  `tests/test_hwe.py`.
- **Junction density per genome** (`clip_rate`): `call` records the soft clips stored per
  Mb of autosome per 1× coverage as the store attribute `clip_rate` (stores before it:
  measured from the array lengths, `qc.store_clip_rate`); the report's sample table and KPIs
  and the export's QC table show it, with the QC flag `junction_dense` from 1,000 (no
  export schema change). dataset_paper: median 138, p99 570; the five genomes `call` ran out
  of memory on at 24 GB were the top five (3,145-4,011), and `call`'s memory follows the
  rate (Spearman 0.87), not coverage. The Nextflow `SVENGERS_CALL` retry asks 48 GB instead
  of 72 GB (those genomes peak at 31-32 GB). Calls unchanged. Tests: `tests/test_qc.py`,
  `tests/test_export.py`.
- **ForcedOnly cohort sites** (M3, plan item 4.3c): `merge` writes `FORCED_FRAC`, the
  share of a site's members whose genotype `filter` forced to non-reference (`INFO/NONREF_GT`:
  0/0 by the genotype prior alone), and `cohort-filter` flags `ForcedOnly` where all of
  them were (`--no-forced-only` to turn off). Site lists and IDs are unchanged (same digest),
  so existing genotype tables are reused. dataset_paper (M3 run, 2,670 genomes): PASS DEL
  sites 69,588 → 47,154, DUP 17,088 → 14,128; a carrier child violated Mendelian
  inheritance at 58 % of the removed sites (50 bp-1 kb). Cohort gate OK; de novo DEL
  5,841 → 5,593, confirmed de novo DEL 147 → 140, MVR and transmission unchanged. The
  per-sample forcing stays: on Platinum Truvari scores 0/0 calls, so its weak PASS
  deletions are a filter question, not a genotype one, and letting the Hardy-Weinberg
  posterior decide the forced genotypes doubled the PASS DEL sites (fewer carriers' clips
  for `UnverifiedJunction`).
- **Inversion pair floor** (M3, cohort inversion sites): new per-sample FILTER `InvLowPairs`
  on inversions with fewer same-strand pairs (both junctions) than 0.125× the coverage, half
  of what a heterozygous inversion gives. dataset_paper had 111,806 PASS inversion sites, more
  than PASS deletions: mostly private imprecise calls at 3-4 pairs, whose number per genome
  grew with coverage because the pair thresholds are counts; a carrier child broke Mendelian
  inheritance at 85-96 % of its imprecise calls under the floor. Platinum: inversion calls
  297 → 234, Truvari precision 0.354 → 0.423, recall 0.416 → 0.410; other types unchanged.
  dataset_paper (the rule applied to the 2,670 filtered VCFs, then merge, genotype and
  cohort-filter): PASS inversions per genome 249 → 214 (median), PASS inversion sites
  111,806 → 53,839, violation at their child-carrier trio-sites 0.61 → 0.51, de novo
  inversions 18,520 → 6,864 (confirmed 9,906 → 2,357); DEL/DUP unchanged. Cohort gate OK
  (MVR median 0.0216 → 0.0234: 59,000 fewer sites in its denominator). Tests:
  `tests/test_inv.py`.
- **Benchmark**: `rg_sample` in the job library reads the whole BAM header (`grep -m1` made
  samtools exit on SIGPIPE, 141 under `pipefail`; two Platinum jobs failed this way).
- **One sex and ploidy per sample** (W3a, correctness). Before, `cohort-filter`,
  `ped-annotate` and the report each decided a sample's sex on their own (from different
  sites, with or without the PARs, with or without the pedigree), and the counts ignored it:
  a man's `1/1` on chrX counted two alleles in `AC` and `AN`, and women were genotyped 0/0
  on chrY. Now the genotype table records the store's chrY copies next to chrX
  (`ploidy_y`; older tables: XY from one chrX), `cohort-filter` writes one
  `##svengers_ploidy` header line per sample (chrX, chrY, source, pedigree sex, mismatch
  flag) and `ped-annotate` and `bench` read them. Outside the PARs a man's chrX and chrY
  genotypes are haploid (`0`/`1`, one allele of `AN`), and women have no genotype on chrY
  (`.`, out of `NS` and `AN`; the trio tools read a son's chrY trio-sites from him and his
  father); the PARs are diploid for everyone, and the chrX sites that
  decide the sex no longer include them. A text table, which has no store ploidy, falls back
  to the chrX genotypes only with ≥ 10 of them, else to the pedigree sex (it used to read as
  XX). The report reads a haploid `1` as `1/1`, as before. Pedigree and manifest share one
  sex parser (`1`/`2`, `1.0`/`2.0`, `M`/`F`, `male`/`female`); a parent that is the
  individual itself, or one sample as father and mother, is dropped with a warning (no trio),
  and a father of female sex or a mother of male sex is reported. On chrY outside the PARs
  the trio tools (`ped-annotate`, `bench trios`) read the son and his father: the mother has
  no genotype there (`.`, empty GQ, which the cohort gate and the report now skip). Before,
  `genotype` already left women uncalled on chrY at deletions and duplications, so those
  trios were silently skipped. dataset_paper (the M3 tables, cohort-filter and ped-annotate
  again): autosomes byte for byte identical; all 2,670 sexes from the stores (1,509 XY,
  1,160 XX, one XXX; one XXY flagged `Mismatch`, since these tables predate `ploidy_y`); PASS
  chrX sites outside the PARs: `AN` 22.41 M → 16.08 M, `AC` 239,003 → 188,765; PASS chrY
  sites: `NS` 341,750 → 273,129, `AC` 46,986 → 25,822; 7 chrX sites change `CohortArtifact`
  (the XXX founder leaves the HWE test), PASS sites unchanged. Trio report: 157,813 chrY
  rows more (deletions and duplications). Cohort gate OK: de novo 13,151 → 13,168 (chrY DEL
  +11, DUP +6), confirmed de novo unchanged (2,534), MVR median 0.0234 → 0.0235. New module
  `svengers.sexes`; tests: `tests/test_sexes.py`, `tests/test_cohort.py`, `tests/test_ped.py`,
  `tests/test_bench_cohort.py`.
- **Pseudo-autosomal regions at their copies** (W3a, correctness). GRCh38 hard-masks the
  chrY PARs, so a man's chrY PAR reads map to chrX, where his PARs carry two copies; `call`
  (HMM and genotyper), `genotype` and `cohort-filter` read them at one, as the rest of his
  chrX. With `--pon` the panel's male profile divided them by 0.5 on top (a man's PAR ratio
  is stored at 0.5 like the rest of his chrX, raw depth ~1.0), so a heterozygous deletion
  there fell between states. Now chrX's PARs are read at the chrX + chrY copies (two in a
  man or a woman, three in an XXY, one in an X0) and the ratio is rescaled by the inverse
  of the panel profile's level where it is read (the stored depth is unchanged); the HMM
  takes a per-bin baseline (`Segment.baseline`) and cuts its segments at the PAR boundary.
  The genotype table records `ploidy_par`, and `cohort-filter` genotypes the PARs at it
  (tables before 3.0: at the chrX ploidy, as before); `AN` counts at most two alleles per
  genotype, and HWE in the PARs takes the men whose tables carry `ploidy_par`. A man's
  chrX noise (`sigma0`) is no longer fitted partly on his PAR bins. Platinum: the women's
  calls are identical, the son's change in his PARs only (non-PASS DUPs 524 → 250, most a
  whole PAR at two copies read as a gain); metrics unchanged. HG002: changes in the PARs
  only, v5q DEL TP ±2, FP unchanged. dataset_paper re-genotyped (2,670 tables): outside
  chrX identical, women's chrX identical, men's chrX outside the PARs 0.016 % of
  genotypes changed; in the PARs men's genotypes now follow the women's (DEL 0/1 43.9 %
  and 1/1 0.25 %, women 42.6 % and 0.08 %; before, 41 % of men's were 1/1). cohort-filter:
  autosomes identical, no FILTER change on chrX outside the PARs, PAR PASS sites 752 → 687
  (men join the HWE test of the PAR artifact sites), no sex `Mismatch` left. Cohort gate
  OK: de novo 13,168 → 13,088, confirmed 2,534 → 2,531, MVR median 0.0235 → 0.0236. Tests:
  `tests/test_sexes.py`, `tests/test_hmm.py`, `tests/test_likelihood.py`,
  `tests/test_regenotype.py`, `tests/test_cohort.py`.
- **Depth noise of one-copy contigs** (W3a, correctness). `fit_sigma0` fits the noise on the
  bins within 30 % of the contig's baseline: 0.35-0.65 on a man's chrX and chrY, narrower
  than the noise of 100 bp bins (sd ~0.17 at 0.5), so the MAD of what it kept gave him half
  a woman's sigma0 (Platinum: 0.09 against 0.15-0.21), and his chrX, chrY and PARs broke
  into noise segments. The window now keeps the bins within 0.3 of the baseline (the copy
  states are 0.5 apart whatever the ploidy), or within 30 % of it above two copies:
  unchanged for women, the autosomes and trisomies. Platinum: the women's calls identical; the son's
  non-PASS calls drop by about 3,000 on chrX and 600 on chrY, and in his PARs to the
  women's level (DUP 250 → 41, DEL 272 → 136; the women 36-62 and 83-143); his PASS calls
  +15 (chrX truth TP 125 → 129, FP 195 → 206); metrics unchanged. HG002: CRAM path chrX
  and chrY non-PASS −550, v5q DEL FP +1; cohort fast path (1 kb, PoN) 3 calls. 100 men and
  20 women of dataset_paper re-genotyped (1 kb, PoN): women and autosomes identical; men's
  genotypes change for 0.10 % of chrX rows outside the PARs, 0.18 % in the PARs and 0.22 %
  on chrY (mostly 0 → carrier, junction evidence no longer outweighed by a too narrow
  depth noise), GQ mostly −1. The golden son's CRAM-path calls lose eight chrX noise calls
  (two PASS); the planted chrX deletion stays. dataset_paper in full (2,670 genomes
  re-genotyped with the next entry, whose tables are identical; cohort-filter, ped-annotate):
  autosomes identical, 6 PAR sites leave PASS (`CohortArtifact`), PASS chrX carriers outside
  the PARs 181,420 → 180,750; cohort gate OK, de novo 13,088 → 13,077, confirmed de novo
  (2,531) and MVR median (0.0236) unchanged. Test: `tests/test_hmm.py`.
- **Haploid genotypes in the sample VCFs** (W3a). Where a sample has one copy (a man's
  chrX outside the PARs, his chrY) `call` wrote its genotypes `0/0` and `1/1`, two alleles
  of one copy, unlike the cohort VCF since 3.0. The genotyper now gives the haploid
  genotypes `0` and `1`; `filter` writes every one-copy record haploid, whatever the call
  VCF had (so VCFs called before 3.0 come out haploid when filtered again), the inversions
  and insertions included (a carrier at any allele fraction is `1`), and gives a PASS `0`
  its haploid non-reference genotype. The readers (merge, `ped-annotate`'s own calls,
  `bench pregate`, `regenotype`, Truvari) take any `1` as a carrier and were unchanged; the
  genotype tables keep the pair (`1/1`, `nalt` 2) so that tables of every version read
  alike (`sexes.table_gt`). Platinum and HG002: every record identical but its GT, which
  changes only for the men on chrX outside the PARs and on chrY; metrics identical. 25
  genomes of dataset_paper (20 men) filtered by the previous version and by this one: the
  same records field for field but GT, haploid on one-copy records of every type (`0/0` →
  `0`, `0/1` and `1/1` → `1`), and the same merge members and own calls in all 25; the
  genotype tables of 120 genomes are identical. Golden outputs: the son's chrX deletion is
  `1` in his call, filtered and CRAM-path VCFs; the cohort outputs are unchanged. Tests:
  `tests/test_sexes.py`, `tests/test_nonref_gt.py`, `tests/test_likelihood.py`.
- **Inversions on the family pages and in the export; genotypes as the VCFs write them**
  (W3a, review C7 and its GQ/FT item).
  - Inversion sites reach `report --family-events`: the events page and the family export
    (`svtype` `INV`), one row per site (a collapsed span would move the breakpoints), with
    the children's inheritance labels, no copy-number support, and an impact from the
    coding genes a breakpoint cuts, scored as an intragenic duplication (2I: 0.45 for an
    HI 3 or dominant NDD gene). The cohort page counts them and lists the rare ones; its
    de novo tables, carrier-load guard, per-sample table and large-CNV alert stay on
    deletions and duplications, as calibrated (dataset_paper: 2,404 confirmed de novo
    inversions in 75 children, 1,446 in one).
  - Haploid genotypes as written (`0`, `1`, `.`) on the pages, in the export and on
    sub-threshold rows, from the cohort header's ploidy. The CN support and the
    sub-threshold copy-number test read against the carrier's copies: a man's chrX
    deletion is CN 0, a duplication CN ≥ 2 (before, CN 1, his normal level, counted as a
    loss).
  - A `FORMAT/FT=WeakSupport` genotype reads as missing on the pages and in the export, as
    `ped-annotate`'s trios read it.
  - `ped-annotate`'s carriers in other families still count every non-reference genotype.
    Counting only the confident ones (GQ ≥ 20, no `WeakSupport`), as the review proposed,
    confirmed 11 more PASS deletions and duplications on dataset_paper, every one at a
    site many unrelated samples carry weakly (a 47 kb duplication with 119 `WeakSupport`
    carriers outside the family), and 1,657 more inversions; the reason is now in the code
    and a test.
  - Export rows in karyotype order (chr2 before chr10); `docs/EXPORT.md` gives the
    `denovo_weak` and `denovo_genotype_only` codes, the inversion rows and the haploid
    genotypes (`schema_version` stays 1: codes added).
  - 25 families of dataset_paper (130 genomes, 24 with a page) reported by the previous
    version and by this one on the same cohort VCF: the family sections of the cohort page
    identical; 23,865 inversion rows added to the exports; about 25,000 genotypes of men on
    chrX and chrY outside the PARs written haploid; 3,655 of their deletion rows lose a
    "strong" support that rested on CN 1 and 49 duplications gain it; `WeakSupport` read as
    missing blanks 493 genotypes and removes 426 deletion and 1,200 duplication rows the
    family carried only weakly; per-sample genotyped and carrier counts −0.06 % and −0.18 %
    (median), no carrier-load flag changed. Golden: the father's and son's genotypes at the
    family's chrX deletion are `0` and `1` in the export. Tests: `tests/test_qc.py`,
    `tests/test_export.py`, `tests/test_denovo_own_call.py`.
- **Cohort sites independent of the input order and written at their precise members;
  `pon artifacts` on cohort-filter's rules; breakend recurrence by family** (W3a, review
  2026-12-01).
  - `merge` swept each contig's calls by start, ties in the order of the input VCFs, and
    its greedy centroid clustering built other sites from another manifest order:
    reversing dataset_paper's 2,670 VCFs changed the members of 20,337 sites (DEL 9,382,
    DUP 10,283, INV 672). Calls are now swept by (start, end, sample), and the forward,
    reversed and shuffled manifests give byte-identical sites. Against the sites of the
    manifest order, the members of DEL 7,851, DUP 9,450 and INV 565 sites change: one
    order's clusters for another's.
  - A site is written at the median start and end of its precise members (of all of them
    when none is precise); calls still join on the centroid of all members. The median of
    all members took in the breakpoints of imprecise calls, off by up to an insert size,
    and moved inversion sites past the 30 bp within which `inv.measure` checks a carrier's
    clips, so carriers fell to 0/0. Only the sites with both kinds of member move: DEL
    9,953 (median shift 29 bp, start and end summed), DUP 8,392 (37 bp), INV 1,389 (177 bp,
    p90 640 bp). At those sites strict de novo inversions drop 246 → 97, and at the 824
    that stay PASS the violating trio rows drop 3,134 → 2,942 (the rate stays at 0.49:
    there are fewer child carriers); PASS violation rate DUP 0.404 → 0.385, DEL 0.141 →
    0.144. Clustering on the precise members' median as well changed the members of about
    15,500 more sites, with more violations at them (PASS DEL 0.103 → 0.111, DUP 0.383 →
    0.389, INV 0.216 → 0.249), and was dropped.
  - `pon artifacts` flagged loci on the absolute `INFO/GTR_DISC` ≥ 0.5, which
    cohort-filter abandoned: it also fires where re-genotyping finds more carriers than the
    callers nominated, the genotyper being more sensitive (the causal SHANK3 deletion of
    PMS: 6 nominators, 64 carriers). It now applies cohort-filter's `CohortArtifact` rules,
    with their strict comparisons: founder AF above `--min-af` with HWE_P below
    `--max-hwe-p`, or ≥ 3 nominating samples of which re-genotyping keeps fewer than half
    as carriers (`NSAMPLES`, `NCARRIER`; a VCF without them is refused). A locus is
    labelled `HWE` only when that rule flags it (before, whenever HWE_P was below the cut).
    dataset_paper's cohort VCF: 328,120 → 254,987 loci, those flagged on GTR_DISC DEL
    54,614 → 225, DUP 13,449 → 220, INV 5,332 → 0.
  - `bnd` counted a junction recurrent in ≥ 5 genomes (or 1 % of them), so a
    translocation in five sequenced relatives read as recurrent, and a terminal loss at it
    lost its mechanism. With `--pedigree` (the Nextflow workflow passes its own) recurrence
    counts families, a genome outside the pedigree being a family of its own; without it
    every genome is one, as before. dataset_paper (1,207 families): the cut goes from 27
    genomes to 13 families; 80,467 junctions in ≥ 13 families but fewer than 27 genomes
    become recurrent (TRA 40,905, FOLD 27,260, INV 12,302), 5,900 in ≥ 27 genomes of ≤ 12
    families stop being so (TRA 5,676), 1,038 fold-back and inversion junctions become
    `common`; kept junctions 1,302,940 → 1,228,373.
  - Terminal losses read the padding base as their start (`bnd._pass_calls` took POS);
    they read the internal span, as the other VCF readers: 21 of dataset_paper's 27 start
    1 bp later, mechanisms unchanged.
  - Cohort gate on dataset_paper (merge, 2,670 genomes re-genotyped, cohort-filter,
    ped-annotate) OK: PASS sites DEL 47,109 → 47,087, DUP 14,104 → 14,111, INV 53,836 →
    53,871; de novo DEL 5,546 → 5,592, DUP 668 → 686; confirmed de novo DEL 138 and DUP 36
    unchanged, INV 2,357 → 2,208; MVR median 0.0236 and transmission median 0.815
    unchanged. Sites with the same members and coordinates keep their genotypes and trio
    rows. Tests: `tests/test_cohort.py`, `tests/test_pon.py`, `tests/test_bnd.py`.
- **VCF details; a missing bedgraph contig, empty inputs and repeated samples are errors**
  (W3a, review 2026-12-01).
  - VCFs written from scratch declare `##fileformat=VCFv4.3`, as the README said (pysam
    wrote 4.2), and `SVLEN` and `HOMLEN` as `Number=.`, as the 4.3 specification does.
    SVengers reads the first value (`vcfout.info_one`), so VCFs of earlier versions read as
    before; a header copied from an input VCF keeps that file's version.
  - `REF` is the reference base at `POS`, where it was `N`: sample calls (`call`), the
    inversions and insertions `filter` adds, and the cohort sites (`merge`, from its
    `--fasta`); `N` where the reference has an IUPAC code, which VCF 4.3 does not allow in
    `REF`, as the breakend VCF wrote until now. `merge` stops on calls of a contig absent
    from that reference.
  - A precise junction's micro-homology is its `CIPOS` / `CIEND`. The review asked for
    `(0, HOMLEN)`, the convention of Manta and DELLY, which left-align the junction; SVengers
    places it where the split reads put it, so the homology can run both ways: `(-b, f)`, `b`
    and `f` the bases it can slide to the left and to the right, `HOMLEN = b + f`. A depth
    or pair call refined by the junction takes its interval (it was set to `(0, 0)`).
    Before, precise calls had no `CIPOS` (read as `(0, 0)`) whatever their `HOMLEN`. The
    filter reads precision from `IMPRECISE` alone, so scores do not move.
  - The breakend VCF's `GT` is `0/1`, `1` on a one-copy contig (a man's chrX and chrY,
    from the store's ploidy), where it was missing: every record is a carrier, and zygosity
    is not estimated.
  - A depth bedgraph with no row for a contig being called stops `call`. It was read as
    zero depth with a warning: a missing chrX made a whole-chromosome loss and a male
    karyotype. mosdepth writes a row for every contig of the alignment header, so such a
    bedgraph is of another reference or truncated. Of the 4,169 GHFC 1 kb bedgraphs (2,960
    in the run manifests), one, in no manifest, names its contigs `1`, `2`, … and would have
    been called as zero depth everywhere; the others have chr1-22, X and Y.
  - Empty inputs: with `--jobs` above 1, `report` found no region in an indexed VCF without
    records and stopped on an `IndexError` (it now reads the file in one pass); `cohort-filter` on zero
    sites refused every genotype table as empty ("No genotype tables"); a figure without a
    labelled line no longer asks for a legend.
  - Repeated samples: two genotype tables of one sample stop `cohort-filter`, where the
    second replaced the first; a `sample_id` repeated in the Nextflow manifest stops the
    workflow before any job (it ran twice and published over itself; `svengers manifest
    validate` already refused it).
  - Validation on dataset_paper. Cohort: `merge` with the reference gives the dev/3.0 sites
    and members, `REF` aside (A 162,359, C 170,028, G 165,113, T 155,254, N 88);
    `cohort-filter` and `ped-annotate` give identical records but `REF`, identical trio
    report and summary; the header differs in the version and `SVLEN`'s `Number` only, and
    bcftools selects the same 28,757 records with `INFO/SVLEN<-1000`. Re-call of two genomes
    (a man and a woman, from their stores with the production bedgraphs and panel), old vs
    new code: same records, `FILTER`s and scores; `REF` a base at 99.7 % of them; `CIPOS` /
    `CIEND` on the 8,132 and 8,338 precise calls with micro-homology, each as wide as its
    `HOMLEN`, the homology running left only at about 46 %, right only at 39 %, both ways at
    15 % (`(0, HOMLEN)` would have misplaced about 61 %); Truvari old vs new filtered PASS calls:
    10,442 and 11,146 true positives, no FP or FN. `bnd` on six genomes (three men, three
    women): same TSVs, breakend records identical but `GT` (on the men's chrX outside the
    PARs and chrY `1`; a woman's chrY junctions keep `0/1`, as her chrY calls in the sample
    VCFs do).
    Tests: `tests/test_vcfout.py`, `tests/test_bnd.py`, `tests/test_resolve.py`,
    `tests/test_gtable.py`, `tests/test_parallel.py`, `tests/test_depth.py`.
- **Duplication sites re-genotyped from their own junction reads** (W3b, review C5).
  `genotype` counted, at every site, the split reads clipped on a deletion's sides (on the
  right at the start, on the left at the end). A tandem duplication joins its end back to
  its start, so its junction reads are clipped the other way round, the sides `call`
  (`make_junctions`) has taken since 2.8: a carrier whose own call did not nominate a
  duplication site read only stray clips there, small duplications lost carriers and the
  children of carrier parents looked de novo. The sides now follow the type. Deletion,
  inversion and insertion sites do not change (identical cohort records and trio rows).
  The junction rates and the reference channel were fitted on deletions only, so nothing
  is refitted.
  - Validation on dataset_paper without its five junction-dense outlier genomes and 116
    older genomes (2,549 genomes, 604 trios), against dev/3.0 on the same genomes. At the
    13,166 duplication sites that PASS in both: heterozygous genotypes +27 % below 1 kb
    (377,036 → 478,266) and +10 % at 1-5 kb, the homozygote share slightly lower, sites
    failing HWE 144 → 137; child carrier rows +21 % (125,399 → 152,272), and below 1 kb the
    heterozygous children with a carrier parent 56,256 → 75,375 against 35,643 → 41,932
    without one: violation rate 0.337 → 0.322 (below 1 kb 0.394 → 0.364).
  - PASS duplication sites 14,917 → 14,041: the 1,751 that leave PASS (mostly
    `CohortArtifact`) had a violation rate of 0.47, the 875 that enter one of 0.32; PASS
    violation rate 0.403 → 0.321. The 6.7 million duplication genotypes going from 0/1 to
    1/1 are at failing sites (clip clusters most genomes carry).
  - Cohort gate OK: strict de novo duplications 611 → 587 (below 1 kb 7 → 1, 1-10 kb 37 →
    28), confirmed de novo duplications 33 unchanged, MVR median 0.0232 → 0.0229,
    transmission median 0.817 → 0.818. Test: `tests/test_regenotype.py`.
- **Copy number 0 reaches the filter as 0** (W3b, review C1).
  `filter` read `CN`, `CNQ` and `BAFDEV` with `fmt.get(key) or missing`, so a homozygous
  deletion's CN 0 became −1 (no copy number), a CNQ or BAFDEV of 0.0 became missing. The
  `cn`, `cnq` and `baf_dev` features of these calls were then those of a call without a
  copy number, `fc_residual` and `frac_consistent` compared an empty region with half the
  depth (the fallback for a DEL without CN), and the CN 0-1 rescues
  (`TERMINAL_DEL_DEPTH`, `UNIQUE_DEL_DEPTH`) never saw them. A missing field is now told
  from a zero (`fmt_value`). v15 was trained on the old values. Re-filtered with v15, two
  dataset_paper genomes have 302 and 337 calls at CN 0 (mostly deletions of 1-10 kb):
  `fc_residual` and `frac_consistent` change on most of them, SQ on 213 and 244 calls,
  and PASS gains 3 and 1 calls (deletions at CN 0, one `UNIQUE_DEL_DEPTH` rescue each)
  of about 11,000. No CNQ of 0.0 occurs; 39-40 calls per genome have a BAFDEV of 0.0.
  Test: `tests/test_hard_filters.py`.
- **Deletion pairs on the fragment length; insert model sampled across the genome** (W3b
  review C6, plan item 2.6b; changes the stored pairs: stores are re-scanned).
  - `scan` classed a forward-reverse pair as deletion-like when its start-to-start span
    exceeded μ + 4σ of an insert model fitted on `TLEN`. The span is shorter than `TLEN`
    by the mate's aligned length, so a pair counted only once its fragment was about one
    read length too long, and deletions of ~250-400 bp lost their pairs. The test now
    reads `|TLEN|` (the span when `TLEN` is 0), in both scan engines.
  - The store keeps every such pair; the caller and the cohort genotyper count those whose
    fragment (span + read length) exceeds a bound set per library, from the store's own
    pairs: μ + `breakpoint.pe_del_min_z` (4) σ, raised until the insert tail's strays
    average at most `breakpoint.pe_del_stray_per_gap` per pair-cluster window (μ + 3σ).
    `call` writes it to the store (attribute `pe_del_bound`); the genotyper reads it, or
    computes it the same way on an older store. At 4σ, HG002's wide library (σ 168, against
    61-110 in dataset_paper and PMS) kept 0.40 strays per window, and random triplets of them
    made 870 pair-only deletions of 50-330 bp that the filter passed (precision 0.88 → 0.73).
    With `pe_del_stray_per_gap` 0.04 the bound is μ + 5.1σ on HG002, μ + 4.1-4.4σ on the
    Platinum genomes and μ + 4.4-4.5σ on two dataset_paper genomes (0.02 and 0.08 tried:
    μ + 4.5-5.4σ and 4.0-4.8σ).
  - The insert model took the first million proper pairs of the file, the first ~10 Mb of
    chr1 (a GC-rich telomeric arm). It now samples `extract.insert_fit_windows` (200)
    windows evenly spaced over the genome (chrY and chrM left out), at most
    `insert_fit_pairs / insert_fit_windows` pairs from each.
  - A re-call from a store (`--evidence-store`) reads the read length the scan stored
    (schema 0.8) instead of 150, and so do the inversion genotypes (`call` and the cohort
    genotyper); the deletion end window of `make_junctions` reaches one read length past
    the first reverse read, where 150 was hard-coded. Nothing changes for 150 bp reads.
  - Against dev/3.0 (v15 model; benchmark tags `rs0` → `rs2s04`): Platinum TP 25,112 →
    25,256, FP 24,405 → 24,580 (four genomes), deletion recall 0.424 → 0.428, precision
    0.707 → 0.703, F1 0.530 → 0.532, genotype concordance unchanged (0.670-0.680); HG002
    deletions CRAM path TP 3,604 → 3,603, FP 493 → 477, F1 0.506 → 0.506, cohort fast path
    TP 3,485 → 3,478, FP 378 → 372, F1 0.497 → 0.497; insertions, duplications and
    inversions unchanged. Two dataset_paper genomes (36x, 46x) scanned from their CRAM: PASS
    11,521 → 11,576 and 10,840 → 10,927 (deletions 150-400 bp), old against new PASS calls
    precision 0.994 / 0.991, recall 0.999. Insert models move by 1-3 bp (μ and σ alike).
    Deletion carriers of 300 bp-1 kb gain pairs, so 54 and 70 of their ~1,200 PASS
    genotypes there move from 0/1 to 1/1 (the junction rates were fitted on HG002, whose
    wide library gains few: plan item 4.1b). Stores: +3-4 MB of pairs per genome.
  - Golden: 1-3 more deletion pairs per contig in the stores and the store attribute
    `pe_del_bound`; calls identical. Tests: `tests/test_scan_evidence.py`,
    `tests/test_insert_model.py`, `tests/test_junctions.py`, `tests/test_pair_bound.py`.
- **Coverage-wave correction** (`svengers pon wave`). A panel of normals can carry a wave
  basis: the leading components of a genome-wide SVD of 100 kb depth profiles of the panel
  and of wavy genomes (megabase-scale oscillations following regional GC and replication
  timing). `call` with such a panel fits the genome's coefficients on its euploid autosomes
  (`[segment] pon_wave_k`, 10) and divides the fitted wave out of every contig before the
  panel's normalisation; store attributes `wave_coeffs`, `wave_by_contig_pon`, and
  `depth_gc` stays the depth before both. Common-CNV bins and chrX/chrY are corrected, never
  fitted. GHFC (371-genome basis): intermediate genomes outside the basis 0.082 → 0.019,
  injected deletions kept at 0.50; in 60 re-called trios unfiltered depth-only DEL 10-100 kb
  of wavy genomes halved, PASS calls nearly unchanged. Report and mosaic guards read the
  corrected score against `qc.WAVE_WARN_CORRECTED` (0.05, provisional). `docs/wave_basis.md`.
- **Wave QC per genome** (`svengers wave-qc`): wave score and 100 kb noise before and after
  the correction, the wave's amplitude, its fit on regional GC and replication timing (new
  `[reference] replication_timing`, built by `workflows/make_replication_timing.py`) and a
  `cause` (`none`, `gc`, `replication_timing`, `replication_timing_reversed`,
  `unexplained`); `--tracks-dir` writes the fitted wave as a 100 kb bedGraph for other tools.
  `call` keeps the row in the store (`wave_qc`); the Nextflow CALL step writes
  `<sample>.wave_qc.tsv`, the track and the run's `wave_qc.tsv`. On 2,960 GHFC genomes:
  lymphoblastoid lines come out `replication_timing`, low-mitochondria genomes
  `replication_timing_reversed`, HiSeq X ones `gc`.
- **Alu-aware insertion length** (M4, plan item 5.1e): where an insertion's length is a
  lower bound (the longest clip), `svengers.ins` maps the clips to the AluY consensus (Dfam
  DF000000002.4, CC0, shipped as a constant in `ins.py`): 5' truncation from one side, poly-A
  from the other, `SVLEN` = body − truncation + poly-A + target-site duplication, new flag
  `INS_LEN_ALU`. Sizing only: no new calls, no mobile-element type, no L1/SVA (MEGAnE calls
  mobile elements in ghfc-ngs). HG002: 796 calls get a length within 30 % of the truth, 6
  lose it. Platinum (`--pctsize 0.7`): insertion precision 0.211 → 0.325, recall 0.103 →
  0.164, F1 over all types 0.308 → 0.346. Tests: `tests/test_ins.py`.
- **Insertions** (M3, plan item 5.1): `svengers.ins` calls insertions of ≥ 50 bp from the
  evidence store, no CRAM. A candidate is a pileup of left clips and the next pileup of
  right clips at most 100 bp after it, kept on allele fraction (clipped / (clipped + 2 ×
  `ref/span` reads), `InsLowAF` below 0.25), clip agreement (shared 13-mers, ≥ 0.6 on both
  sides) and length (clips that rejoin the reference, else the longest clip as a lower
  bound, `INS_LEN_MIN`). Genotype: beta-binomial (0.03 / 0.50 / 0.95, overdispersion 0.1)
  fit on HG002's true insertions. `filter` writes them as `<INS>` among the other records
  (`[filter] call_insertions`, on by default, needs `[reference] fasta`; ~3 min of one core
  per genome); `merge` clusters PASS insertions within 50 bp into `svengers_ins_site_N`
  (median `SVLEN`); `genotype` measures them in every sample (`InsGenotyper`). HG002
  (GIAB v5.0q, matching by position): precision 0.650, recall 0.187, F1 0.291, genotype
  concordance 0.726 (Manta `INS`: 0.990, 0.112, 0.202, 0.717). 30 trios: transmission 0.49,
  Mendelian-violation rate 0.10. A heterozygous insertion's GQ stays below ~20 (0/1 and 1/1
  overlap), so `RQ` is the quality of the carrier status at insertion sites (phred of 0/0
  at a carrier) and the trio checks of `cohort-filter` and `ped-annotate` read it there: at
  `RQ` ≥ 20 in the 30 trios, violation 0.010, ~2 apparent de novo per child, transmission
  0.34; 2 sites `LowTransmission`, 2 confident de novo. Tests: `tests/test_ins.py`.

## Unreleased (2.8.1)

Fixes outside the method: calls, genotypes and filters are unchanged.

- **De novo confirmation needs the own calls it claims to check.** `ped-annotate
  --calls-dir` stops with an error when it finds none of the trio members'
  `<S>/<S>.filtered.vcf.gz`, and a child without its filtered VCF gets no confirmed de
  novo (`denovo_weak`). Before, a `--calls-dir` that pointed nowhere (in Nextflow, a
  relative `--outdir`, as in the shipped `params.yml`) left every confident de novo
  confirmed, with one log line as the only sign. The Nextflow `ped` and `report` steps now
  resolve `<outdir>/samples` to an absolute path. Production runs used absolute paths and
  found every member's calls (1,549/1,549 on dataset_paper, 254/254 on PMS).
- **Nextflow retries resource failures only** (exit status 104, 130-145, 247); a Python
  error fails the task at once instead of being resubmitted with larger requests.
  `svengers` exits with 137 when one of its worker processes is killed (`BrokenProcessPool`,
  in practice the memory limit), so those runs are still retried with more memory.
- **`process.resourceLimits`** in each profile (`local`: 8 CPUs, 32 GB, 24 h), replacing
  the `max_memory` / `max_cpus` / `max_time` params that nothing read; Nextflow >= 24.04.
  The README and the config explain that the trace's `peak_rss` counts forked workers'
  shared memory once per worker (394 GB reported for a cohort-filter that ran within 32 GB).
- **Dependencies**: `zarr>=3` (production stores are zarr format 3, now written with
  `zarr_format=3` explicitly; older v2 stores still read), `matplotlib` and `joblib`
  declared, `pyarrow` in `dev`; the bioconda recipe takes the same, and scikit-learn
  1.7 for the shipped models.
- **Tests**: synthetic sample and family IDs in `tests/test_ped.py` and `tests/test_qc.py`.

## v2.8.0 — 2026-11-30

**Tandem-duplication junctions.** The freeze was reopened for this fix: the Platinum
Pedigree benchmark showed SVengers passing 1 of the 18 depth-visible tandem duplications
of 500 bp-1 kb, where junction callers pass 10 to 14. Deletions are unchanged bit for bit
(per-sample records, cohort sites and Mendelian report on dataset_paper and PMS), and
inversions too.

- **`make_junctions`**: a tandem-duplication junction (everted pairs) now looks for left
  clips at its start and right clips at its end, in windows bounded by the outermost
  everted reads (the start at most 20 bp inside the leftmost read, the end at most 20 bp
  inside the rightmost one). It looked for the deletion's clip sides in windows reaching
  into the copy, and under 1 kb, where both windows overlap, it paired clip pileups into
  junctions too short or inverted. Everted pairs less than 20 bp apart (reads overlapping
  past each other on a fragment shorter than the read) are left out. On HG002 the raw
  duplication calls go from 25,006 to 12,042.
- **`JUNCTION_DUP_DEPTH`** from 300 bp (was 1 kb); below 1 kb it needs ≥ 6 everted pairs
  and < 0.2 segmental-duplication and low-complexity overlap (`[filter]
  junction_dup_rescue_min_size`, `_small_size`, `_small_min_pe`, `_small_max_repeat`).
- **Platinum Pedigree** (four genomes, PASS DUP recall of the 68 truth tandem duplications
  that raise the short-read depth): 500 bp-1 kb 0.06 -> 0.39, 1-5 kb 0.32 -> 0.28, ≥ 5 kb
  0.32 -> 0.36; test genomes 12 -> 18 of 54. Deletions unchanged; overall F1 (Truvari, all
  SV types) 0.297 -> 0.301.
- **Cohort gate** (dataset_paper, 2,670 genomes; PMS, 319): PASS duplications per genome
  +7 % under 1 kb (~39), +3 % at 1-10 kb, +6 % ≥ 10 kb; new duplication sites transmitted
  to 0.34 (< 1 kb), 0.39 (1-10 kb) and 0.44 (≥ 10 kb) of the children of a heterozygous
  parent (existing sites 0.32, 0.43, 0.46). De novo medians unchanged except in the 27
  children of wave score ≥ 0.20 (DUP ≥ 10 kb 4 -> 6 per child); confirmed de novo
  duplications 37 -> 37; IGV-curated recall unchanged. The pre-gate alarms on the
  rescuable LowSQ duplications of 1-10 kb (12 -> 38 per genome), which did not flood the
  cohort.
- Tests: `tests/test_junctions.py`.

## v2.7.0 — 2026-11-29

**Inversions.** The deletion and duplication method is v2.6.0's, unchanged bit for bit
(per-sample VCF records, cohort sites, cohort VCF and Mendelian report identical on the
GIAB trio); inversions come on top, at the request that led to reopening the freeze for
them alone.

- **`svengers.inv`**: inversions called from the evidence store, no CRAM and no store
  change. Each junction is verified to the base on the stored clip sequences (the reverse
  complement of a clip sits in the reference at the other breakpoint); same-strand pairs
  seed partner windows and add support; J1 and J2 at the same breakpoints make a
  reciprocal inversion, a J1 and a J2 sharing one breakpoint only an inverted insertion
  (`InvInsertion`). Hard filters (`InvLowSupport`, `InvLowMapQ`, `InvHighPairDepth`,
  `InvRepeat`, `InvOneJunction`), no model. Genotype from the uncapped verified clips
  (Poisson, `GQ`).
- **`filter`** writes the inversions among the DEL/DUP records (`[filter]
  call_inversions`, on by default; ~1.5 min per genome), INFO `INV_*`.
- **Cohort**: `merge` clusters PASS inversions into their own sites
  (`svengers_inv_site_N`, the DEL/DUP ids unchanged), `genotype` measures them in every
  store, `cohort-filter` and `ped-annotate` carry them (ClinGen dosage lookups stay for
  DEL/DUP). `sv_record` writes a positive `SVLEN` for `<INV>`. The HTML report and the
  family pages and exports read DEL/DUP only (unchanged); the family VCF subsets carry
  the inversion records.
- **Benchmark** (README): Platinum Pedigree, test genomes NA12879/NA12881/NA12882: recall
  0.508, strict precision 0.291 (DELLY 0.633 / 0.227, GRIDSS 0.642 / 0.246, dysgu
  0.567 / 0.243, SvABA 0.492 / 0.294, smoove 0.292 / 0.686); genotypes 47 of 54 right.
- Tests: `tests/test_inv.py`.

## v2.6.0 — 2026-11-29

**Method frozen for publication.** The method is v2.5.0's, unchanged: model (`models/v15`),
filters, genotyper, feature schema, evidence store (0.7) and PoN schema (0.2). Releases
after this one fix bugs or touch tooling outside the method only. Production calls made
with v2.5.0 stand as they are.

- **Freeze check** (criteria in `docs/ROADMAP.md`):
  - HG002 against Manta, DELLY, dysgu and ClinSV, model `v15` retrained without HG002,
    both inputs: SVengers leads on deletions from 300 bp to 100 kb (GIAB v5.0q F1 at
    1-10 kb: CRAM 0.843, cohort fast path 0.820, against 0.565 for the fast path of
    v2.1.4; best other tool 0.800) and trails Manta and dysgu at 50-300 bp (0.392 against
    0.458).
  - Events curated by eye in IGV, autosomes, genomes of wave score < 0.128: PASS recall
    92.7 % of deletions, 90.5 % of duplications.
  - Cohort gate calm; the next candidate improvement was marginal.
- **README**: the benchmark section shows the frozen method on both inputs with every
  compared caller, F1 by size and the IGV-curated recall; the 50-300 bp weak spot is
  explained under known limitations.
- **Roadmap**: freeze rule and its evidence; remaining work moved to after the paper.

## v2.5.0 — 2026-11-28

Genotype release: PASS calls keep a non-reference genotype, and the de novo check stops
trusting a parent's 0/0 that only the prior supports. Model (`models/v15`), feature schema,
evidence store (0.7) and PoN schema (0.2) unchanged.

- **PASS calls genotyped 0/0** (`filter.pass_nonref_gt`, on by default): the heterozygous
  prior (1e-4) outweighs the two or three junction reads of a small event at 30x, so about
  1,200 PASS calls per genome came out 0/0 (deletions and duplications under 1 kb with split
  reads, CN 2), most of them true (HG002: 76 % of those under 300 bp, 94 % of 300 bp-1 kb).
  They dropped out of the cohort (`merge` loads carriers only) and of the family files.
  `filter` now gives such a call its most likely non-reference genotype, conditional on the
  event being real, with its GQ (`INFO/NONREF_GT`). The `gq` feature is computed before, so
  the model is unchanged.
- **Cohort sites keep them**: `merge` writes `sites.members.tsv.gz` (the samples whose
  passing call nominated each site), and `svengers genotype --members` keeps a
  non-reference genotype at a sample's own sites when the prior alone makes it 0/0 (genotype
  table column `own`). The Nextflow pipeline passes it.
- **Reference quality (`RQ`)**: the genotyper also reports how firmly the data alone, with a
  flat prior, rule the event out (genotype table column `rq`, cohort `FORMAT/RQ`).
  `ped-annotate` reads a parent's 0/0 at min(GQ, RQ): a parent without a junction read at a
  200 bp deletion is GQ ~45 by the prior but RQ ~10, as ~2 split reads were expected.
- **Carriers outside the family**: the allowance of 0.5 % of the pedigree's samples for a
  confirmed de novo now holds from 10 kb only (`--max-other-frac-min-size`); smaller sites
  keep `--max-other-carriers` (2). With the non-reference genotypes alone, 262 of 275 new
  confirmed deletions under 1 kb of dataset_paper had 6 to 10 carriers in other families:
  inherited polymorphisms both parents' calls missed.
- **Validation** (production v2.4.0 -> v2.5.0, dataset_paper and PMS re-run from the filter
  step):
  - HG002 out of sample: SV metrics unchanged (GIAB v5.0q, tandem repeats, CMRG; genotype
    agnostic). Exact genotype of the PASS deletions matched to v5.0q: fast path 0.43 ->
    0.65 (under 300 bp 0.29 -> 0.66), CRAM path 0.59 -> 0.66; every matched PASS deletion
    is now called non-reference (0.66 -> 1.00 on the fast path).
  - Events curated by eye in IGV (475 genomes), de novo included: unchanged.
  - PASS carriers per genome (dataset_paper, wave score < 0.128): DEL under 1 kb 1,884 ->
    3,550, DUP under 1 kb 313 -> 556; larger classes unchanged.
  - dataset_paper (491 children of wave score < 0.128): median de novo per child 6 -> 3,
    genotype-only de novo 4,335 -> 1,994, confirmed de novo 108 -> 90. Of the 25 confirmed
    de novo lost over the 665 children, 7 deletions of chrX are now paternal (the father's
    own call, genotyped 0/0 before, is hemizygous), 3 have a parent whose data support the
    event (RQ 0-4) and 15 are deletions of 1-10 kb with 3 to 12 carriers in other families.
    PMS (72 children of wave score < 0.128): median 7 -> 4, confirmed de novo 91 -> 95.
  - Cost: about four times more cohort sites (dataset_paper PASS sites 66,000 -> 281,000),
    cohort VCF 2.3 -> 8.1 GB.

## v2.4.0 — 2026-11-26

Filter release: one more SQ override, for clean duplications of ≥ 10 kb. Model (`models/v15`),
feature schema, evidence store (0.7) and PoN schema (0.2) unchanged.

- **`UNIQUE_DUP_DEPTH`**: a duplication ≥ 10 kb outside repeats (segmental duplication and
  low-complexity overlap < 0.2), with a depth ratio (`dhffc`) ≥ 1.35, ≥ 90 % consistent
  bins and < 50 % masked bins, in a genome of wave score < 0.20, keeps its PASS whatever its
  SQ (`INFO/SQ_OVERRIDE=UNIQUE_DUP_DEPTH`); at most 20 per genome, the cap shared in kind
  with `UNIQUE_DEL_DEPTH` (`filter.unique_dup_rescue_*`). The duplications of ≥ 10 kb
  curated by eye in IGV that v2.3.0 missed in normal genomes were textbook depth gains
  (depth ratio 1.5, 97 % consistent bins, CN 3) scored SQ ≈ 0.1: the model distrusts
  depth-only gains, and the existing overrides only cover ≥ 100 kb with allelic support
  (`LARGE_DUP_BAF`) or 1-100 kb with junction support (`JUNCTION_DUP_DEPTH`). The rule gates
  on the depth ratio rather than the CN state so that the gains of a male chrX (CN 2, ratio
  ≈ 2) qualify.
- **Validation** (production v2.3.0 -> v2.4.0, the 2,989 GHFC genomes re-filtered):
  - Duplications curated by eye in IGV (475 genomes): autosomes 306 -> 362 / 410, sex
    chromosomes 25 -> 54 / 72; curated absent duplications called 3 -> 4 / 37; deletions
    and de novo events unchanged.
  - HG002 out of sample (GIAB v5.0q, tandem repeats, CMRG), fast path and CRAM path:
    unchanged but one false duplication on the fast path.
  - PASS per genome (carrier genotypes, dataset_paper): DUP ≥ 10 kb 6.1 -> 9.6 (6.2 -> 9.9
    below wave score 0.128); every other class unchanged.
  - dataset_paper (665 children): median de novo per child 7 -> 7, unchanged in the
    normal and intermediate wave strata; confirmed de novo 184 -> 192 (DUP ≥ 10 kb 29 ->
    37). PMS (94 children): median 7 -> 8, confirmed de novo 147 -> 150. The 27 children of
    wave score ≥ 0.20, where the rule is off, gain genotype-only de novo duplications (median
    0 -> 4) at the new cohort sites force-genotyped in them; their confirmed de novo are
    unchanged.

## v2.3.0 — 2026-11-26

Model release: the default filter model is now `models/v15`, trained on the cohort fast
path as well as on CRAM depth. Code, feature schema, evidence store (0.7) and PoN schema
(0.2) unchanged; `models/v12b`, the paper's model, stays in the repository.

- **`models/v15`**: `v12b`'s recipe and training set (GIAB HG002/3/4 with depth from the
  CRAM, 16 wavy GHFC trio children, `wave_score` pinned at scoring) plus GIAB HG002/3/4
  re-called on the fast path (1 kb bedgraph depth, panel of normals in variance mode).
  `v12b` had only seen CRAM depth and gave fast-path deletions of a few kb, which span few
  informative bins, a low SQ. Default in the Nextflow workflow, the containers and the
  documentation; operating point unchanged (SQ ≥ 5). Model card: `docs/MODEL.md`.
- **Validation** (production v2.2.0 -> v2.3.0, the 2,989 GHFC genomes' v2.2.0 calls
  re-filtered):
  - HG002 out of sample (fast path, GIAB v5.0q), DEL F1 1-10 kb 0.705 -> 0.820 (recall
    0.557 -> 0.714, precision 0.960 -> 0.964), all sizes 0.461 -> 0.498, 50-300 bp 0.346
    -> 0.379 (precision 0.878 -> 0.842), 10-100 kb 0.706 unchanged, CMRG 0.496 -> 0.530;
    CRAM path unchanged (0.515 -> 0.513).
  - dataset_paper (665 children): median de novo per child 7 -> 7 (6 -> 6 below wave score
    0.128), recurrent de novo sites 495 -> 465, confirmed de novo 182 -> 184,
    transmission 0.875 -> 0.871. PMS (94 children): median de novo 8 -> 7, confirmed de
    novo 147 -> 147. Cohort gate and pre-gate quiet in every wave stratum.
  - PASS per genome (carrier genotypes, dataset_paper): DEL 1-10 kb 510 -> 532, DEL < 1 kb
    1,875 -> 1,864, DUP < 1 kb 330 -> 302; events ≥ 1 kb otherwise unchanged.
  - Deletions and duplications curated by eye in IGV (475 genomes): DEL 518 -> 519 / 562,
    DUP 306 / 410 and de novo DEL 48 / 48 unchanged.

## v2.2.0 — 2026-11-25

Method release: the panel of normals keeps polymorphic bins callable, deletions flanked by
segmental duplications keep their informative core, junction-supported duplications of
1-100 kb pass, and a cohort can be re-called from its stores without rescanning the CRAMs.
Filter model (`models/v12b`) and feature schema unchanged; evidence store schema 0.7 (adds
`<contig>/pon_sd` and `<contig>/pon_refminor`; 0.1-0.6 still read); PoN schema 0.2.

- **Panel of normals, variance mode** (`[segment] pon_mode = "variance"`, set in
  `configs/ghfc.toml`; the built-in default stays `mask`). `svengers pon build` now stores,
  per bin and sex stratum, the centre and spread of the founders at the expected copy
  number (reference group; a common deletion whose non-carriers are a minority no longer
  moves it), the share of founders in it and the share at integer copy numbers. A bin is
  masked only when it has no reference group or a spread-out depth; elsewhere the ratio is
  divided by the group's centre and the group's spread in excess of the contig's typical
  spread enters the HMM and genotyper depth likelihoods (`pon_spread_excess = false` adds
  the whole spread). Bins where GRCh38 carries the minor allele are read against the
  reference and annotated `INFO/REFMINOR` (`pon_refminor`). A schema 0.1 panel given with
  `variance` is read in mask mode, with a warning.
- **Deletions flanked by segmental duplications**: masked bins are trimmed off both ends of
  a depth segment (CIPOS/CIEND widened by as much, and the junction tolerance with them),
  the segment posterior is the mean over its unmasked bins, the junction/segment
  reconciliation tolerance is 10 % of the larger of the two sizes, and deletions with
  ≥ 500 unmasked bins (`filter.informative_core_bins`) are exempt from `LowMap` and from
  the masked-bin ceiling of `LARGE_DEL_DEPTH` (16p11.2, 15q11.2 BP1-BP2 and 1q21.1
  deletions).
- **Duplications of 1-100 kb**: new SQ override `JUNCTION_DUP_DEPTH` (`SOURCE=BOTH`,
  CN ≥ 3, wave score < 0.20); `merge` writes `INFO/JUNC_FRAC` (share of member calls with
  junction evidence), and at a duplication site of 1-100 kb with `JUNC_FRAC` ≥ 0.5 a
  carrier genotype with fewer than two discordant pairs is `FT=WeakSupport`.
- **`svengers call --evidence-store`**: re-call from an earlier store's junction evidence
  instead of the CRAM scan (identical calls on a test chromosome; ~8 min per genome on the
  fast path); hidden split reads are recovered for all contigs in parallel.
- **Validation** (production v2.1.6 -> v2.2.0, the 2,989 GHFC genomes re-called from their
  stores with a 299-founder schema 0.2 panel):
  - HG002 fast path (`v12b_noHG002`, GIAB v5.0q), DEL F1 1-10 kb 0.565 -> 0.705, 10-100 kb
    0.370 -> 0.706, CMRG 0.480 -> 0.496; CRAM path unchanged (0.836, 0.743).
  - Deletions and duplications curated by eye in IGV (475 genomes): DEL 509 -> 518 / 562,
    DUP 165 -> 306 / 410, de novo DEL 47 -> 48 / 48.
  - PASS per genome: DEL 1-10 kb 396 -> 515, DEL ≥ 10 kb 21 -> 47, DUP 1-10 kb 0.4 -> 11.3,
    DUP ≥ 10 kb 0.9 -> 6.4; DEL and DUP < 1 kb 3,343 -> 3,260 and 623 -> 552.
  - dataset_paper (665 children): median de novo per child 16 -> 7, recurrent de novo
    sites 1,053 -> 495, Mendelian-violation rate 0.0236 -> 0.0234, transmission 0.892 ->
    0.875, confirmed de novo 180 -> 182. PMS (94 children): median de novo 12 -> 8,
    confirmed de novo 122 -> 147; cohort gate OK.
  - The cohort gate flags one stratum: the 27 children of wave score ≥ 0.20, de novo
    deletions ≥ 10 kb 5 -> 7 per child (median). Two thirds of them are genotypes of the
    cohort genotyper with no call of the child's own, where the depth of a wavy genome
    outweighs balanced heterozygous sites. SVengers targets genomes without coverage
    waves; such genomes are flagged by the wave QC (< 0.128 in 491 of the 665 children,
    where the median de novo per child goes 14 -> 6 and de novo deletions ≥ 10 kb stay at
    1).
  - Whole PoN spread (`pon_spread_excess = false`) tested on the same genomes: median de
    novo per child 4 and fewer recurrent sites, but DEL 513 / 562 in IGV, confirmed de
    novo 177 and 139 (PMS), DUP 1-10 kb PASS per genome 8.0, and the wavy stratum at 10:
    not the default.

## v2.1.6 — 2026-11-23

Bug fix: large depth events left in abutting pieces are joined at the filter stage. Model,
features, feature schema and evidence store unchanged.

- **`svengers filter` joins depth calls that one event left in abutting pieces**
  (`genotype/bridge.py`). Since v1.12.0 `svengers call` joins same-CN depth segments
  split by a short interruption, but the production calls were made before (stores of
  2026-10-14/16 and 2026-11-01): a 22q13 terminal deletion came out as 43.6-49.32 Mb and
  49.322 Mb-qter, around the 2 kb CN0 of a common deletion on the remaining allele. The
  filter now applies the call-time rule to the raw calls, from the store alone: depth-only
  calls (SOURCE=DEPTH) of one contig, type and CN, gap of at most 3 bins and 5 % of the
  shorter side, mean ratios within 0.15, joins chained. A junction-supported call is never
  joined (its breakpoints are evidence that the event ends there: a 4.3 kb PASS
  deletion with junction evidence would have absorbed a NoEvidence piece), nor a `MaxN` piece (a de novo 16p11.2
  deletion lost its PASS in a first version, joined to a piece of the BP4 segmental
  duplication). The joined call keeps the first piece's ID, is re-genotyped from the store
  (GT, GQ, CN, CNQ, RD, BAFN, BAFDEV), gets its own call-time tags (NoEvidence, MaxN,
  LowPosterior, MinSize) and `INFO/BRIDGED` (number of pieces). On calls made with
  call-time bridging the step changes nothing.
- Production runs (dataset_paper, PMS): 4,062 joined calls in 715 genomes and 161 in 95,
  among them 28 + 16 PASS deletions and 43 + 10 PASS duplications of 100 kb or more; PASS
  events of 100 kb or more per genome 0.98 -> 0.98 (DEL) and 0.57 -> 0.56 (DUP) in
  dataset_paper, 1.15 -> 1.08 and 0.72 -> 0.69 in PMS. Cohort gates OK on both. Confirmed
  de novo calls 182 -> 180 (dataset_paper) and 129 -> 122 (PMS): every one that went is
  covered by a confirmed de novo call of the same child joined from its pieces (PMS 22q13
  deletions counted once instead of two to four times). HG002: production path unchanged;
  CRAM path calls joined, Truvari metrics identical in every stratum.
- `.gitignore`: superseded models v7-v11b stay on disk, out of the repository.

## v2.1.5 — 2026-11-19

Bug fix of the junction VCF (`svengers bnd`) and documentation corrections; calls,
model, features, feature schema, filtered VCFs and cohort outputs unchanged.

- **`NoisyGenome` now covers inter-chromosomal junctions** (`<S>.bnd.vcf.gz`).
  It applied only to same-strand junctions, so a genome whose library yields
  junctions between chromosomes kept them PASS: five genomes of one sequencing
  batch had 136 to 253 PASS inter-chromosomal junctions each (a median genome
  has 1, the most of the 2,984 others 47), and in their three children 11 of
  635 were in a parent, against 829 of 889 in the 646 other children. A genome
  with more than 100 inter-chromosomal junctions of 12 pairs or more with split
  reads at both ends (`BND_NOISY_TRA`) now has them filtered `NoisyGenome`. On
  the production runs (2,989 genomes) only those five change (1,028 PASS
  junctions); flagging them in every genome with more than 500 same-strand
  junctions instead would have taken 56 from 19 other children, 49 of them in a
  parent. Calls, filter and cohort outputs are unchanged.

Documentation:

- `docs/MODEL.md`: share of the HG002 truth deletions lying in bins masked by the
  panel of normals corrected (44 % at 1-10 kb and 65 % at 10-100 kb, none without
  the panel; v2.1.4 stated 64 %).
- `CHANGELOG.md` (v2.1.4 entry) and a comment in `config.py`: the share of HG002
  deletions of 1-10 kb tagged MaxN with the panel (stated 41 %, an ad hoc count
  without a reproducible definition) replaced by the share of truth deletions
  with more than 70 % masked bins (44 %, `runs/_cmp/hg002_pon_mask.py`) and the
  recall gain of the fix (0.306 -> 0.398).

## v2.1.4 — 2026-11-19

Bug fixes; model, features and feature schema unchanged. Calls from the CRAM
depth path (the paper's HG002 benchmark) are identical to v2.1.0.

- **MaxN no longer rejects polymorphic deletions masked by the panel of
  normals.** The MaxN hard filter fires when more than 70 % of a call's depth
  bins are masked, and that mask includes the bins the PoN masks as
  population-variable, which is exactly where common CNVs lie. With the PoN
  (the cohort fast path), 44 % of the true HG002 deletions of 1-10 kb (GIAB
  v5.0q) have more than 70 % of their bins masked, so their calls were tagged
  MaxN despite split and discordant reads. A deletion
  below 10 kb with junction evidence is now exempt from the masked-bin clause
  (the N-gap/exclusion clause still applies). Not above 10 kb, where the
  exemption passed megabase pericentromeric artefacts, and not for
  duplications, where it added 8,268 cohort sites (+62 %), mostly
  junction-only DUPs below 1 kb.
  - HG002 out of sample, cohort fast path: DEL F1 at 1-10 kb 0.465 -> 0.565
    (recall 0.306 -> 0.398, precision 0.966 -> 0.974); CMRG 0.455 -> 0.480.
  - 2,670 GHFC genomes: about 100 more PASS deletions of 1-10 kb per genome,
    the same in every wave stratum; in held-out trios 99 % of the added
    deletions are found in a parent.
  - 665 trios (`svengers bench cohort`): de novo DEL 1-10 kb median 6 -> 7
    per child, confirmed de novo 180 -> 182, Mendelian violation rate
    0.0234 -> 0.0236, duplications unchanged.
- **Cohort merge 10x faster, same output.** The clustering sweep compared
  every call with every open cluster of the last megabase; a cluster whose
  centroid ends before the sweep line can never take a member again and now
  leaves the scan at once, and cluster medians are kept on sorted lists
  instead of being recomputed after each member. Same clusters in the same
  order (checked on chr1, chr16 and chr21 of 2,670 genomes, and by a
  randomized test against the previous algorithm); the merge of 2,670
  genomes takes 2 minutes instead of 21.
- **Model card**: `docs/MODEL.md` gains the HG002 numbers of the cohort fast
  path, with and without the PoN.

## v2.1.3 — 2026-11-17

Documentation only; calls and scores are those of v2.1.0.

- **Locus-disjoint HG002 evaluation** (`docs/MODEL.md`) — the out-of-sample
  model trained without HG002 kept the HG003/HG004 labels, which are defined
  from HG002's truth set and false-positive loci. Two models trained without
  HG002 on half of the chromosomes each, HG002 scored on the chromosomes each
  never saw: deletion F1 0.515 against GIAB v5.0q (precision 0.817 instead of
  0.872), 0.843 at 1-10 kb, 0.717 at 10-100 kb, 0.552 against CMRG.
- **Model card corrected** — the GIAB genomes are NovaSeq PCR-free at about
  40x (not 30x), and the labels of HG003/HG004 are transmission labels
  against HG002 (`svengers label --parent-mode`), not their own truth sets.
- **Zenodo DOI** in the README and `CITATION.cff` (10.5281/zenodo.24308195,
  all versions).

## v2.1.2 — 2026-11-17

Citation metadata only; calls and scores are those of v2.1.0.

- **Archived on Zenodo** — releases are now archived with a DOI; the
  citation metadata (`CITATION.cff`) gains the author's ORCID and an
  abstract, which the archive uses as its description.

## v2.1.1 — 2026-11-17

Reproducibility outside GHFC; calls and scores are those of v2.1.0.

- **Container on ghcr.io** — every release is now published as
  `ghcr.io/bourgeron-lab/svengers:<version>` (and `:latest`), with the filter
  model (`/opt/svengers/models/v12b`) and the generic GRCh38 config
  (`/opt/svengers/configs/grch38.toml`) inside the image; the Docker and
  Apptainer recipes carry both.
- **The paper's reference files, rebuilt anywhere** — `configs/grch38.toml`
  points at the directory built by `workflows/build_grch38_resources.sh`,
  which downloads the GIAB GRCh38 FASTA, rebuilds the LCR mask
  (`selfchain-LCR.hg38.bed`, the slivar recipe: UCSC Self Chain with
  normScore > 90 plus LCR-hs38), takes the CNVnator exclusion list, the
  segmental duplications and `popCovStdev.bw` from the ClinSV reference data
  you download (its licence forbids redistribution), and checks every file
  against the checksum of the copy the paper used. Tested end to end from an
  empty directory: all six files identical. `docs/RESOURCES.md` lists
  sources, recipes, checksums, licences and what a missing track costs
  (without `popCovStdev.bw`, HG002 DEL F1 at 1-10 kb drops from 0.836 to
  0.801; without the LCR mask, overall DEL F1 drops from 0.515 to 0.503).
- **Documentation in English** — `docs/ROADMAP.md` and
  `docs/wave_qc_validation.md` translated, with the validation results of the
  frozen version (tool comparisons on HG002 and on 665 trios, confirmed de
  novo calls by affection status, provenance of the reference tracks);
  training and benchmark messages in English. The HTML report, family pages
  and the French text values of the exports are unchanged.

## v2.1.0 — 2026-11-17

**Method frozen for the paper.** From this version on, bug fixes only: no
change of model, filter or feature schema, so the paper's numbers hold.
Calls and scores are those of v2.0.2.

- **The filter model stays `models/v12b`, documented in `docs/MODEL.md`** —
  its training data (GIAB HG002/HG003/HG004, public; 16 children of family
  trios with wavy coverage, under controlled access), its labels and
  out-of-fold metrics. The same recipe trained on GIAB alone was evaluated
  as a fully public alternative: on HG002 out of sample it matches `v12b`
  (DEL F1 0.513 vs 0.515 against GIAB v5.0q; CMRG 0.536 vs 0.582), but on
  2,670 cohort genomes the wavy ones (wave score >= 0.20) get 3.3 times more
  deletions >= 10 kb just below PASS (3.2 to 10.4 per genome), the wave
  artefacts that cohort recurrence would rescue, and children lose about
  520 deletions of 1-10 kb that a parent carries. It is not shipped; the
  model card reports it as an ablation.

## v2.0.2 — 2026-11-16

- **scikit-learn pinned to 1.7** (`>=1.7,<1.8`, package and container
  environment) — the shipped filter models (`models/v12b` in production) are
  scikit-learn 1.7 pickles; a fresh install picked scikit-learn 1.9, which
  cannot read them (`No module named '_loss'`). Models trained with another
  scikit-learn version will need this pin moved with them.

## v2.0.1 — 2026-11-16

- **Models trained before 2.0 load on a fresh install** — their pickles name
  `vedette.filter.model.CalibratedModel`; v2.0.0 found that class only where
  the old `vedette` package was still importable, so `filter` with the
  production model (`models/v12b`) failed on a new install. While a model
  loads, `vedette.*` now resolves to the matching `svengers.*` module. Scores
  are unchanged (same class).

## v2.0.0 — 2026-11-16

Vedette is now **SVengers**, developed at https://github.com/bourgeron-lab/SVengers.
Results are unchanged: on a Phelan-McDermid cohort (319 genomes) re-filtered
from its v1.16.1 calls, every filtered VCF, the cohort VCF, the Mendelian
report and the family tables are identical but for the names.

- **New name everywhere it is written** — Python package and command
  `svengers`; per-sample raw calls `<S>.svengers.vcf.gz`; family exports
  `<FID>.svengers.{tsv,json,parquet,qc.tsv}`; cohort site ids
  `svengers_site_N`; VCF headers `##source=svengers-*` and
  `##svengers_coords`; export and model metadata `svengers_version`;
  Nextflow processes `SVENGERS_*` and parameters `--svengers_bin`,
  `--svengers_config`; container recipe `containers/svengers.def`.
- **What Vedette wrote stays readable** — the `vedette` command remains as an
  alias; raw calls named `<S>.vedette.vcf.gz` are found by `filter`,
  `regenotype`, `label` and the Nextflow `--calls_dir`; `##vedette_coords`
  and `source=vedette` headers keep their coordinate convention;
  `vedette_version` metadata, `<FID>.vedette.*` exports and the models
  trained so far load as before; `--vedette_bin` and `--vedette_config` are
  accepted; validations saved in the family pages under the old keys are
  still read. Evidence stores and the feature schema (hash
  f89b9e8890da996f) are untouched: no genome needs to be called again.
- **Nextflow** — `SVENGERS_BND` starts at 128 GB: at 64 GB it ran out of its
  6 h on 2,670 genomes, then took 44 min at 128 GB.

## v1.16.1 — 2026-11-16

The family tables and pages showed the wrong inheritance on merged rows.
Calling, filtering, genotyping and the Mendelian report are unchanged; only
`vedette report` changes.

- **Inheritance of a merged row** — a terminal or chromosomal event is cut
  into sub-sites, the confirmed de novo on the child's own call and the others
  only genotyped, and the row picks up small inherited polymorphisms. A vote
  by count over the sub-sites showed the 22q13.3 deletion of 16 children of a
  Phelan-McDermid cohort as `denovo_genotype_only`, a 10q26.3 deletion as
  biparental and a 17 Mb de novo duplication of chr18 as paternal (six
  paternal sites of 60-260 bp against three de novo of 2.7-7.9 Mb). The
  GQ-confident de novo labels now vote as one, weighted by length; when they
  cover at least as much of the row as the leading other label, the row shows
  the strongest of them (`denovo` > `denovo_weak` > `denovo_genotype_only`).
  Otherwise the vote stays by count, and a low-GQ de novo (`denovo_lowconf`)
  counts only when nothing else does: it no longer outvotes a confident
  inherited label. The rows with a confirmed de novo of the child shown under
  another label go from 50 to 0 in the Phelan-McDermid cohort (94 trios; all
  33 de novo events >= 1 Mb on a PASS call of the child now `denovo`, against
  3) and from 32 to 2 in dataset_paper (665 trios; the two left are the
  pseudo-autosomal rows of an XXY child, labelled by its karyotype). On
  dataset_paper 2,961 of 1.77 million family rows change label, mostly a
  low-GQ de novo replaced by the confident label beside it, and 964 "de novo
  < 1 kb" alerts go.

## v1.16.0 — 2026-11-16

Depth-only deletions outside repeats keep their PASS, and the cohort VCF flags
the genotypes held by split reads alone, which the trio tools now read as
missing. Model, store schema and feature schema unchanged; no retraining.

Batch is now measurable: each genome's flowcell, read from its read names,
gives trios whose parent and child sit on different flowcells, where a batch
artefact cannot pass for transmission (352 of 665 in dataset_paper).

- **`UNIQUE_DEL_DEPTH` override** — a depth-only deletion >= 10 kb (no
  junction evidence) outside repeats (segmental duplication and low-complexity
  overlap < 0.2), at CN <= 1, depth ratio <= 0.65, >= 90 % consistent bins,
  < 50 % masked bins, in a genome of wave score < 0.20, is PASS whatever its
  SQ (`INFO/SQ_OVERRIDE=UNIQUE_DEL_DEPTH`). In parent/child pairs on different
  flowcells, the parents' calls of this class at SQ < 5 are transmitted at 0.45
  against 0.07 in unrelated genomes of other flowcells (~85 % real, no worse
  than those already PASS). In repeats the class is ~60 % real at any SQ, which
  no threshold and no retraining on these features can sort: left to the
  model. The rule is off in a genome where it would fire more than 20 times
  (`unique_del_rescue_max_per_genome`): such a burst (up to 894 in one genome,
  chr4-heavy, against 1-11 elsewhere) is a genome-wide noise the wave score
  misses, and two such genomes carried nearly all the confirmed de novo a first
  version added. On the two production cohorts (2,989 genomes) it adds 1-2
  PASS deletions per genome in median (PASS DEL >= 10 kb +1.3 to +1.8 per
  genome in every wave stratum); on HG002 it adds 4, two of them true
  deletions of the GIAB v5.0q benchmark and two outside it. New `filter`
  settings `unique_del_rescue_size`, `_max_ratio`, `_min_consistent`,
  `_max_repeat`, `_max_mask`, `_max_wave`, `_max_per_genome`.
- **`FORMAT/FT=WeakSupport` in the cohort VCF** — a carrier genotype >= 1 kb
  with no discordant pair and a copy ratio that does not support its type (DEL
  RD > 0.75, > 0.62 from 10 kb; DUP RD < 1.25). The de novo left in wavy or
  batch-affected children are such genotypes (DEL 1-10 kb de novo: PE 0, RD
  ~0.75; inherited: PE ~10, RD ~0.6), up to thousands per child on one
  flowcell. `GT` is unchanged and the site filters still use it (the PASS site
  set is the same); `ped-annotate`, `bench cohort` and the trio benchmarks read
  a `WeakSupport` genotype as missing. On dataset_paper (665 trios) the median
  de novo per child goes from 19 to 15 (103 to 65 at wave >= 0.20), recurrent
  de novo sites from 1,401 to 1,012, for 2-8 % of the inherited genotypes
  >= 1 kb; the confirmed de novo go from 202 to 180 (26 split-read-only
  deletions of wavy children and GC-rich regions removed, 4 added). In the
  Phelan-McDermid cohort (94 trios) every child with the 22q13.3 deletion
  stays confirmed (135 to 129: redundant sites carrying another child's
  breakpoint). Mendelian violation and transmission rates unchanged. Thresholds
  in `cohort.metrics.TRIO_DEFAULTS` (`weak_*`).

## v1.15.1 — 2026-11-15

A clean terminal deletion keeps its PASS. Model, store schema and feature
schema unchanged; only the filter stage changes.

- **`TERMINAL_DEL_DEPTH` override** — a depth-only deletion >= 100 kb that
  reaches a chromosome end (within 300 kb of it, with <= 10 kb of callable
  sequence left beyond, as in `vedette bnd`), at CN <= 1, depth ratio <= 0.65,
  >= 90 % consistent bins and < 50 % masked bins, is PASS whatever its SQ
  (`INFO/SQ_OVERRIDE=TERMINAL_DEL_DEPTH`). A terminal deletion has no far
  junction, and model v12b, which weighs paired-end and junction evidence
  above all, scored such deletions at SQ ~1: the 134 kb 22q13.3 deletion
  (SHANK3) of eleven children of a Phelan-McDermid cohort stayed `LowSQ`, so
  their de novo was only "weak" and `vedette bnd` did not list the terminal
  loss. They are now confirmed de novo (DNQ 99). In trios, the parents'
  depth-only terminal deletions >= 100 kb are transmitted at 0.56-0.59 against
  0.10-0.20 for an unrelated child, whatever their SQ. On the two production
  cohorts (2,989 genomes) the rule touches 14 + 19 calls; the pre-gate and the
  de novo gate (by wave stratum) are unchanged, HG002 calls are identical, and
  no labelled training call is affected. New `filter` settings
  `terminal_del_rescue_size`, `_max_ratio`, `_min_consistent`, `_max_mask`.

## v1.15.0 — 2026-11-13

Model v12b replaces v5n, and the trios now confirm de novo calls and flag
sites: a confirmed de novo needs a PASS call of the child, no parental call
and a private site (lifted at a ClinGen dosage-sensitive locus), and the
cohort VCF gains the LowTransmission and DeNovoExcess flags. Sex-chromosome and
whole-autosome baselines come from the measured karyotype. Store schema and
feature schema unchanged; calling unchanged on euploid genomes.

- **Sex-chromosome baseline from the measured karyotype** — with `--pon`,
  `vedette call` sets the chrX/chrY ploidy from the karyotype (copy number on
  the panel's sex-informative bins, X heterozygosity, BAF) instead of the
  chrX < 0.75 / chrY > 0.25 threshold, which read an XXY as a man and an XXX
  as a woman. On dataset_paper, an XXY went from 168 PASS DEL / 4 DUP on chrX
  to 143 / 45 and an XXX from 109 / 133 to 129 / 45, both now like an XX
  woman (173 / 42); an XYY gets chrY 2. The PoN level is that of the profile
  used (0.5 male chrX/chrY, 1.0 female chrX and autosomes), and genomes with
  a sex-chromosome aneuploidy no longer enter the panel's sex profiles.
- **Whole-autosome aneuploidies get their own baseline** — a chromosome at 1
  or 3 copies over >= 85 % of its 1 Mb windows and confirmed by the BAF is
  called against that copy number. A trisomy 12 went from 128 to 13 PASS DUP
  on chr12 (the fragments of the trisomy) and 93 to 118 PASS DEL (deletions
  masked by the diploid baseline); a trisomy 21 lost its 15 DUP fragments of
  0.3 to 11 Mb (none left above 10 kb) and went from 107 to 130 PASS DEL
  on chr21. Checked at calling time on 87 genomes: the known trisomies 12
  and 21 only.
- Store attributes `karyotype`, `karyotype_note`, `aneuploidies`; sample VCF
  headers `##vedette_karyotype` and `##vedette_aneuploidy`. Re-call genomes
  with a sex-chromosome or autosomal aneuploidy to benefit; euploid genomes
  are unchanged (autosome calls identical, FILTER as before).

- **`vedette bench cohort`: the de novo gate before a model change** — compares
  cohort runs (the first is the baseline) on de novo calls per child at PASS
  sites with GQ >= 20 in the child and both parents, by type and size, and on
  recurrent de novo sites (de novo in >= 5 children). A median rise of 25 %
  and 2 calls per child in any class, or of 25 % and 20 recurrent sites,
  raises an alarm (exit code 1). On dataset_paper (665 children), the current
  code with model v5n is OK against production (median 27 -> 26), and a
  candidate model trained with IGV verdicts at weight 20 raises the alarm (DUP
  1-10 kb median 1 -> 9, DUP >= 10 kb 0 -> 3, recurrent sites 2,480 -> 3,994)
  although its per-genome PASS median on a 186-genome panel fell (DUP -9.7 %)
  and its extra child calls mostly overlapped a parent's call.
  The gate also runs within the children's wave strata (< 0.128, 0.128-0.20,
  >= 0.20, from the stores; >= 10 children): in the 27 children at wave >=
  0.20 that candidate went from 18 to 259 de novo DUPs each, and a second
  candidate (IGV deletion verdicts only), flat on every cohort median, from
  18 to 34 de novo DEL >= 10 kb.

- **`vedette bench pregate`: the cohort gate's quick first step** — on
  filter-only runs (`samples/<S>/<S>.filtered.vcf.gz`), compares per genome
  the carrier calls a candidate PASSes and its rescuable LowSQ calls (SQ >=
  the merge's `--rescue-min-sq`, which can rescue a site with no PASS
  member), by type and size, over all genomes and within the wave strata. A
  rise of the mean per genome of 25 % (PASS) or 50 % (rescuable) and 0.5
  call raises an alarm (exit code 1). On dataset_paper (2,670 genomes,
  minutes instead of ~2.5 h) it gives the cohort gate's verdict for the
  seven candidates the gate had judged, among them one that took the DUP
  1-10 kb PASS calls from 812 to 5,482 and the rescuable ones from 45k to
  136k (children's de novo DUP 1-10 kb median 1 -> 7) while the panel showed
  its DUPs falling by 11 %.

- **Genotyping: the integer CN reads edge bins with their flanks** — for
  events of at least one bin, each edge bin is a mix of the event and the
  flanks' copy number in proportion to the part of the bin it covers; read
  on whole bins, a 1.7 kb homozygous deletion inside a heterozygous one came
  out CN 1, and a heterozygous deletion that size CN 2. GT and GQ unchanged.
  The filter model learns on CN: calls genotyped before this version keep
  the old CN (re-run `call` or `vedette regenotype` them before filtering
  with v12b).
- **Model v12b replaces v5n** — v5n's labels and recipe (wave_score pinned
  at scoring) trained on that CN. On HG002 out of sample, DEL F1 0.514 vs
  0.511 (GIAB v5.0q) and 0.582 vs 0.563 (CMRG). On 20 dataset_paper trios
  the CN alone, under v5n, dropped 165 PASS 1-5 kb deletions a parent also
  carries; retrained, on the 186-genome panel (PASS per genome DEL +7.3 %,
  DUP -17.1 %) the children gain 737 DEL 1-10 kb, 97.7 % with a parent call
  (158 lost, 99.4 %), and 5,004 DEL < 1 kb at 60.9 % (859 lost, 78.7 %): the
  small deletions are its weak side. Cohort gate on the 665 trios of
  dataset_paper quiet in every wave stratum: de novo median per child 27 as
  in production, recurrent de novo sites 2,483 vs 2,480, PASS sites DEL
  59,727 vs 59,598 and DUP 14,083 vs 14,825; the pre-gate is quiet too.
- **`vedette ped-annotate --calls-dir`: a de novo needs a call of the child**
  — the cohort genotyper re-genotypes every site in every sample, so a child
  can be a carrier at a site other samples nominated while the caller found
  nothing in that child. With the per-sample filtered VCFs, a de novo whose
  child holds no call of the same type at the site (reciprocal overlap >= 50
  %, any FILTER) becomes `denovo_genotype_only`, outside `n_denovo`; the
  report gains `child_call`, the summary `n_denovo_genotype_only`. On
  dataset_paper, 57,705 of the 63,934 de novo at PASS sites (GQ >= 20) had
  no call of the child: median 7 per child instead of 27. A blind image
  review of 40 found no de novo among the 26 without a call and 10 among 14
  with a private PASS call and no parental call. The Nextflow pipeline passes
  its `samples/`; `bench cohort` gates on both labels (comparable with older
  runs) and prints the confirmed ones; the HTML report's de novo tables keep
  `denovo` only.

- **`ped-annotate --calls-dir`: a confirmed de novo needs a PASS call of the
  child, no parental call and a private site** — a call of the child was not
  enough: on dataset_paper 90 % of the de novo that kept one held a LowSQ
  call, mostly on sites de novo in several unrelated children (a genotyping
  miss in the parents, not a new mutation). `denovo` now also requires no call
  of the same type in either parent (any FILTER) and at most
  max(`--max-other-carriers` 2, `--max-other-carrier-frac` 0.005 x pedigree
  samples) carriers outside the family; the other GQ-confident de novo with a
  call of the child are `denovo_weak`. New report columns `parent_call` and
  `other_carriers`, summary column `n_denovo_weak`; `bench cohort` counts
  `denovo_weak` in the raw burden. dataset_paper (665 trios): 202 confirmed de
  novo (DEL 173, DUP 29).
- **No carrier limit at a ClinGen dosage-sensitive locus** — a pathogenic de
  novo recurs across families by construction: in the PMS cohort the terminal
  22q13.3 deletion over SHANK3 has 17 to 74 carriers per site outside the
  family, and every one became `denovo_weak`. With `--clingen-genes` /
  `--clingen-regions` (passed by the Nextflow ped step), the limit is lifted
  for a gene of HI 3 (DEL) or TS 3 (DUP), or a score-3 region covered >= 20 %,
  while at most `--max-other-carriers` of the outside carriers are parents in
  the pedigree: the recurrence must come from children (the small deletions of
  dataset_paper in 3q29, 22q11.2 or BRSK2 have 8 to 92 parent carriers). New
  report column `dosage_locus`. PMS (94 trios): 29 -> 113 confirmed de novo,
  84 at SHANK3 in 36 of the 47 children with the 22q13.3 deletion; dataset_paper
  unchanged. The 11 others hold a LowSQ call of the deletion (a 134 kb
  terminal loss seen by depth only), a weakness of the model.
- **`cohort-filter`: LowTransmission and DeNovoExcess trio flags** — with a
  pedigree, an autosomal site is `LowTransmission` when >= 10 trios with one
  heterozygous parent and the other 0/0 transmit it at a rate < 0.2
  (`--trio-min-opp`, `--low-transmission`; trios with GQ >= 20, `--trio-min-gq`), and `DeNovoExcess` when
  >= 3 carrier children, half of them or more, have both parents 0/0
  (`--denovo-excess-n`, `--denovo-excess-frac`). A de novo child whose copy
  ratio supports the type (DEL RD <= 0.75, DUP RD >= 1.25) does not count, so
  true recurrent de novo deletions (22q13.3, 11q13.3) stay PASS. INFO
  `TR_OPP`, `TR_RATE`, `DN_TRIO`, `DN_FRAC`, `DN_NODEPTH`. On dataset_paper
  they remove 8,232 DEL and 581 DUP sites that were otherwise PASS; with the
  other v1.15 changes, PASS sites DEL 59,598 -> 51,517 and DUP 14,825 ->
  13,233, and de novo per child (raw burden) median 27 -> 19, 197 -> 103 in
  the wavy children (wave >= 0.20). Cohort gate quiet on both cohorts.

## v1.14.0 — 2026-11-07

`vedette bnd` calibrates standalone inversions on trios: same-strand
junctions pass at 12 pairs except in genomes with chimeric-library noise, and
common inversions are kept with FILTER `Common`. Store schema, feature schema
and model (v5n) unchanged; calling and genotyping unchanged.

- **`vedette bnd`: same-strand junctions pass at 12 pairs** — standalone
  inversion and fold-back junctions with split reads at both ends are PASS
  at the translocations' threshold (12 discordant pairs) instead of all
  filtered `Inversion`. On 637 dataset_paper and 94 PMS trios, 1.32 and 1.35
  per child are in a parent and 0.031 and 0.074 in the child alone; with an
  unrelated family's parents, 36 % match (population inversions). The ~1
  child-only junction per trio came from a few genomes: a median genome has
  7 kept same-strand junctions (PMS 11), 67 of 2,670 have more than 500, and
  their same-strand junctions are now filtered `NoisyGenome`.

- **`vedette bnd`: common inversions are kept** — a same-strand junction in
  1 % of the run or more was dropped as recurrent; with 12 pairs or more it
  is now kept (flag `common`, FILTER `Common`). On 633 dataset_paper trios,
  recurrent same-strand loci split by transmission: at 605, a child without
  a carrier parent carries the junction at most a quarter as often as the
  run (17q21.31 H2: 42 % of genomes, 30 pairs), at 942 as often as anyone
  (artefacts, a median of 4 pairs). Of the junctions with 12 pairs or more,
  74 % are at the first, 4 % at the second. ~110 per genome in the TSV
  (PMS ~140), ~60-70 in the VCF.

## v1.13.0 — 2026-11-07

`vedette bnd` reads translocations, inversions and the mechanism of terminal
losses from the evidence stores, and the report shows them. Cohort genotyping
reads the store's original BAF and ignores the hets of paralog-dense events.
De novo candidates are sorted by the child's genome quality. Same store
schema, feature schema and model (v5n).

- **Genotype likelihood: hets of paralog-dense events are ignored** — when
  an event holds more hets than a diploid stretch of its length yields
  (Poisson at twice the sample's contig het rate, tail probability
  below `[genotype] baf_paralog_p` = 0.05), its BAF term is dropped: those
  hets come from a paralog's reads whatever the copy number. Cohort
  genotyping of dataset_paper chr12 on the rewritten BAF: 3,653 de novo
  without the check, 2,921 with it (2,840 on the original BAF), Mendelian
  violations 280,264 -> 271,195 (268,078); on the original BAF the check
  is neutral (2,862 de novo, 267,883 violations). `vedette call` does not
  set the contig het rate, so calling-stage genotypes are unchanged;
  `vedette regenotype`, which reads the rewritten BAF, applies the check.

- **Report: a terminal loss a parent also carries is marked inherited** —
  "héritée de <parent>" when a parent has the same terminal loss (same
  contig, reciprocal overlap >= 0.5). With the callable-tail criterion, the
  only terminal losses with identical bounds in two genomes of PMS and
  dataset_paper are a mother's and her child's (chr5:0-141 kb, chr11:134.9
  Mb to qter), both PASS sites carried by those two genomes only.

- **Cohort genotyping reads the store's original BAF** — `vedette
  genotype` reads `<contig>/baf_track` (the GHFC track, QUAL >= 30) when
  `vedette baf` rewrote the store, unless `[genotype] rewritten_baf =
  true`; `vedette regenotype` still reads the rewritten BAF. The likelihood
  counts every het inside a deletion as a mismap (log 0.01 each, up to 50),
  and in paralogous loci the rewritten BAF has ~20 hets per kb: a common
  1.2 kb deletion at chr12:31.12 Mb, genotyped 0/1 in 98 % of dataset_paper
  with identical PE/SR/depth, fell to 40 % carriers, escaped CohortArtifact
  and HighCarrierFrac and gave de novo calls wherever the parents fell to
  0/0. Re-genotyped on the rewritten stores with v5n, dataset_paper had a
  median of 42 PASS de novo (GQ >= 20) per child against 27 in production,
  16,800 of them at 1,503 sites production flagged as artifacts. On chr12
  (2,670 genomes): 3,025 de novo in production, 3,653 with the rewritten
  BAF, 2,840 with the current code on the original BAF (de novo rows at
  sites recurrent in >= 5 children: 996, 1,669, 870).

- **Report: de novo candidates sorted by the child's genome quality** — a
  "qualité enfant" column names what weakens the child's genome (wavy
  coverage, old genome, excess of carried sites), and each family's table
  lists the de novo of good genomes first, then by impact: on the IGV
  review of sub-threshold rows (2026-10-13), calls were true 1 time in 10
  to 13 on old or wavy genomes, 15 in 28 elsewhere.

- **`vedette bnd`: translocations, inversions and the mechanism of terminal
  losses** — a run-level pass on the evidence stores (no CRAM). Inter-
  chromosomal pairs make translocation junctions and same-strand pairs of
  1 kb or more inversion junctions, reciprocal or fold-back (pairs on one
  side: one junction of an inverted duplication), each end placed on its
  split-read pileup (`<S>.bnd.tsv`; the raw scan is cached in
  `<S>.junctions.tsv`). Over the run, a locus joined to 10 distinct loci or
  more is a repeat (chr2:32.9 Mb: ~24,000 in PMS; a translocation's ends:
  1-3) and two loci joined in 5 genomes or more (or 1 %) an artefact or a
  common variant; counting genomes per locus does not work, a median locus
  has junctions in 7 PMS genomes. Each deletion of 100 kb or more reaching a
  contig end, with at most 10 kb of callable sequence past it, then gets its
  mechanism (`<S>.terminal.tsv`): translocation (with the partner's gain when
  the sample has it), inv-dup (a fold-back on the retained side), healed
  telomere (TTAGGG clips within 30 kb on the retained side, or a
  subtelomeric junction), a junction to a repeat within 2 kb of the
  breakpoint (rDNA, acrocentric short arms, decoys: sequence the reference
  does not place), or unknown. A loss called in abutting pieces breaks at its inner piece: 10
  PMS losses seemed to break at 49.32 Mb, the outer piece of losses from
  43.6-49.1 Mb. The report has a "Pertes terminales" section and flags the
  family rows of these losses; a parent with the same junction is a
  balanced carrier. Junctions with split reads at both ends are also written
  as VCF breakend pairs (`<S>.bnd.vcf.gz`, MATEID / EVENT / KIND); PASS
  needs 12 discordant pairs: on 100 dataset_paper trios, junctions in the
  child and in neither parent number ~180 per trio with 4-7 pairs, 2.9 with
  8-11 and 0.2 with 12 or more. Same-strand junctions stay `Inversion`
  (~1 per trio even at 12 pairs). On the 63 PMS terminal losses: 9
  translocations (6 with the partner's end gained), 5 inv-dup (3 with the
  adjacent duplication called), 29 healed telomeres, 6 junctions to a
  repeat, 14 unknown (5 of them mosaic).
  The scan takes ~20 s per genome (pileups made once per contig).

## v1.12.0 — 2026-11-06

Large depth segments are no longer cut by one or two outlier bins, `vedette
train` takes per-row weights, and the mosaic scan places its edges at 1 kb
and keeps a clone in one row. Same store schema, feature schema and model
(v5n); the segment bridging takes effect on the next `vedette call`.

- **`vedette call`: a large segment broken by a short interruption is
  joined back** — the Gaussian depth emission has light tails: one 1 kb bin
  at ratio ~1.3 inside a het deletion costs ~100 nats under CN1 against 37
  for two state switches, and the 2 kb CN0 of a common deletion on the
  remaining allele (chr22:49,319,854-49,321,519, carried by 84 of 319 PMS
  genomes) does the same. A 6.8 Mb terminal 22q13 loss came out as 8
  abutting DEL calls (2 of them LowSQ), and 10 PMS genomes had their
  terminal deletion cut at exactly 49,322,000. Two same-CN segments are now
  joined when the bins between them number at most
  `segment.bridge_max_gap_bins` (3) and at most `bridge_max_gap_frac`
  (0.05) of the shorter side, and their mean ratios agree within
  `bridge_max_ratio_diff` (0.15); the interrupting segments stay as their
  own nested calls, and the Viterbi path is unchanged. Replayed on the
  production VCFs: on PMS 410 joins (869 calls -> 410), 26 of them with a
  PASS piece, among which the 22q13 deletions of 14 genomes; on
  dataset_paper 4,868 joins (10,627 -> 4,868), 127 with a PASS piece,
  mostly aneuploidies (trisomy 12, sex chromosomes) cut in dozens of pieces.
  Small events are untouched (a 1-bin gap needs 20 bins on each side).
  Takes effect on the next `vedette call`; store and feature schemas and
  the model are unchanged.

- **`vedette train`: optional `weight` column in the labeled TSVs** — the
  number of calls a row stands for (default 1), used by the trees and the
  isotonic calibration; the manifest's metrics still count rows and record
  `weighted_rows` / `total_weight`. A few curated verdicts (129 IGV labels
  on depth-only calls) can then weigh against ~50,000 truth and
  transmission labels.
- **Mosaic scan: inner edges refined to the store bin (1 kb)** — segments
  were cut at 1 Mb windows. Each inner edge is now placed where the 1 kb
  depth steps from the next window out to the segment's level, within a
  window of the old edge. A PMS proband's 22q13 loss at f = 0.18 moves from
  42.0 Mb to 41,993,000, 6 kb from its telomere-healing junction (one split
  read); a 38 % loss seen in IGV at 47,730,170 comes back at 47,741,000.
  The edge stays where it was when there is no step to place: the next
  window out is masked (a centromere) or within a quarter of the segment's
  shift from its level (a gain running on past the window), or the step
  lands on a limit of the search. On PMS and dataset_paper the same 20 and
  26 segments, edges moved by a median of 0.28 Mb (at most 0.72 Mb).

- **Mosaic scan: segments no longer cut at their straddling windows** —
  successive 1 Mb windows differ by ~0.01 of the diploid level, so every
  step is significant and the window straddling a breakpoint, kept with two
  neighbours to make the 3-window minimum, formed a blended segment the
  homogeneity test dropped. Such windows are now left out of the
  segmentation (the 1 kb refinement finds the breakpoint inside them), a
  blended segment's end windows go back to the neighbour whose level they
  share, and adjacent segments within 0.1 copies are joined. On PMS and
  dataset_paper: no segment lost or gained; a 22q13 duplication goes from
  44-48 Mb to 41.5-49.3 Mb, and one clone or trisomy split into 2-3 rows
  is one row (a clonal 17q gain, chromosomes 8, 12 and 21): 57 rows -> 52.

## v1.11.0 — 2026-11-05

- **Mosaic scan: a wavy genome needs a fraction of at least 0.3** — depth
  waves of ±15 % read as 15-25 % clones. On the BAF rewritten by `vedette
  baf` (twice the heterozygous sites, a tighter window noise), 9 segments at
  f = 0.15-0.26 passed the BAF test on genomes with a wave score (without
  the segment's contig) of 0.134-0.210, mostly on GC-rich chromosomes. With
  the floor, the 2,960 rewritten genomes give the 22 segments of the 9
  carriers found on the old BAF, plus one 22q13 loss at f = 0.18 on a
  genome at 0.10, the BAF exactly as expected. On the rewritten BAF the
  known mosaics' BAF excess matches its expectation (0.146 for 0.146,
  against 0.108 for 0.157 before).

## v1.10.0 — 2026-11-05

- **`cohort-filter`: a small cohort takes the reference cohort's
  CohortArtifact** — with `--known-sites`, a site common in the cohort (AF >
  `--artifact-af`) whose matching reference site is CohortArtifact is
  CohortArtifact too (INFO `REF_ARTIFACT`; `--no-known-artifacts` turns it
  off). Rare sites keep their own verdict. The founders' HWE test lacks power
  and stability on a small cohort: leaving out any one founder flips ~150
  PMS sites (206 founders), 59 on dataset_paper (1,688), and of PMS's 54,492
  common sites matched in dataset_paper, dataset_paper flags 10,767 that PMS
  does not. On PMS: 11,597 sites flagged from the reference, PASS sites
  28,093 -> 23,129 (all lost ones common: carrier fraction 0.03-0.6, median
  0.33), family-page rows -39 %, PASS de novo candidates 2,203 -> 1,302; no
  22q13 deletion touched (lost chr22 sites > 45 Mb all < 2 kb).

- **`vedette regenotype`** — recomputes GT, GQ, CN, CNQ, RD, BAFN and BAFDEV
  of a sample's raw calls from its evidence store, junction support and
  source kept (INSERT calls copied), so that the filter can be re-run on a
  BAF rewritten by `vedette baf`. On stores whose BAF was not rewritten it
  reproduces the calling-time values: GT, CN and BAFN identical on 44,895
  calls of two genomes, GQ on all but 2, and the filtered output is the same.

## v1.9.0 — 2026-11-05

- **`vedette labels --from-genetics-viz`** (#11) — reads the curators'
  validations of genetics-viz (`validations/vedette.tsv`, append-only: the
  last row of a family, variant and sample not marked Ignore wins) into one
  label table (`present` = 1, `absent` = 0; `uncertain` and `different`
  listed, no training label), with the curated-minus-called breakpoint
  offsets; `--model-version` keeps the validations of one model, and
  `--features` labels one sample's feature rows for `vedette train` (same
  type, reciprocal overlap >= 0.5).
- **Family export: per-carrier evidence** (#8) — for each member, the own
  call behind the row (its filtered VCF, same type, reciprocal overlap >=
  0.5, a PASS call first): `OWN_`, `SQ_`, `SRC_`, `PRECISE_` columns in the
  TSV, and in the Parquet file its id, FILTER, bounds, CIPOS/CIEND, GQ, PE,
  SR, CG, RD, CNQ and model version; per row, the cohort site's AF,
  NSAMPLES, PRECISE_FRAC, SQMEAN, HWE_P, CN_DISC and REF_AF.
- **Site keys** (#9) — `site_key` (`chr:start-end:del|dup`, the cohort
  site's own 1-based bounds) in the family export, and `vedette site-map OLD
  NEW` for the correspondence of sites across a re-merge: same bounds first,
  then mutual best matches by reciprocal overlap (>= 0.5), then leftovers as
  split or merged; on two identical cohort VCFs every site is `same`
  (pairing every overlap read 92,004 PMS sites as "complex": sites overlap
  their neighbours in a real cohort).
- **Family export as Parquet** (#6) — `<FID>.vedette.parquet` with pyarrow
  (`vedette[parquet]`): one line per row x member, typed, list columns,
  versions and the panel of normals in the file metadata; the `.json` gives
  `pon` too.

## v1.8.0 — 2026-11-05

- **`vedette baf`: BAF without a QUAL threshold** — rewrites the BAF of
  existing evidence stores from the sample's SNV VCF (DeepVariant: PASS
  biallelic SNVs, DP >= 10, no QUAL threshold), without the CRAM, about a
  minute per genome; the previous arrays stay as `<contig>/baf_track/`. The
  GHFC VAF track keeps QUAL >= 30, which drops many true heterozygotes: on
  copies of production stores the autosomal het/hom ratio goes from 0.04 to
  0.91 for an old (IP) genome, 0.08 to 1.18 for a 91x one, 1.40 to 1.70 for
  ordinary genomes; karyotypes are unchanged, and a man's X heterozygosity
  falls from 0.08-0.12 to 0.02-0.03 on the old genomes. Store schema 0.6
  (`baf_source`). The calls' BAF features (BAFN, BAFDEV) are unchanged
  until a new model is trained on them.
- `--snv-vcf` reads PASS (or unfiltered) sites only, with FORMAT/DP as the
  site depth when given: DeepVariant's RefCall records are no heterozygous
  sites.

## v1.7.0 — 2026-11-05

- **Family export: rare non-PASS sites** (#10) — with `--events-pass-only`
  the events page keeps PASS sites only, and `<FID>.vedette.tsv` now also
  holds the non-PASS sites carried by at most 20 % of the cohort
  (`--export-nonpass-max-carrier-frac`, recorded in the `.json`), for a
  reader to show behind a toggle. Most non-PASS sites are carried by over
  half the cohort (dataset_paper: 167,560 of 190,367, 33x the carriers of the
  PASS sites) and stay out; the export grows by about 7 %.
- **Report: one row per inherited sub-threshold event** — members of a
  family carrying the same sub-threshold event (same type, overlap > 50 % of
  the larger) share one row instead of one row each (in v1.6.0, 7 PMS
  events took 15 of the 41 large-DUP rows).

## v1.6.0 — 2026-11-05

- **Report: large sub-threshold duplications** — the family pages keep, as
  "SOUS-SEUIL GRANDE DUP" rows, a carrier's LowSQ duplications (CN >= 3,
  GQ >= 90) once joined across gaps of at most 10 % of the joined span
  (1 Mb at most), when >= 100 kb, private to the family (the joined event
  and its largest piece), on a genome neither wavy nor low quality, and not
  on a sex chromosome the carrier's karyotype changes. The v5 IGV review
  found 12 of 15 sub-threshold DUPs >= 100 kb true, and SQ ranking nothing
  below the threshold; a de novo 15q11.2q13 duplication at CN 4 was cut
  into LowSQ pieces (1.1 and 5.7 Mb). Same per-genome cap as the NDD tier.

## v1.5.0 — 2026-11-05

- **Impact score: ClinGen dosage map** — `vedette report --clingen-regions
  --clingen-genes` read the ClinGen curation lists (GRCh38). A CNV covering
  >= 90 % of a region scored 3 (HI for a loss, TS for a gain) gets +1.00
  (2A), >= 20 % +0.45 (partial overlap kept visible: depth calls stop in the
  repeats flanking recurrent regions); one lying inside a region curated
  "dosage sensitivity unlikely" (score 40) gets -1.00, new level `bénin` /
  `benign`. Gene HI 3 counts as an established dominant NDD gene for losses,
  gene TS 3 gives +1.00 to a complete duplication. GeneTrek still scores the
  genes ClinGen has not. Found by the v5 IGV review: a de novo 15q11.2q13
  duplication (copy number 4, affected child) was on its family page at
  +0.15 ("TS non évaluée"); it is now +0.45, a complete 16p11.2 BP4-BP5
  duplication +1.00 instead of +0.15. On PMS's PASS sites: 14 levels up,
  212 to benign, none down otherwise. The export JSON names the ClinGen files.

## v1.4.2 — 2026-11-05

- **docs** — ROADMAP: `CohortArtifact` is unstable on a small cohort. On
  PMS (214 founders), about 140 common sites sit right at the HWE threshold
  (1e-6), so one founder fewer flips 163 FILTERs; rare sites are unaffected.
  Options listed: a one-sided heterozygote-excess test, a threshold scaled to
  the founder count, an F margin. No change to the package.

## v1.4.1 — 2026-11-05

- **docs** — `docs/EXPORT.md` gave the `wavy` QC flag at wave ≥ 0.2; the
  report flags it at ≥ 0.128 (`qc.WAVE_WARN`). No change to the package.

## v1.4.0 — 2026-11-04

VCF coordinates follow the spec, and the family pages get a machine-readable
export (genetics-viz issues #5, #7, #10). Same store schema, feature schema
and production model (v5n) as v1.3.3.

- **VCF coordinates (format change)** — `POS` is now the padding base before
  the event and `END` its last base (VCF 4.3, symbolic alleles), with
  `SVLEN = ±(END - POS)`. Vedette wrote `POS` on the first affected base and,
  htslib setting `END = POS + |SVLEN|`, `END` one base past the last one: one
  base to the right on both sides (a junction deletion's `POS` sat one base
  after the breakpoint read from the clipped reads). The merge also read the
  per-sample `END` as the end and wrote it +1 again, so a cohort site ran one
  base past its calls. All reading and writing of SV coordinates now goes
  through `vcfout.span` / `vcfout.sv_record`. New files carry
  `##vedette_coords=padded`; Vedette files without it are read with the old
  convention, so existing per-sample VCFs and cohorts stay usable. TSV outputs
  keep their 0-based half-open intervals; their `end` loses the extra base.
- **Family export** — `vedette report --family-events` writes
  `families/<FID>/<FID>.vedette.tsv` (the events page's rows: `kind` site /
  subthreshold / mosaic / chromosomal, cohort site ids, 1-based inclusive
  bounds and `vcf_pos`, `impact_score` / `impact_level` / `impact_reason`,
  complete exonic and intronic coding-gene lists with Ensembl ids, own-call
  and support codes, per-member `GT`/`GQ`/`CN`, each child's inheritance code
  and DNQ), `<FID>.vedette.qc.tsv` (per member: wave, PASS sites carried,
  carrier excess, de novo candidates, karyotype, flag codes) and
  `<FID>.vedette.json` (`schema_version` 1, Vedette and model versions,
  member order). Format and coordinate convention: `docs/EXPORT.md`.
- **Report** — merged rows keep every cohort site id through the second
  collapse (the count of collapsed sites was reset to the rows of the second
  pass).

## v1.3.3 — 2026-11-04

- **pedigree** — a repeated sample line whose sex or phenotype differs from
  the first is no longer reported as an "identical" duplicate: the warning
  names the conflict and the line kept. In the PMS pedigree, two
  individuals were each written twice, once per sex — the second line was a
  missing parent's. The first line is still the one used.

## v1.3.2 — 2026-11-04

- **tests** — `tests/test_tensor.py` passes the CI lint (import order,
  `zip(strict=True)`); v1.3.0 and v1.3.1 failed the lint job, tests and
  container passed. No change to the package.

## v1.3.1 — 2026-11-04

- **tensors (fix)** — counts are capped at 60,000 before the float16 cast:
  soft-clip piles in repeats passed float16's 65,504 and were written as
  inf (15 of the first 299 production genomes, `sr_left`).

## v1.3.0 — 2026-11-04

First step of the CNN second opinion (ROADMAP 1sexdecies). No change to
calling, filtering or the cohort stages; same store, feature schema and
production model as v1.2.0.

- **tensors** — new `vedette tensors`: each call of a filtered VCF (default
  PASS and LowSQ, >= 1 kb) becomes a 13 x 256 track over the call and one
  call length of flank per side (>= 5 kb), read from the evidence store
  only — log2 copy ratio and masked fraction, the panel of normals' median
  and MAD on the same bins (cohort context), heterozygous-site density and
  BAF deviation, DEL/DUP pair ends, soft clips by side, CIGAR deletions,
  insert-size shift, call footprint — plus 12 scalars. One `.npz` per
  genome (~1 MB, ~20 s, ~1,200 calls). The PMS SHANK3 deletion rejected by
  v5n (SQ 0.38) reads as a clean two-step loss: log2 ratio -1.0 inside,
  flat flanks, no heterozygous site, flat panel.

## v1.2.0 — 2026-11-04

Panel of normals in production, sex chromosomes handled end to end, and a
sex-chromosome karyotype per genome. dataset_paper (2670 genomes) and PMS
(319) re-called and re-run with this version: autosomes unchanged against
the previous production, chrX of men at their hemizygous baseline,
Mendelian violation rate 3.15 % -> 2.38 % on dataset_paper. Evidence-store
schema 0.5 (0.1-0.4 still read); feature schema and production model
(`models/v5n`, SQ >= 5) unchanged.

- **report, Nextflow** — a re-filter run (`--steps filter,… --calls_dir`)
  published only the filter outputs under `samples/<S>/`, and the report,
  which reads each evidence store there, silently lost the « Chromosomes
  sexuels » section, the per-genome wave alerts and the depth-based row
  bounds (2670-sample run, 2026-11-02). The pipeline now symlinks each
  sample's evidence store and raw call VCF (+ index) from `--calls_dir` into
  `<outdir>/samples/<S>/` (existing entries are left alone; nothing when
  `--calls_dir` is the run's own `samples/`). `vedette report` warns with the
  count of samples without a store and the sections they miss, and stops
  when no sample has one (`--allow-missing-stores` to report anyway).
- **production** — the Nextflow pipeline calls with a panel of normals: the
  per-bin median of 300 unrelated dataset_paper founders (no SVD). PMS
  re-called with it: cohort sites 104,498 -> 75,335, median apparent de novo
  per child 67 -> 52, Mendelian violations 3.13 % -> 2.61 %, all 79 SHANK3
  families kept, the reviewed 22q13 deletions fully PASS. Common CNVs leave
  the depth channel (they stay detectable through junctions).
- **filter** — large duplications (>= 100 kb, CN >= 3) whose heterozygous
  sites show the allelic imbalance of a copy gain (mean |VAF - 0.5| >= 0.12,
  >= 30 sites, < 50 % segmental duplication) keep PASS whatever their SQ
  (`SQ_OVERRIDE=LARGE_DUP_BAF`). The model scored every large depth-only gain
  near 0: a trisomy 21, two 15q11-q13 duplications, a 7q11.23 duplication, a
  trisomy 13 and a trisomy X were LowSQ. One rescue per genome in median.
- **report** — « Anomalies chromosomiques constitutionnelles »: the mosaic
  scan's whole-copy segments (aneuploidies, arm-level and large gains or
  losses, BAF-confirmed) get a table, and a family-page row when no PASS row
  covers them; fragments fold into it.
- **call** — the wave QC score is measured on the depth as sequenced, before
  any panel of normals (every wave threshold is calibrated on it); with a PoN
  the corrected depth is scored too (`wave_score_pon`). Evidence-store schema
  0.5 (0.1-0.4 still read).
- **report** — row bounds are no longer set on depth for duplications or for
  carriers with wave >= 0.2: a second IGV review of 39 adjusted rows found the
  adjustment right 7/7 on carriers below wave 0.128, 9/18 above 0.2, and both
  adjusted duplications wrong (a coverage wave read as a 23 Mb gain).
- **report** — fragments of a mosaic segment (same lone carrier, inside the
  segment, at its copy number) are folded into the mosaic row; a deeper
  event inside it stays a row. A clonal dataset_paper genome went from 120
  fragment rows to its 12 mosaic rows.
- **cohort stages on several cores** — `merge`, `cohort-filter`,
  `ped-annotate`, `bench trios` and `report` take `--jobs` (default: every
  allowed CPU; Nextflow passes its `cpus`, now 16 for these stages). Each ran
  on one core: ~14 h end to end after the calls on the 2670-sample cohort.
  The work is split by contig, by block of sites, by 10 Mb region or by
  family and restitched in file order, so the outputs are those of the
  serial run (checked on PMS: identical sites, cohort VCF, Mendelian report
  and family pages). PMS with 16 cores: merge 7 min -> 70 s, cohort-filter
  17 min -> 86 s, ped 3.5 min -> 19 s, report 12 min -> 3 min.

- **report** — « Chromosomes sexuels »: per genome, chrX and chrY copy
  number on the raw depth of the bins where the panel of normals tells the
  sexes apart, chrX heterozygosity relative to the autosomes and chrX BAF;
  XX/XY/X0/XXY/XXX/XYY, intermediate levels (mosaic, partial loss of Y), a
  heterozygous single X (DNA contamination?) and pedigree-sex discordances
  are listed and flagged in the carrier QC column. On 2989 GHFC genomes: one
  XXY, one XYY, one XXX, a probable 45,X/46,XX mosaic, 8 partial losses of Y,
  4 men with a heterozygous X, and 5 PMS families whose two parents have
  their sexes swapped.
- **call (fix)** — with a panel of normals, a male chrX/chrY was divided by
  the male panel median (~0.5) and came out at ratio 1.0 against a baseline
  of 0.5: every male had his whole chrX and chrY called a CN 2 DUP (1,501
  dataset_paper men, 156 Mb of chrX in median), and cohort genotyping read
  every man as a carrier of the chrX DUP sites. The normalized ratio is
  brought back to the sample's baseline (ploidy / 2). Re-called male genome:
  autosomes identical, chrX depth DUP 156 -> 0.2 Mb; female genome
  identical. Stores and calls made with a PoN before this fix must be
  re-called for the men.
- **call, genotype (fix)** — the depth noise (sigma0) is fitted around the
  contig's own baseline and expressed at CN2: on a male chrX at 0.5, the
  former 0.7-1.3 window kept ~170 of 147k bins and gave sigma0 0.02 instead
  of 0.08, so single-bin dips became hemizygous deletions (about a third of
  the men genotyped 1/1 at recurrent chrX sites, ~75 chrX "de novo" per
  child). Hidden before the PoN fix, which left male chrX at 1.0.
- **report** — the de novo candidates a sex-chromosome aneuploidy explains
  (chrX of an XXY, XXX or X0 child, chrY of an XYY one) leave the de novo
  guard's count and the family tables, with a note pointing to « Chromosomes
  sexuels ». An XXY boy of dataset_paper had 681 of his 695 de novo sites on
  chrX: he was excluded as a technical outlier, and a 1.4 Mb piece of his
  extra X over MECP2 read as a de novo duplication. On the family events
  pages those calls read « caryotype XXY » instead of « de novo », without
  the de novo alerts.
- **karyotype** — GC bias guard: raw depth carries the genome's GC bias and
  chrX, AT-rich, reads like chr4. A dataset_paper man (wave 0.50, autosomes
  from 1.68 copies on chr4 to 3.55 on chr19) read chrX 0.84 / chrY 0.65
  (« intermédiaire »), a PMS woman chrX 1.70 (« mosaïque ? »). New
  `gc_contrast` (median CN of chr16/17/19/22 minus chr4/5/13/18; 14 of 2989
  genomes above 0.5): above 0.5 an abnormal X/Y reading becomes « ? » with a
  GC-bias note, an XX/XY one is kept. Only those two genomes change.
- **cohort-filter, ped-annotate, bench trios** — chrX/chrY aware: men are
  hemizygous outside the PARs (male founders out of the HWE test, carrier
  fraction per sex, CN discordance against the carrier's ploidy), a son's
  chrX comes from his mother only, chrY from the father only.
- **cohort-filter** — `ChrYNoDepth`: on chrY outside the PARs, a site whose
  carriers' copy number does not support the SV type (fewer than half of
  them above / below their baseline) leaves PASS. dataset_paper, once the
  men's chrY was called at its baseline: 525 chrY PASS sites, 453 of them
  small junction-only calls in the Y repeats carried by up to two thirds of
  the men, with a son disagreeing with his father in 40-54 % of the pairs
  carrying them; the 70 deletions the copy number supports, 20 %. Sites
  shorter than one depth bin (1 kb) are flagged too, their carriers' CN
  being set by the junctions: father/son discordance 34 % (DEL) and 86 %
  (DUP) below 1 kb, 10 % and 24 % above; 55 chrY PASS sites left.
- **filter** — the default operating threshold is SQ >= 5 (was 13), the
  operating point of the shipped model `models/v5n`: without a site TOML
  setting it, a run filtered far more than production.
- **pedigree** — sex written as "1.0"/"2.0" (the GHFC pedigrees) is parsed;
  it read as unknown for every individual.

## v1.1.0 — 2026-10-13

Production model, mosaic detection and a report reworked after an IGV review
of 138 rows by the GHFC lab. Same evidence-store and feature schemas as
v1.0.0: existing stores and calls stay valid.

### Filtering

- **Production model `models/v5n`**: the v5 estimators with the per-genome
  `wave_score` pinned to -1. v5 had learned a step on that feature: genomes
  with wave >= ~0.12 passed 10-18k calls instead of ~5k (a third of PMS, 97
  dataset_paper genomes). Identical to v5 on every other genome. On PMS:
  cohort sites 215,867 -> 104,498, median apparent de novo per child
  273 -> 67; on dataset_paper: 522,992 -> 361,359 sites, 559 -> 194.
- `neutral_features` in the model manifest and `vedette train --neutralize
  NAME=VALUE` pin a feature to a constant at training and scoring.

### Mosaics

- Low-fraction clones (~15-25 % of the cells) are no longer rejected by a
  fixed BAF floor: the expected BAF shift is measured on the sample's own
  heterozygous sites, against a depth-aware null (a shallower region has a
  wider BAF spread), and must hold window by window. PMS and dataset_paper:
  no segment lost, 2 new in each (a 20 % 22q13 loss confirmed in IGV).

### QC

- `vedette wave` writes the coverage-wave score into evidence stores called
  before schema 0.4, recomputed from the stored depth (exact to float32).
  dataset_paper: 2,517 stores had none; 476 of its 2,670 genomes are wavy.

### Report

- **Row bounds set on the carriers' depth** for events of 50 kb and more,
  compared with the family's non-carriers: on the reviewed rows, the start
  error went from 0.3-10 Mb to a few kb (e.g. 50,435,001 -> 49,884,001 for
  49,883,222 in IGV).
- **De novo tables list events, not cohort sites**: a PMS proband's 8.2 Mb
  22q13 deletion was 61 rows.
- **De novo alerts** « < 1 kb » and « récurrent » below 10 kb: the 7 false
  high-impact de novo rows of the review, none of the 56 true ones.
- **Sub-threshold NDD tier**: calls rejected by the score alone with a clear
  copy number in an established NDD gene, private to the family, shown
  greyed for review; none for wavy genomes or for older, lower-quality
  genomes (`--low-quality-prefix`), at most 3 per genome.
- Mosaic segments are rows of the family pages; the mosaic alert gives the
  bounds in Mb with one decimal.
- No dead link for families above the per-page member limit.
- Lower memory: sub-threshold candidates held in compact arrays (dataset_paper
  went past 32 GB).

## v1.0.0 — 2026-10-05

First release. Germline DEL/DUP calling from WGS with post-calling filtering,
cohort re-genotyping and pedigree-aware reporting, run end to end by the
Nextflow wrapper (`workflows/nextflow`) on SLURM.

### Pipeline

- **call** — per-sample multi-evidence calling (depth CN-HMM, discordant
  pairs, split reads incl. hidden splits, insert-size shift, BAF) into a
  schema-versioned Zarr evidence store; downstream stages never re-read the
  CRAM.
- **filter** — hard filters, then a calibrated per-type score (SQ,
  gradient boosting, models/v5, operating threshold SQ ≥ 5); large deletions
  the model under-scores are kept when chromosome-level depth agrees.
- **merge / genotype** — cohort site clustering with recurrence rescue, then
  re-genotyping of every sample from its store.
- **cohort-filter** — artefact, HWE, carrier-fraction and CN-discordance
  flags; directional genotype discordance; reference-cohort annotation
  (`--known-sites`, CommonRef).
- **ped** — Mendelian inheritance and de novo candidates per trio.
- **mosaic** — chromosomal-scale mosaic CNVs (fractional copy number,
  confirmed by BAF and window homogeneity), per sample from the store.
- **report** — cohort HTML report and per-family event pages.

### Family event pages

- One row per biological event: overlapping/adjacent sites of the same
  carriers merged, ends taken from the carriers' own chained PASS calls,
  genes/impact recomputed, majority inheritance.
- Impact score after the ACMG/ClinGen CNV grid (sections 1-3), DEL and DUP
  scored separately, GeneTrek standing in for the ClinGen dosage map.
- Carrier QC alerts: wave (without the row's own contig), PASS carrier load
  (≥ 5× cohort median), de novo outlier (≥ 5× cohort median), large-CNV
  burden (≥ 3 events ≥ 1 Mb), mosaic segment.
- Own-call status, re-genotyped CN support, LCR/segdup overlap, IGV links,
  manual true/false/uncertain validation with TSV export/import.

### Known limitations

- Specificity of carriers assigned by cohort re-genotyping alone (no own
  call) is low; the pages show the own-call status and filter on it by
  default.
- A carrier without an own PASS call keeps its cohort site's breakpoints,
  which can overshoot its event (edge-CN test at genotyping planned).
- Mosaic detection: autosomes only, segments ≥ 3 Mb; complete losses are not
  confirmed by BAF (no heterozygous sites left).
- Impact score: no triplosensitivity (gains of dosage-sensitive genes are
  under-scored), no 5'/3' distinction for partial deletions, inheritance and
  phenotype not counted.
- The stored wave score is inflated by large CNVs; the report corrects it
  per row only.
- Per-sample filtered VCFs written before v1 may carry call ends up to 1 kb
  past a contig end; merge and report bound them.
- Not published to PyPI or bioconda.
