# Design: reference-allele reads and mappability-aware depth in the evidence store

Status: decisions settled 2026-12-02 (section 5); steps 1, 3, 4 and 5 of section 6
implemented (`ref/`, `depth_allmq`, schema 0.8; section 7 lists what the specification left
open and how the code reads it). Written 2026-12-02 against `dev/3.0` at `640b3d5`
(store schema 0.7 in `src/svengers/extract/store.py`; the schema-0.8 work of
`m2/store-0.8` and the PoN 0.3 work of `m2/pon-0.3` are in progress in parallel).

Two additions need decisions before code:

- **A. Reads and pairs supporting the reference allele at a breakpoint**, so that
  every stage that genotypes from the store (own calls, cohort genotyping of every
  site in every genome, de novo checks) can work on alt / (alt + ref) instead of
  alt counts against a coverage-scaled rate.
- **B. Mappability-aware depth**: an all-MAPQ depth track beside the current one,
  and a per-bin mappability fraction, so that CNVs in segmental duplications can be
  called (flagged, as paralog-aggregate copy number) instead of missed.

Every number below carries its provenance:

- **[measured, synthetic]**: measured in this work on a synthetic 30x data set
  (scripts described in the appendix; not committed);
- **[measured, simulation]**: measured on simulated deletions (appendix);
- **[code]**: read from the repository at the commit above;
- **[checked]**: read on the named external source on 2026-12-01/02;
- **[computed]**: arithmetic from stated inputs;
- **[estimate]**: judgement, to be measured on real genomes before the decision is final.

## Summary of the recommendations

| | Recommendation | Size per 30x genome |
|---|---|---|
| A | **Reference-span tracks written by the CRAM scan** (design A1 below): per contig, a uint8 count of reads whose aligned block spans `[p-20, p+20]` sampled every 25 bp, leaving out the reads whose clip or CIGAR deletion the store already records; and a uint8 count of concordant pairs whose unsequenced gap contains `p`, every 100 bp. The cohort genotyper interpolates them at the site's breakpoints (moved to this genome's own clip/CIGAR pileup when there is one) and replaces the negative-binomial junction term by a beta-binomial on alt / (alt + ref), per channel (reads, pairs). | ~63 MB + ~15 MB [measured, synthetic] |
| B | **`<contig>/depth_allmq`**: depth at every MAPQ on both paths (CRAM path: the scan counts it; fast path: a second mosdepth bedgraph `-Q 0` from ghfc-ngs, with the scan count as fallback). **Mappability per bin as a reference resource** (not in the store), computed with GenMap (k = 100, E = 2) on the exact SVengers FASTA. Calling use (paralog-aggregate CN, flagged) is later method work. | fast path ~4 MB, CRAM path ~22-25 MB [measured, synthetic]; mappability 0 per genome |

Both need a re-scan of every CRAM, which schema 0.8 already requires: they should
ride on the same re-scan (open decision D-A5). Both change genotypes or features,
so they belong to 3.0 under the method freeze of 2.6.0 (`docs/ROADMAP.md`).

---

## 1. What the code does today

- `svengers call` scans the CRAM once (`extract/scan.py`, one process per contig).
  Per primary, non-duplicate read with MAPQ >= `min_mapq_evidence` (10) it records soft
  clips >= 15 bp with clip base quality >= 10 (`sr/`), CIGAR deletion runs >= 30 bp
  (`cig/`), discordant pairs from the leftmost read (`pe/`, DEL-like when the span
  exceeds mu + 4 sigma), and the mean template length of proper pairs per 100 bp bin
  (`ins/`). On the CRAM path it also counts read starts with MAPQ >= 1
  (`min_mapq_depth`) per 100 bp bin; on the fast path depth comes from the 1 kb
  mosdepth median bedgraph (MAPQ >= 40) and the scan counts no depth. [code]
- Nothing in the store says how many reads or pairs **support the reference
  allele** at a position.
- The genotyper (`genotype/likelihood.py`) adds, per genotype, a Gaussian depth term,
  a BAF term, and a negative-binomial term on `pe + sr + cig` with mean
  `0.12 x haploid coverage x dosage` (`_JUNCTION_EFFICIENCY`), or
  `mismap_rate (0.005) x mean depth` for 0/0, overdispersion 0.75. [code]
- The cohort genotyper (`cohort/genotyper.py`) counts, per site and genome, pairs
  whose left read is within mu + 3 sigma of the start and mate within mu + 3 sigma of
  the end, right clips within 100 bp of the start and left clips within 100 bp of the
  end, and CIGAR deletions within 100 bp of the start whose size is within 20 %. The
  store is never the CRAM again: ~238k cohort sites, 2,670 genomes in the
  largest cohort (comments in `genotyper.py`). [code]

### How badly calibrated is the alt rate? [measured, simulation]

On simulated deletions at 30x (appendix B), the alt support the cohort genotyper
counts for a heterozygous carrier, per unit of haploid coverage:

| deletion size | 60 bp | 150 bp | 300 bp | 1 kb | 5 kb |
|---|---|---|---|---|---|
| efficiency, ideal reads | 0.88 | 0.82 | 1.32 | 1.81 | 1.77 |
| efficiency, "hard" (alt loss, coverage noise) | 0.58 | 0.59 | 0.90 | 1.22 | 1.20 |
| model constant | 0.12 | 0.12 | 0.12 | 0.12 | 0.12 |

The model expects 5-15x fewer alt reads than a carrier yields, so on its junction
term alone a heterozygous carrier is almost always more likely 1/1 than 0/1
(confusion tables in appendix B). Real reads lose more alt support than the
simulation (repeats at junctions, clip quality, MAPQ), so the real factor is lower:
the "~10x" of the brief sits in this range. This alone is fixable without a schema
change (design A0), but an alt count has no denominator: local coverage, GC and
lost alt reads all move it, which a ratio cancels.

---

## 2. Problem A: reference-allele reads

### 2.1 Requirements

1. Any breakpoint, including those of sites found in other genomes after this
   genome's scan, must be answerable from the store alone.
2. Reads and pairs carrying the alt junction must not be counted as reference:
   reads clipped at the breakpoint, reads with a CIGAR deletion across it,
   discordant pairs, supplementary pieces.
3. Cost per site x genome in the cohort genotyper must stay O(1) or O(log n).
4. Size: stores are 80-120 MB per 35x genome today (`store.py` docstring) [code,
   estimate there]; 10k genomes ~1 TB.

### 2.2 Designs compared

Four designs (A0 is the no-schema baseline). Sizes are for a 30x genome of
~620 M reads / ~310 M pairs [computed: 30 x 3.1 Gb / 150 bp], measured on a synthetic
10 Mb region with uniform fragment starts (the positional part is close to maximum
entropy, so real genomes should not be larger per read) and scaled to 2.9 Gb of
non-N sequence, written as zarr v3 arrays with the store's default codec
(`EvidenceStoreWriter` passes no codec) [measured, synthetic].

#### A0. Recalibrate the alt-only model (no store change)

- **Stored**: nothing new.
- **Change**: replace `_JUNCTION_EFFICIENCY = 0.12` by per-size-class efficiencies
  fitted on HG002 truth or on the cohort's confident heterozygous own calls.
- **Accuracy** (junction term alone, flat prior, test half; appendix B):
  genotype accuracy 0.63-0.71 with the current constant -> 0.91-0.95 recalibrated
  (ideal) and 0.82-0.86 (hard). Heterozygous and homozygous carriers stay confused
  (12-37 % of each carrier class at 300 bp and 1 kb in the hard scenario), because the count has no denominator.
- **Cost**: none. Works on 0.7 stores.
- **Verdict**: worth doing regardless (it is also the fallback for stores and sites
  without reference counts), but does not solve problem A.

#### A1. Reference-span tracks (per-position spanning coverage, sampled)

- **Stored** per contig, written by the scan worker with the rest of the contig:
  - `ref/span` uint8 `[ceil(L / 25)]`: at grid position `g = 25 j` (0-based), the
    number of reads whose aligned block covers `[g - 20, g + 20]`. Reads counted:
    primary, not duplicate/secondary/QC-fail/supplementary, MAPQ >= 10 (the
    evidence threshold, so alt and ref share it), **and without a recorded junction
    feature** (no clip written to `sr/`, no deletion run written to `cig/`, and in
    0.8 no insertion written to `cig_ins/`). Blocks are split at D/N runs >=
    `min_cigar_sv` (and, with 0.8, at I runs >= the insertion threshold).
    Saturating at 255.
  - `ref/gap` uint8 `[ceil(L / 100)]`: at `g = 100 j`, the number of same-contig FR
    pairs with `|tlen - mu| <= 3 sigma` (the store's insert model), both mates
    MAPQ >= 10 (mate MAPQ from 0.8), whose unsequenced gap `[end of leftmost read,
    start of mate)` contains `g`. Counted once, from the leftmost read. Disjoint
    from `ref/span` (no read covers a gap position). **Pairs with a junction
    feature on either mate are left out**, as for `ref/span`: the leftmost read's
    own clip, deletion or insertion is known in the same loop iteration; the
    mate's is read from its CIGAR in the `MC` tag (a soft clip >= `min_clip_len`,
    a D/N run >= `min_cigar_sv`, with 0.8 an I run >= the insertion threshold).
    When a CRAM has no `MC` tag, the mate counts as clipped if its aligned span
    `pos + tlen - mate_start` is shorter than the read length minus `min_clip_len`.
    The mate's clip base quality is not known at the leftmost read, so this test is
    a little stricter than the `sr/` rule (it also leaves out pairs whose mate has a
    low-quality clip).
  - attrs: `ref_span_stride`, `ref_span_anchor`, `ref_span_min_mapq`,
    `ref_gap_stride`, `ref_gap_z`, `ref_gap_mate_rule` (`mc` or `span`).
- **How counts at a breakpoint are read**: linear interpolation between the two grid
  values around `p`, at the site's start and end, summed (reads); same for pairs.
- **Size** [measured, synthetic, zarr default codec]:

  | array | stride | MB / genome |
  |---|---|---|
  | `ref/span` | 16 | 96 |
  | `ref/span` | **25** | **63** |
  | `ref/span` | 32 | 50 |
  | `ref/span` | 50 | 34 |
  | `ref/gap` | 50 | 31 |
  | `ref/gap` | **100** | **15** |
  | both, per-bp (no sampling) | 1 | 1,406 |

  Delta-coding the uint8 values to int8 saves 0-8 %; zstd level 9 saves 2-5 %;
  blosc-zstd with bitshuffle is worse on these arrays [measured, synthetic]. Not
  worth a codec change.
- **Accuracy**: the clipped reads at a junction have an aligned end at the junction
  plus microhomology plus chance matches (0-8 bp in the simulation), below the 20 bp
  anchor, so they never span the breakpoint itself; reads with a CIGAR deletion are
  split into blocks and span neither breakpoint; discordant pairs fail the
  concordance test; supplementary records are not counted. Leaving the reads with a
  recorded clip or deletion out of the track matters for the **sampled** track:
  without it, the clipped reads of a carrier form a sharp V around the breakpoint
  that a 32 bp grid interpolates badly. The same holds for pairs: in a carrier,
  a concordant pair whose mate is clipped at the junction has a gap that reaches
  to ~20 bp of the breakpoint, and would be counted as reference there at any
  stride; hence the mate test of `ref/gap`. Appendix B describes its pair track as
  every concordant pair within 3 sigma, without this test: its effect is not
  measured. Genotype accuracy (beta-binomial, flat prior; appendix B):

  | read track | 60 bp | 150 bp | 300 bp | 1 kb | 5 kb |
  |---|---|---|---|---|---|
  | exact counting, ideal | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
  | exact counting, hard | 0.990 | 0.990 | 0.983 | 1.000 | 0.997 |
  | stride 32, all reads, hard | 0.877 | 0.877 | 0.895 | 0.993 | 0.997 |
  | stride 32, without featured reads, hard | 0.973 | 0.980 | 0.963 | 1.000 | 0.997 |
  | **stride 25, without featured reads, hard** | **0.980** | **0.990** | **0.983** | **1.000** | **0.997** |
  | stride 50, without featured reads, hard | 0.959 | 0.940 | 0.932 | 0.993 | 0.997 |
  | stride 100, without featured reads, hard | 0.812 | 0.807 | 0.838 | 0.961 | 0.964 |

  Known errors: (i) the aligner may extend a read through a junction with
  mismatches instead of clipping it when the overhang matches the reference by
  chance or by homology over >= 20 bp: such reads count as reference (not modelled
  in the simulation); (ii) the alt pairs of a deletion shorter than ~3 sigma of the
  insert look concordant and their gap contains both breakpoints: in the
  simulation, homozygous 60 bp and 150 bp deletions show 17 and 26 "reference" pairs.
  The pair channel is therefore used only for events >= 5 sigma (~400 bp at
  sigma = 80); (iii) a ref read spans both breakpoints of a deletion shorter than
  ~110 bp and is counted twice; the per-size-class calibration absorbs it.
- **Breakpoint precision** [measured, simulation]: counting at a breakpoint 30 bp
  off turns the alt reads into "reference" (accuracy 0.63-0.95, exact counts), 10 bp
  off is harmless. Moving each breakpoint to this genome's own pileup (median of the
  clip positions, or of the CIGAR deletion starts/ends, >= 2 reads within 100 bp)
  restores 0.98-1.00 at 30 bp off; at 100 bp off the 100 bp search window is too
  narrow (0.78-0.85 from 150 bp up). A genome with no pileup there is a non-carrier, or a carrier
  without clips, for whom the exact position matters less.
- **Cost at call time** [estimate]: per counted read, two integer appends to a
  buffer (grid start and end index), flushed with `np.add.at` per million, as the
  read-start depth buffer of the CRAM path; per leftmost concordant pair, two more,
  plus a scan of the mate's `MC` CIGAR string (a few operations; the aux tags are
  decoded anyway in 0.8 for the mate MAPQ). The reads with a recorded feature are
  known in the same loop iteration, at no extra cost. Python overhead ~5-10 % of
  the scan (to be measured with the `extract/scan.py` profile of the roadmap);
  negligible in a compiled scan. Memory:
  an int32 grid difference array per contig, 40 MB for chr1 at stride 25 and 10 MB
  at stride 100 [computed].
- **Cost in the cohort genotyper**: per site x genome, four interpolations,
  O(1). The arrays load once per contig with the depth: 10.0 MB + 2.5 MB for chr1
  [computed].
- **Verdict**: recommended. Fixed definition (anchor, MAPQ, stride chosen at scan
  time), small, O(1), exact enough at stride 25-32.

#### A2. Targeted second pass at candidate breakpoints, plus a cohort re-scan

- **Stored**: per own candidate, exact SVTyper-style ref/alt counts (a few
  integers per breakpoint); per cohort site and genome, the same, written by a new
  cohort step that re-reads each CRAM.
- **Accuracy**: the best possible: any definition (read names deduplicated
  between channels, insert-size likelihoods per pair, realignment to the alt
  allele as Paragraph does).
- **Cost at call time** [estimate]: an indexed fetch per candidate breakpoint. A CRAM
  slice holds 10,000 records by default (htslib), ~50 kb of genome at 30x
  [computed: 10,000 / 0.2 reads per bp], decoded whole for any fetch inside it.
- **Cost in the cohort**: ~238k sites x 2 breakpoints = ~476k fetches per genome,
  one every ~6 kb on average [computed], so nearly every slice is decoded: a full
  CRAM decode per genome **per cohort genotyping round**, and again whenever new sites
  arrive. For the 2,670-genome cohort that is ~2,670 x 15-20 GB of CRAM read per
  round [estimate of CRAM size], and it needs the CRAMs online at the cohort stage.
- **Verdict**: rejected. It breaks the "store only" design decision
  (`docs/ROADMAP.md`, locked decisions) that makes the cohort stage cheap and
  CRAM-free. The call-time half (own candidates only) is cheap but does not answer
  the cohort question, and A1 already serves own calls.

#### A3. Read and fragment coordinates, compactly

- **Stored**: per contig, every counted read as (start delta, 150 - aligned span),
  and every pair as (start delta, template length), sorted.
- **Size** [measured, synthetic]: reads 391-456 MB (start delta as uint8 with
  escape or uint16, span offset uint8; entropy bound 333 MB); pairs 542-609 MB
  (entropy bound 471 MB); together ~1 GB per genome, ~10x today's store. Lossy
  variants stay large: a read-start histogram at 8 bp resolution alone is
  115-132 MB and has no ends.
- **Accuracy**: as exact counting, plus what a track cannot do: a size-aware
  pair class per site (a pair is alt when its template is closer to mu + D than to
  mu), and deduplication of reads and pairs. In the simulation this pair rule did
  not beat A1 by much (0.990-0.997 against 0.963-1.000, hard), because the read channel
  already carries the small events.
- **Cost in the cohort genotyper**: per site, two binary searches and a scan of
  ~200-400 records; but the arrays of a contig must be loaded (chr1 ~8 % of the
  reads, ~50 M reads, ~0.5 GB as int arrays [estimate]) and each genotyping job
  reads ~1 GB of store instead of ~0.1 GB: ~2.7 TB per round for 2,670 genomes
  [computed].
- **Verdict**: rejected on size. It would be the choice if the store were to become
  a general read index (e.g. for later local assembly), which is not planned.

#### Other options considered and not retained

- **Exact per-bp tracks only near this genome's own junction evidence** (clip
  pileups, CIGAR deletions), a coarse track elsewhere: smaller than stride 32 only if
  the number of pileups is small; it is not (random clips alone make several
  hundred thousand pileups of >= 2 clips per genome [estimate], and junction-dense
  genomes have millions). Kept as a fallback if real-genome sizes of A1 disappoint.
- **Deriving reference pairs from the existing `ins/` track** (fragment midpoints
  per 100 bp): it holds no template-length distribution, and includes the
  stretched-but-proper pairs of small deletions; not usable as a denominator.

### 2.3 How A1 enters the genotype model

For a site of type T, dosage d of the alt allele (0, 1, 2; 0, 1 on haploid
contigs), the junction term becomes, per channel c in {reads, pairs}:

```
log L_c(d) = log BetaBinomial(a_c | a_c + r_c, alpha = kappa * p_c(d), beta = kappa * (1 - p_c(d)))
```

- `a_reads = sr + cig` (as counted today), `r_reads` = interpolated `ref/span` at
  both breakpoints (after refinement), summed;
- `a_pairs = pe`, `r_pairs` = interpolated `ref/gap` at both breakpoints; the pair
  channel only for events >= 5 sigma of the insert;
- `p_c(d)` by event type, with `rho_c = e_alt / e_ref` the ratio of per-haplotype
  efficiencies of the channel (calibrated per size class) and a small `eps`:
  - DEL and INV (both breakpoints are absent from the alt haplotype):
    `p(0) = eps`, `p(d) = d rho / (d rho + (2 - d))`, `p(2) = 1 - eps`;
  - tandem DUP: a duplicated haplotype keeps both reference junctions and adds
    the new one, so the reference reads never vanish:
    `p(d) = d rho / (d rho + 2)` (`p(2) = rho / (rho + 1)`, not 1 - eps);
  - haploid contigs: `p(1) = 1 - eps` for DEL/INV.
- In the simulation `p_reads(1)` came out 0.32-0.44 and `p_pairs(1)` 0.30-0.50
  (ideal), 0.25-0.33 and 0.23-0.40 (hard), not 0.5: the alt read channel requires a
  15 bp clip on one side only, the reference one a 20 bp anchor on both
  [measured, simulation]. Hence the calibration.
- The total per genotype stays `RD + BAF + junction`, the RD and BAF terms
  unchanged; RQ (flat prior) and the `gt_alt` logic unchanged. A site without
  reference counts (0.7 store, contig without junction evidence, imprecise site
  without own pileup) keeps the negative-binomial term, recalibrated as in A0.
- The own-call genotyper in `call` and the filter get the same counts; reference
  counts and the allele balance become filter features, which needs a retrained
  model (method freeze: 3.0).

---

## 3. Problem B: mappability-aware depth

### 3.1 Why

Depth is counted at MAPQ >= 1 on the CRAM path and comes from a MAPQ >= 40 bedgraph
on the fast path [code]. In segmental duplications most reads have low MAPQ, so the
bins are masked or noisy, and the hard filter `LowMap` (segdup overlap > threshold,
no split read, no CIGAR support) catches what is left
(`filter/hard_filters.py`) [code]. The IGV-curated recall analysis of v2.6.0 lists
13 duplications missed in segmental duplications in normal genomes, mostly
recurrent polymorphic loci (`docs/ROADMAP.md`) [code]. ClinSV builds q0 and q20
coverage tracks (its `bigwig` step lists `q0`, `q20` and `mq` jobs) [checked: ClinSV
README] and reads depth against a population profile.

With MAPQ 0 reads kept, the aligner places a multi-mapping read at random among
its equally good copies, so the all-MAPQ depth of each copy of an n-copy paralog
group tends to the group's total copy number over 2n: an event in one copy shows,
diluted, in every copy. That is a paralog-aggregate copy number, not a
copy-specific one, and is what such calls should report.

### 3.2 What is stored (per genome)

- `<contig>/depth_allmq` float32 `[n_bins]`, the same bins and units as
  `depth_raw`:
  - CRAM path: read starts of primary, non-duplicate, non-secondary, non-QC-fail,
    non-supplementary reads at **every** MAPQ, counted by the scan in a second
    buffer beside the MAPQ >= 1 one (the only difference is the MAPQ 0 reads);
  - fast path: the median per 1 kb bin of a second mosdepth run at `-Q 0` (3.4);
    when that bedgraph is absent, the scan counts all-MAPQ read starts per 1 kb bin
    instead (the scan runs on the fast path anyway for the junctions);
  - attrs `depth_allmq_source` (`cram`, `bedgraph:<file name>`, `scan-fallback`)
    and `depth_allmq_min_mapq = 0`.
- Raw only. GC correction at use time needs the GC model: store it as attrs
  (`gc_edges`, `gc_median_by_stratum`, `gc_global_median`, a few hundred numbers),
  so that any stage can apply `GCModel.correction` to either track. A PoN-normalised
  all-MAPQ track would need its own panel statistics (decision D-B4); `depth_gc`
  of PoN 0.3 is the model for keeping a pre-PoN copy.
- Size [measured, synthetic]: fast path 1 kb float32 ~4 MB (mosdepth medians are
  integer- or half-integer-valued and compress at least as well); CRAM path 100 bp
  float32 ~25 MB (~22 MB as uint16 counts). Storing only the MAPQ 0 remainder
  instead (mostly zeros) would be much smaller on the CRAM path [estimate, not
  measured], at the cost of two arrays to add at every use (D-B2).

### 3.3 Mappability per bin: a reference resource, not a store array

Mappability is a property of the reference, identical for every genome: it belongs
with the GC and N-fraction tracks that `reference.build_tracks` caches in the
`--resources` directory [code], keyed by FASTA, bin size and the mappability
file's checksum. Two values per bin: the mean single-k-mer mappability (1 / number
of occurrences within E errors) and the fraction of positions uniquely mappable.
Size: 3.1 M bins x 2 x 4 bytes at 1 kb, 31 M bins at 100 bp, once per installation
[computed].

Sources for GRCh38 [checked]:

| source | what | licence | fit |
|---|---|---|---|
| **GenMap** (Pockrandt 2020), computed by us | any k, E errors, on any FASTA; bedGraph output | tool BSD-3-Clause (`LICENSE.rst`); output is our own derived data | computed on the **exact** SVengers FASTA (GIAB v3 analysis set with the GRC false duplications masked, so the remaining copy is unique there); index needs ~10n RAM for FASTA > 2 GB per its README, ~31 GB for 3.1 Gb [computed]; run time not measured |
| Umap k100 (Karimzadeh 2018, Hoffman lab) | single-read and multi-read mappability, k 24/36/50/100, hg38; `k100.Umap.MultiTrackMappability.bw` on UCSC (865 MB), `k100.umap.bedgraph.gz` on bismap.hoffmanlab.org (753 MB) | software GPLv3 (`pyproject.toml`); no data licence stated on the download page, citation requested | UCSC hg38, not the masked analysis set; unlocalized/unplaced contigs excluded |
| GIAB genome stratifications v3.5, `GRCh38@all/Mappability/` | `GRCh38_lowmappabilityall.bed.gz` (4.3 MB), `GRCh38_nonunique_l100_m2_e1.bed.gz` (4.3 MB), `GRCh38_nonunique_l250_m0_e0.bed.gz` (1.1 MB): binary regions from GEM (l100 m2 e1: regions below 90 % mappability, merged within 100 bp) | NIST data, described by GIAB/NIST as public domain; the folder README states no licence (top-level README not checked) | binary, not a fraction; reference FASTA not named in the README |

Recommended: GenMap k = 100, E = 2 on the exact FASTA, as a recipe in
`workflows/build_grch38_resources.sh` with its md5, cross-checked against the GIAB
`lowmappabilityall` regions. This avoids a fourth third-party track with unclear
terms (the ClinSV tracks already cannot be redistributed, `docs/RESOURCES.md`).
Whether k should be 150 to match the reads is open (D-B1).

```bash
genmap index -F GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta -I genmap_idx
genmap map -K 100 -E 2 -T 16 -I genmap_idx -O genmap_k100_e2 -bg
```

### 3.4 Fast path: what ghfc-ngs must produce

Today (`modules/alignment/mosdepth.nf`, read-only check of
github.com/bourgeron-lab/ghfc-ngs) [checked]:

```bash
mosdepth -t ${task.cpus} -b ${bin} -n -f ${ref} -x -Q 40 -m ${barcode}.by${bin} ${cram}
mv ${barcode}.by${bin}.regions.bed.gz ${barcode}.by${bin}.bedgraph.gz
```

published to `samples/{S1}/{S2}/<ID>/sequences/<ID>.by1000.bedgraph.gz` and indexed
by `TABIX_INDEX`; `svengers manifest discover` finds it by that name [code].

Proposed second run, same options but the MAPQ threshold:

```bash
mosdepth -t ${task.cpus} -b ${bin} -n -f ${ref} -x -Q 0 -m ${barcode}.by${bin}.q0 ${cram}
mv ${barcode}.by${bin}.q0.regions.bed.gz ${barcode}.by${bin}.q0.bedgraph.gz
```

- Output: `<ID>.by1000.q0.bedgraph.gz` (+ `.tbi`) beside the current file.
- `-Q 0` is mosdepth's default ("reads with a quality less than this value are
  ignored", so MAPQ 0 reads are kept); written explicitly. The flag filter stays
  mosdepth's default `-F 1796` (unmapped, secondary, QC-fail, duplicate) on both
  runs, so both tracks count the same records but MAPQ; `-x` (fast mode, no
  CIGAR, no mate-overlap correction) and `-m` (median) as today [checked: mosdepth
  README].
- `CNV_COVERAGE_SAMPLE` (`cov_b<bin>q<mapq>` bigWig, MAPQ >= 1 by default, mean,
  normalised and rounded) is not a substitute: different statistic, bin and units.

Changes in ghfc-ngs:

1. `modules/alignment/mosdepth.nf`: a second process (or a second command in the
   same task) producing `${barcode}.by${bin}.q0.bedgraph.gz`; a separate process
   is better, so that the existing ~2,700 genomes can be backfilled without
   recomputing their MAPQ 40 bedgraph.
2. `workflows/alignment.nf`: run it on `all_crams` and on the backfill channel,
   index it with `TABIX_INDEX`, emit it.
3. `main.nf` planning (the CRAM/bedgraph check around the `need_bedgraph` bucket):
   a `has_bedgraph_q0` test on `${barcode}.by${bin}.q0.bedgraph.gz` and its `.tbi`,
   and a bucket for CRAMs that only need the q0 run.
4. `documentation/params.md` (alignment outputs; possibly a boolean parameter to
   switch the q0 track off), and the stub tests' expected task lists
   (`tests/stub/expected/*.tasks.txt`).
5. Check any consumer that globs `*.by1000*.bedgraph.gz`; the publish pattern
   `*.bedgraph.gz` already matches the new file.

Compute: one more mosdepth pass over each CRAM (the same order as the existing
`MOSDEPTH` task; not measured here).

Changes in SVengers: manifest column `depth_bedgraph_q0` discovered as
`<ID>.by1000.q0.bedgraph.gz`; `svengers call --depth-bedgraph-q0`; the Nextflow
`svengers_call` module passes it; `run_call` reads it with
`read_depth_bedgraph` and writes `depth_allmq`.

### 3.5 How calling would use them (later method work, not this schema)

1. **Where the primary depth fails**: bins with a low unique fraction, or whose
   MAPQ-filtered depth is depleted against the all-MAPQ depth, are today masked or
   noisy. There the HMM reads the all-MAPQ ratio (normalised by a panel of all-MAPQ
   tracks), not the primary one.
2. **Paralog-aggregate copy number**: paralog groups from the segmental-duplication
   table (`segdup_bed`, UCSC genomicSuperDups pairs) [code]; a gain or loss in a
   group is reported once per group with the aggregate copy number and the copies
   (e.g. `INFO/PARALOG_CN`, `INFO/PARALOG_COPIES`), and a flag (`ParalogAggregate`)
   rather than rejected by `LowMap`. Which copy carries it is not claimed unless
   split reads or BAF say so.
3. **Filter features**: MAPQ 0 fraction and mappability of the event, beside
   `segdup_ovl` (retraining).
4. Evaluation: the 13 curated duplications missed in segmental duplications, the
   HG002 segdup stratum, and ClinSV on the same genomes.

---

## 4. Interactions

### 4.1 With the schema-0.8 additions (strand bits, one-end-anchored pairs, CIGAR insertions with sequences, mate MAPQ, SA partners, completion marker)

- **One re-scan**: 0.8 already needs every CRAM scanned again; A1 and the CRAM-path
  `depth_allmq` add a few appends per read to that same scan. Landing them in 0.8,
  or in a 0.9 that reuses the re-scan, avoids a second pass over ~2,700 CRAMs (D-A5).
- **Strand bits per pair**: `ref/gap` counts FR pairs only, the orientation the
  strand bits record; no conflict. Strand bits do not change which pairs are
  reference.
- **One-end-anchored pairs**: neither reference nor alt for a deletion; excluded
  from `ref/gap` (mate unmapped). For future insertion genotyping they are alt
  evidence, and `ref/span` is their denominator.
- **CIGAR insertions with sequences** (`cig_ins/`): split read blocks at recorded
  insertions and leave those reads out of `ref/span`, so that the track is also the
  reference denominator of insertion sites later.
- **Mate MAPQ**: lets `ref/gap` require both mates MAPQ >= 10, like a discordant
  pair would. Without it, only the leftmost read's MAPQ is known. Decoding the `MQ`
  tag means adding aux tags to the CRAM `required_fields` (today aux tags are not
  decoded) [code]: the cost is 0.8's, A1 only reuses it, and reads the mate CIGAR
  (`MC`) from the same decoded tags to leave out pairs with a clipped mate.
- **SA partners**: the primary of a split read is already clipped (and left out of
  `ref/span`); supplementary records stay uncounted. SA partner positions are a
  third source for moving a site's breakpoint to this genome's own junction
  (2.2, A1).
- **Completion marker**: the marker must be written after the new arrays; readers
  detect reference tracks from attrs (`ref_span_stride` present), not from array
  existence, so that a partly written store is never read as "no reference reads".
- **`--evidence-store` re-call**: `contig_evidence` / `write_contig_evidence` must
  copy `ref/` and `depth_allmq` with the junction evidence.
- **PoN 0.3** (`depth_gc`, SVD fit): an all-MAPQ panel is a second set of panel
  statistics. Decided (D-B4): its own statistics in the next panel version; PoN 0.3
  (merged) does not carry it.

### 4.2 With a compiled scan (Cython or Rust)

- Per counted read: two grid indices `ceil((start + k) / s)` and
  `floor((end - 1 - k) / s) + 1` into a difference array; per leftmost concordant
  pair: the same on the gap; per read a second depth increment. All O(1), no
  allocation: they port as they are, and cost nothing measurable in compiled code
  [estimate].
- The semantics must be written down once (anchor, MAPQ, flags, block splitting,
  0-based grid at multiples of the stride, half-open aligned ends, saturation at
  255, which recorded features exclude a read, and the `MC` / aligned-span test
  that excludes a pair) and tested bit for bit: a
  brute-force pysam reference implementation on the golden simulation
  (`tests/golden_sim.py`) gives the expected arrays for both the Python and the
  compiled scan.
- The exclusion of reads with a recorded feature couples the tracks to the
  clip/deletion recording rules: a compiled scan must apply exactly the same
  rules (clip length, mean clip quality, deletion run merging), which the
  existing golden test already pins for `sr/` and `cig/`.

---

## 5. Decisions

Open on 2026-12-02, settled the same day in the review of PR #11: the developers
chose D-A1 (a), D-A9 uint8 and D-B4 (a), kept 100 bp for D-A2, and took the
recommended default (in bold) for every other decision. Each item ends with its
**Decision**.

Problem A

- **D-A1. Stride of `ref/span`?** (a) 25 bp, ~63 MB, near-exact; (b) **32 bp,
  ~50 MB**, 0.96-1.00 accuracy in the hard simulation; (c) 50 bp, ~34 MB, 0.93-0.96
  under 1 kb. Measure on two real genomes before fixing it.
  **Decision: (a) 25 bp.** The 13 MB per genome over 32 bp buys the best sampled
  accuracy (0.98-0.99 below 1 kb in the hard simulation). Step 2 of section 6 still
  measures the size on real genomes.
- **D-A2. Stride of `ref/gap`, or no pair track at all?** (a) **100 bp, ~15 MB**;
  (b) 50 bp, ~31 MB; (c) none: reads only (pairs only inform events >= ~400 bp,
  where depth already helps).
  **Decision: (a) 100 bp.** Nothing measures 50 bp as better. The simulation
  measured the stride of the read track only. The pair channel serves events of
  400 bp and more, where the read track at 25 bp and depth already give 0.99-1.00.
  In a carrier, the gap count of the alt haplotype vanishes for about a read length
  (~150 bp) on each side of a breakpoint, so grid points at most 100 bp away mostly
  stay in that flat stretch. The concordant pairs whose mate is clipped at the
  junction, which would reach to ~20 bp of the breakpoint at any stride, are left
  out of `ref/gap` (A1). 50 bp would double the array (+16 MB per genome, ~43 GB
  over 2,670 genomes). To revisit if step 2 or the calibration (step 9) shows the pair
  channel limited by sampling.
- **D-A3. Anchor k?** 15 / **20** / 25 bp (larger is safer against microhomology and
  aligner extension, smaller keeps more reads).
  **Decision: 20 bp.**
- **D-A4. MAPQ of the reference reads?** (a) **10, as the alt evidence**; (b) 20; (c)
  1. Alt and ref must share it, or the ratio is biased in low-MAPQ regions.
  **Decision: (a) 10.**
- **D-A5. Schema version?** (a) **fold into 0.8** (one re-scan, one migration);
  (b) 0.9 after 0.8, reusing the same re-scan if both land before the re-calls;
  (c) 0.9 with its own re-scan later.
  **Decision: (a) fold into 0.8.**
- **D-A6. Sites whose breakpoint is not known to ~20 bp?** (a) **move it to the
  genome's own pileup (clips, CIGAR deletions, SA partners), else use the site
  coordinate if PRECISE, else no reference channel**; (b) always use the site
  coordinate; (c) take the minimum of the track over +-delta.
  **Decision: (a) own pileup, else the PRECISE site coordinate, else no
  reference channel.**
- **D-A7. Calibration of `rho_c`, `eps`, `kappa`?** (a) theory from read length,
  insert model and thresholds; (b) **HG002 truth per size class, checked on the
  cohort's trios (transmission, Mendelian violations)**; (c) refit per cohort from
  confident own calls.
  **Decision: (b) HG002 truth per size class, checked on the trios.**
- **D-A8. Ship A0 (recalibrated negative binomial) first, on 0.7 stores?** (a) yes,
  as a 3.0 change and the fallback of A1; (b) only as the fallback.
  **Decision: (a) yes, ship A0 first.**
- **D-A9. uint8 saturating at 255, or uint16?** uint8 (saturates only in regions
  masked anyway) / uint16 (~+15-30 % size [estimate]).
  **Decision: uint8, saturating at 255.** At 30x a 25 bp grid point counts ~22
  reads [computed: 30 x (150 - 40) / 150]; 255 is reached only in high-copy repeats.

Problem B

- **D-B1. Mappability source and k?** (a) **GenMap on the exact FASTA, k 100, E 2**;
  (b) GenMap k 150, E 2 (read length); (c) Umap k100 multi-read; (d) GIAB
  low-mappability BEDs only.
  **Decision: (a) GenMap, k 100, E 2.**
- **D-B2. Store the all-MAPQ track or only the MAPQ 0 remainder?** (a) **the
  all-MAPQ track** (same units as `depth_raw`, simplest to use); (b) the remainder
  (smaller on the CRAM path, two arrays at every use).
  **Decision: (a) the all-MAPQ track.**
- **D-B3. Fast path source?** (a) **mosdepth `-Q 0` bedgraph from ghfc-ngs, scan
  count as fallback**; (b) scan count only (no ghfc-ngs change, no backfill pass,
  but read-start counts beside a median-coverage primary track); (c) bedgraph only
  (stores without it lack the track).
  **Decision: (a) mosdepth `-Q 0` bedgraph, scan count as fallback.**
- **D-B4. Normalisation of the all-MAPQ track?** (a) its own panel statistics in the
  next PoN version; (b) ratio to the primary track's panel; (c) none until the
  calling work starts.
  **Decision: (a) its own panel statistics, in the next PoN version after 0.3.**
- **D-B5. Reporting of paralog-aggregate events?** (a) **a flag and aggregate CN,
  not PASS until evaluated**; (b) a separate call class in their own VCF section;
  (c) annotations on existing `LowMap` calls only.
  **Decision: (a) a flag and aggregate CN, not PASS until evaluated.**
- **D-B6. ghfc-ngs: separate process or second command in `MOSDEPTH`?** (a)
  **separate process** (backfill without recomputing MAPQ 40); (b) same task (one
  CRAM staging).
  **Decision: (a) separate process.**

---

## 6. Implementation plan

Developer days are estimates; compute (re-scans, backfill) is separate.

| # | Step | Depends on | Effort |
|---|---|---|---|
| 1 | Specification of `ref/span`, `ref/gap`, `depth_allmq` (this document, decisions D-A1-A5, D-A9, D-B2, as settled in section 5) and a brute-force pysam reference implementation for tests | decisions | 1 d |
| 2 | Measure A1 and B sizes on two real 30x CRAMs (one ordinary, one junction-dense) with a throwaway scan: checks the sizes of the 25 bp / 100 bp choices of D-A1/D-A2 | 1 | 1 d + one scan each |
| 3 | Scan: the two grid buffers, the feature exclusion, the all-MAPQ depth buffer (CRAM path and fast-path fallback); writer/reader, attrs, schema bump, completion marker, `--evidence-store` copy | 1, 0.8 branch | 3-4 d |
| 4 | Tests: arrays equal to the reference implementation on golden-simulation BAM/CRAM; golden outputs regenerated (store listing changes, calls unchanged) | 3 | 1-2 d |
| 5 | Fast path: `--depth-bedgraph-q0`, manifest column, Nextflow module | 3 | 1 d |
| 6 | ghfc-ngs: q0 mosdepth process, plan bucket, tabix, docs, stub tests; backfill run | 5 (naming) | 2-3 d + one mosdepth pass per genome |
| 7 | Mappability resource: GenMap recipe in `build_grch38_resources.sh`, md5, per-bin cache in `build_tracks` | D-B1 | 2 d + GenMap run (~31 GB RAM) |
| 8 | Genotyper: beta-binomial junction term per channel and type, breakpoint refinement, fallback to recalibrated NB (A0), same counts in `call` | 3 | 3-4 d |
| 9 | Calibration of `rho`, `eps`, `kappa` per size class (HG002, trios) | 8 | 3-5 d |
| 10 | Re-call of every genome (the 0.8 re-scan), filter retraining with reference features, full protocol (HG002 both paths, IGV-curated recall, cohort gate) | 3-9 | 1-2 weeks elapsed |
| 11 | Mappability-aware calling: all-MAPQ panel, paralog-aggregate CN, flags, features, evaluation against the curated segdup misses and ClinSV | 3, 5-7, D-B4/B5 | 2-4 weeks (research) |

Store work (1-7): ~2-2.5 developer weeks. Genotype model (8-10): ~1.5 weeks plus
validation. Problem B calling (11): a separate project after the store lands.

---

## 7. As implemented

The definitions are written once in `tests/ref_tracks_bruteforce.py` (a slow pysam
reference) and in `svengers.extract.scan._scan_records_py`; the README (evidence store)
restates them. Points the sections above left open:

- **Recorded feature** = a row the same scan writes to `sr/` (clip quality tested),
  `cig/` (merged D run, CIGARs of 3+ operations only, as `cig/`) or `cig_ins/` (I ≥
  `min_cigar_ins`, 3+ operations). A read whose clip fails the quality test is counted.
- **Blocks** run from an aligned base (M, =, X) to an aligned base: a D or N shorter than
  `min_cigar_sv` (single operation, no merging) or an I shorter than `min_cigar_ins` stays
  inside the block, a longer one ends it; leading or trailing D/N are not part of a block.
  Splitting matters only for N operations and 2-operation CIGARs (`50M50D`), since the
  other reads with a long D or I are left out.
- **Grid**: g = stride × j from 0, j < ⌈L / stride⌉; a block [s, e) counts at g when
  s ≤ g − k and g + k ≤ e − 1 (2k + 1 aligned bases centred on g); g = 0 is never
  covered. Reads beyond the contig end count up to the last grid point.
- **ref/gap**: the pair is counted from its leftmost read when that read is a counted
  read (same filters, no recorded feature), forward with a reverse mate, mate on the same
  contig at a position ≥ its own (FR only: FF, RR and RF pairs are not reference pairs);
  |TLEN − μ| ≤ `ref_gap_z` σ with the TLEN of the read (no proper-pair flag required);
  gap = [position + reference length of its CIGAR, mate position).
- **Mate MAPQ**: tested only with the `mc` rule (it reads the `MQ` tag, 255 when absent);
  with the default `span` rule no tag is decoded and only the leftmost read's MAPQ is
  known.
- **Span rule** off-by-one: the mate counts as clipped when `pos + TLEN − mate_pos ≤
  read_length − min_clip_len` (≤, not <: a clip of exactly `min_clip_len` bases is one
  `sr/` records). `read_length` is the insert model's median read length (float).
- **MC rule**: the tag must be of type Z and a CIGAR string (1-9 digit lengths, operations
  among MIDNSHP=X); `*`, other types or malformed strings fall back to the span rule. A
  mate is featured by the rules of `sr/` without the quality test, `cig/` and `cig_ins/`.
- **depth_allmq fallback** (fast path, no `-Q 0` bedgraph): read starts at every MAPQ per
  `fast_bin_size` bin, stored as counted (`depth_allmq_source = "scan-fallback"`), not
  converted to coverage: the counts are exact, the CRAM path stores read starts too, and a
  coverage conversion (× read length / bin) would still not be a median. The source
  attribute says which units a store holds.
- Names: the option is `call --depth-allmq-bedgraph` and the manifest column
  `depth_allmq_bedgraph` (3.4 called them `--depth-bedgraph-q0`, `depth_bedgraph_q0`); the
  file discovered is `<ID>.by1000.q0.bedgraph.gz` as in 3.4. The option needs
  `--depth-bedgraph` (same bins); on the CRAM path the scan counts `depth_allmq`.
- A re-call (`--evidence-store`) copies `ref/` and the `ref_*` attributes; it copies
  `depth_allmq` when the bins match, sums read-start counts into the new bins when the new
  bin is a multiple (a CRAM-path store re-called on the fast path), and drops it otherwise
  (medians do not add up).

## Appendix A. Size measurements

Synthetic 10 Mb region at 30x: 1,000,000 pairs, 150 bp reads, template length
N(450, 80) clipped to 300-1,500, uniform sorted starts. In the first series (per-read
encodings, per-bp tracks, tracks every 10-100 bp, histograms) 6 % of reads have an
aligned span shortened by 1-99 bp (clips, trimming); the `ref/span` / `ref/gap` stride
series and the context rows use full-length reads, and count all reads (leaving out
the 1-3 % with a recorded clip or deletion [estimate] changes the size little).
Arrays written with `zarr.create_array` (zarr 3.1.6, default codec, chunks of
2^20), sizes summed over chunk files, scaled by 2.9 Gb / 10 Mb. Mean reference
span count at k = 20: 21.6; mean gap-spanning pairs: 15.0.

| encoding | MB / genome (default codec) |
|---|---|
| reads: start uint32 + span uint8 | 1,571 |
| reads: start delta uint16 + (150 - span) uint8 | 456 |
| reads: start delta uint8 with escape + (150 - span) uint8 | 391 |
| pairs: start delta uint16 + template length uint16 | 609 |
| per-bp read span track uint8 | 805 |
| per-bp read span + gap tracks uint8 | 1,406 |
| read span + gap tracks every 10 / 25 / 50 / 100 bp | 270 / 121 / 65 / 31 |
| `ref/span` every 16 / 20 / 25 / 32 / 50 bp | 96 / 78 / 63 / 50 / 34 |
| `ref/gap` every 50 / 100 bp | 31 / 15 |
| read-start histogram 1 / 8 / 32 bp | 517 / 132 / 44 |
| context: `ins/sum` float32 + `ins/n` uint32 (100 bp) | 62 + 24 |
| context: `depth_raw` float32 100 bp (CRAM path) / 1 kb (fast path) | 25 / 4 |

The context rows suggest that the existing `ins/` track is a large part of today's
store; storing its sums as integers might offset part of A1 (not measured).

## Appendix B. Genotyping simulation

Geometric read model, no sequences: per site, both haplotypes over the deletion
+-2.5 kb at 15x each (150 bp reads, template N(450, 80)); a deletion of 60, 150, 300,
1,000 or 5,000 bp on 0, 1 or 2 haplotypes; 200 sites per size and genotype, half for
fitting (efficiency, `p_c(1)`) and half for testing. A read crossing the junction gets
an M-D-M CIGAR when the deletion is <= 100 bp and both parts are >= 10 bp, otherwise
its longer part is aligned and the rest soft-clipped, the aligned part running past
the junction by the site's microhomology (0-5 bp) plus chance matches (geometric).
Each site has a coverage factor (lognormal, sd 0.2). "Hard" adds a per-site
retention of the alt evidence U(0.3, 1) (junctions in repeats) and coverage sd 0.35.
All reads MAPQ 60, no sequencing errors, no reference bias: real accuracy will be
lower for every model; the comparison between models is the point.

Alt counts as `cohort/genotyper.py`; reference counts as in A1 (anchor 20 bp,
gap of concordant pairs within 3 sigma). Models: the current negative binomial
(efficiency 0.12, overdispersion 0.75, mismap 0.005 x 30), the same recalibrated per
size class, and the beta-binomial of 2.3 (`eps` 0.01, `kappa` 40, pair channel from
5 sigma), with exact counts, shifted breakpoints, and sampled tracks (random grid
phase). Genotype accuracy, flat prior, junction terms only (no depth, no BAF), test
half:

| model | ideal 60 / 150 / 300 / 1k / 5k bp | hard 60 / 150 / 300 / 1k / 5k bp |
|---|---|---|
| NB, current constant | 0.67 / 0.68 / 0.71 / 0.63 / 0.69 | 0.69 / 0.70 / 0.69 / 0.68 / 0.70 |
| NB, recalibrated (A0) | 0.91 / 0.92 / 0.93 / 0.93 / 0.95 | 0.82 / 0.82 / 0.85 / 0.82 / 0.86 |
| BB, exact reference counts | 1.00 / 1.00 / 1.00 / 1.00 / 1.00 | 0.99 / 0.99 / 0.98 / 1.00 / 1.00 |
| BB, breakpoint 30 bp off | 0.65 / 0.64 / 0.63 / 0.95 / 0.92 | 0.65 / 0.63 / 0.66 / 0.78 / 0.82 |
| BB, 30 bp off, moved to own pileup | 1.00 / 1.00 / 1.00 / 1.00 / 1.00 | 0.99 / 0.99 / 0.98 / 1.00 / 1.00 |
| BB, per-fragment pair classes (A3) | 1.00 / 1.00 / 1.00 / 1.00 / 1.00 | 0.99 / 0.99 / 0.99 / 0.99 / 1.00 |
| BB, A1 tracks, stride 32 (featured reads left out) | 1.00 / 1.00 / 1.00 / 1.00 / 1.00 | 0.97 / 0.98 / 0.96 / 1.00 / 1.00 |

Confusion of the current negative binomial at 1 kb (true -> predicted 0/0, 0/1, 1/1),
ideal: 0/0 [92, 1, 0], 0/1 [0, 0, 112], 1/1 [0, 0, 97]: every heterozygous carrier
comes out 1/1 on the junction term. With A1 at stride 32: [93, 0, 0], [0, 112, 0],
[0, 0, 97].

The scripts (`compress.py`, `compress2.py`, `refsim.py`) were run in a scratch folder
with the repository's environment (numpy 2.4.6, zarr 3.1.6, scipy) and are not
committed; the parameters above are sufficient to rebuild them.
