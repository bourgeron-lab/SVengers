# Wave basis: validation (2026-12-10)

`svengers pon wave` adds to a panel of normals the megabase-scale depth patterns its
genomes share; a call fits a genome's coefficients on them and divides the fitted wave
out before the panel's per-bin normalisation (`src/svengers/cohort/wave.py`, README
*Wave correction*). This page records what was measured on GHFC genomes.

## Where waves come from

Measured on 3,768 GHFC genomes scored by the independent wave detector:

| source | genomes concerned | what removes it |
|---|---|---|
| PCR libraries, HiSeq 2000 (old genomes) | 60 % wavy | the 1 kb GC correction |
| HiSeq X library batches (flowcell explains 54 % of the score) | 9 % wavy | wave basis (pattern follows 100 kb GC, r = 0.82) |
| cell-line DNA (EBV > 1 copy per cell) | 45 % wavy | wave basis (pattern follows replication timing, R² 63-73 %) |
| NovaSeq outliers, some with low mitochondrial content | 0.8 % wavy | wave basis |

## The basis

371 genomes of dataset_paper (store 0.8, frozen base 62f0a7a): the 299 founders of the
depth panel, 32 genomes still wavy after that panel (score >= 0.128) and 40
intermediate ones. 100 kb bins, 20 components kept, 25,912 autosomal bins fitted and
455 left out as common CNVs. The first three components explain 83 % of the variance,
ten explain 89.5 %. Built in two minutes on 16 CPUs.

## Depth: wave score before and after

Median wave score of the depth divided by the panel median (k = 0), then by the fitted
wave. Warning threshold of the score before any panel: 0.128.

| genomes | n | k = 0 | k = 5 | k = 10 | k = 20 |
|---|---|---|---|---|---|
| held out, wavy (>= 0.128 after the panel) | 31 | 0.161 | 0.034 | 0.026 | 0.024 |
| held out, 0.05-0.128 | 21 | 0.065 | 0.022 | 0.019 | 0.017 |
| new dataset_paper genomes, 0.05-0.128 | 93 | 0.082 | 0.024 | 0.019 | 0.017 |
| new dataset_paper genomes, < 0.03 | 1,900 | 0.015 | 0.014 | 0.014 | 0.014 |
| PMS (no PMS genome in the basis), 0.05-0.128 | 19 | 0.071 | 0.031 | 0.026 | 0.021 |
| PMS, < 0.03 | 249 | 0.018 | 0.015 | 0.015 | 0.014 |

"Held out" are the 97 genomes the method was developed on (not in the basis); "new"
are the 2,062 dataset_paper genomes that are in neither set, and PMS is another
cohort. Every genome at 0.128 or more after the panel is in the basis or held out, so
the strongest waves are only tested on the held-out set.

- **Component count.** Most of the gain is in by 8-10 components on new genomes as on
  the held-out ones; 20 bring 0.002 more. `pon_wave_k = 10`.
- **chrX** (never fitted, corrected from the autosomal coefficients): 100 kb noise of
  the 0.05-0.128 genomes 0.060 -> 0.028, of the others 0.0245 -> 0.0235.
- **Limit.** One PMS genome goes from 0.135 to 0.096 only: its pattern is not shared.
  Adding 8 wavy PMS genomes to the basis did not help the 12 wavy ones left out
  (0.023 -> 0.026 at k = 10), so the basis stays at 371 genomes; a genome like this one
  is what the QC score after correction is for. Six of 2,960 genomes stay at 0.05 or
  more.

## CNVs keep their ratio

- **Injected heterozygous deletions** (100 kb, 5 Mb, 20 Mb; chr2 and chr21; 2,352 new
  genomes, k = 10): recovered ratio between 0.4988 and 0.5017 for a true 0.5000.
- **Real calls** (prototype of the same method, 97 held-out genomes): none of 238
  PASS calls of 100 kb or more flattened in non-wavy genomes, common polymorphisms
  included. A per-contig SVD at 1 kb (`pon build --denoise-k 20`) flattened 39 % of
  the common ones.
- **Unit tests** (`tests/test_wave_basis.py`): private and common CNVs, chrX, a
  trisomy, on synthetic stores.

## Calls: 60 trios re-called from their stores

176 genomes of the validation set (15 trios with a wavy child, 15 intermediate, 30
normal), `call --evidence-store` then `filter` (model v15), with `pon_wave_k = 0` and
`= 10`. With 0 the calls are those of the frozen base, record for record.

Autosomal depth-only calls per genome, any filter status, by wave score after the panel
alone:

| | < 0.03 (139 genomes) | | >= 0.08 (16 genomes) | |
|---|---|---|---|---|
| | without | with | without | with |
| DEL 10-100 kb | 64.1 | 62.4 | 100.9 | 55.2 |
| DUP 10-100 kb | 21.2 | 21.1 | 77.4 | 53.4 |
| DEL 0.1-1 Mb | 18.7 | 18.8 | 19.3 | 16.9 |

PASS calls per child:

| | normal (30) | | wavy (15) | |
|---|---|---|---|---|
| | without | with | without | with |
| DEL + DUP >= 10 kb absent from both parents | 1.3 | 1.4 | 1.6 | 1.2 |
| DEL 10-100 kb found in a parent | 41.1 | 41.1 | 40.5 | 40.8 |
| DUP 10 kb-1 Mb found in a parent | 9.8 | 9.8 | 5.7 | 6.3 |
| DEL < 1 kb found in a parent | 2,880 | 2,879 | 2,709 | 2,717 |

- The correction removes about half of the depth-only candidates of wavy genomes; most
  of them were already rejected by the filter, so the PASS sets move little.
- Calls shared with a parent are kept, and a few duplications are gained.
- Run time is unchanged (about 10 minutes for call and filter): the hidden-split
  budget is spent on junction evidence, which the correction does not touch.
- Not measured here: cohort genotypes and trio metrics after merge (a full re-scan),
  and the wavy genomes that are in the basis (in-sample).

## QC after correction

A store called with a basis keeps `wave_score` (depth as sequenced: the filter's
features and rescue rules are trained on it) and records `wave_score_pon` and
`wave_by_contig_pon` (after correction). The report's and the mosaic caller's guards
read the latter for such stores, against `qc.WAVE_WARN_CORRECTED = 0.05`: provisional,
set on the distribution above (genomes without wave 0.014-0.016, corrected wavy ones
0.02-0.03), not on reviewed calls. Among the 60 re-called children the PASS calls
absent from both parents do not follow the remaining score (r = 0.17).

## Wave QC: what each genome's wave follows

`svengers wave-qc` on the 2,989 stores of dataset_paper and PMS (2,960 genomes; 11 min on
16 cores), with the 371-genome basis at k = 10 and GM12878 replication timing (ENCODE/UW
Repli-seq, lifted to GRCh38). `cause` (wave amplitude ≥ 0.03 log2, then the larger unique
share of GC or timing in a joint R² ≥ 0.25):

| cause | genomes | of which wavy (score > 0.128) |
|---|---:|---:|
| none | 2,712 | 277 |
| gc | 152 | 136 |
| replication_timing | 57 | 53 |
| replication_timing_reversed | 35 | 31 |
| unexplained | 33 | 32 |

The labels agree with what was measured independently of depth:

- Lymphoblastoid lines (EBV > 1 copy/cell, 31 genomes): 29 `replication_timing`, 2 `none`;
  their timing R² median is 0.67 against 0.06 for the rest. Proliferating cells carry more
  copies of early-replicating DNA.
- Genomes in the lowest 5 % of mitochondrial copies per cell: 18 of the 35
  `replication_timing_reversed` (late regions covered more).
- `gc`: HiSeq X flowcells (X1-X5, 134 of 152); NovaSeq V1 runs: 1 of 808.

100 kb noise (SD of the profile, CNV bins clipped) before → after the fitted wave, median:
labelled wavy genomes 0.071 → 0.021; wavy by score but `none` 0.025 → 0.019; not wavy
0.020 → 0.019; higher after in no genome. (A robust SD of the bulk, tried first, rose in
genomes without wave: their fit is led by the tails.)

The 277 genomes above the wave-score threshold but labelled `none` have little 100 kb
noise. The score is a spectral fraction, so
it can be high when the total noise is small. The amplitude is the measure to read for "how
wavy". After the panel, no genome has more 100 kb noise with the basis than without
(k = 8: 0 of 2,960 worse by > 5 %).

## Reproduce

Cluster scripts of the session (`build`, `score_k.py`, `recall.sh`, `compare.py`,
`count_raw.py`): `~/wave_causes/impl` on maestro. Basis:
`svengers pon wave <copy of dp_founders299.pon03.zarr> @panel.stores.txt --k 20`.
