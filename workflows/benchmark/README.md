# SVengers benchmark

One command runs SVengers from this checkout on the benchmark genomes, evaluates the calls
against the call sets of the other callers, and writes one summary directory per run (a
*tag*):

```bash
workflows/benchmark/bench.sh --config site.toml --tag v2.9-rc1 --dry-run   # print the jobs, submit nothing
workflows/benchmark/bench.sh --config site.toml --tag v2.9-rc1             # submit them (SLURM)
```

`site.toml` holds every site-specific path: copy `bench.example.toml` outside the repository
and fill it in. The scripts hold none.

**The other callers are never re-run.** Their calls (and, on the Platinum arm, their
Truvari outputs) are frozen inputs listed in the configuration. Only SVengers is run, so
two tags differ only by the SVengers code (and model) they ran.

## Arms

| arm | genomes | SVengers input | truth and protocol | what it measures |
|---|---|---|---|---|
| `platinum` | CEPH-1463 Platinum Pedigree: NA12878, NA12879, NA12881, NA12882 (Illumina 30x, DRAGEN alignments, GRCh38) | CRAM path (depth counted from the alignments, no PoN), model `v15` (these genomes never in training) | the merged Platinum truth set, per sample (`bcftools view -s S -c 1`); Truvari 4.2.2 `--typeignore --passonly --pctseq 0`, defaults otherwise (refdist 500, pctsize 0.7, 50 bp-50 kb); NA12878 within its HQ BED. The protocol of Genome Biology 2026 (doi:10.1186/s13059-026-04219-3) | precision / recall / F1 over all SV types against 15 callers; by type; by class (truth insertions classed by sequence into tandem duplications and insertions); duplications on the copy interval (DUP-only); inversions without Truvari's encoding traps (INV-only) |
| `hg002` | GIAB HG002 | both inputs: CRAM path, and the cohort fast path (1 kb depth bedgraph + panel of normals, junctions from the CRAM); a model never trained on HG002 | GIAB v5.0q, its tandem-duplication subset (`svengers bench dup-truth`), CMRG v1.00; `svengers bench compare` (DEL/DUP, Truvari of the environment, stratified by size, segdup, LCR) | the README benchmark table: precision / recall / F1 and F1 by size against Manta, DELLY, dysgu, ClinSV |
| `ghfc` | normal genomes of your own cohorts with CNVs curated by eye in IGV | the production path (cohort fast path), per-sample filtered VCF | curated events (all >= 10 kb): found by one PASS call of the same type at reciprocal overlap >= 0.5 (`ro50`), by PASS calls covering >= 50 % (`cov50`), or at any FILTER (`any`); Truvari is not used (its 50 kb limit would drop every event) | recall of depth-detectable CNVs; per-genome PASS volume >= 10 kb as a specificity proxy. The curated events were drawn from WisecondorX candidates, which favours WisecondorX |

An arm runs when its `[section]` is in the configuration (`--arms` picks a subset).

## What a run does

For each arm, as SLURM jobs chained by `afterok` dependencies:

1. **run** (array, one task per genome): `svengers call` then `svengers filter`, each under
   GNU `time -v`; the filtered VCF is re-headered from the reference `.fai`, sorted and
   indexed into `<arm>/calls/svengers_<tag>/`. SVengers runs from a snapshot of this
   checkout's `src/` taken at submission (`<tag>/src`, wrapper `<tag>/bin/svengers`), so
   later edits of the checkout do not reach running jobs.
2. **evaluation**: Platinum, the per-sample truth sets, then Truvari (array) on the tag's
   calls and on any frozen caller whose Truvari outputs are not given (`frozen_eval`);
   HG002, `svengers bench compare` on each truth set; GHFC, `eval_ghfc.py`.
3. **summary**: the tables, the resources and the figures below.

`--eval-only` skips step 1 and re-evaluates the calls already in the tag directory (with the
benchmark scripts of the current checkout; the SVengers snapshot of the tag is kept), or
existing calls given with `--import-calls` (`platinum=DIR` or `ghfc=DIR`, `DIR/<sample>.vcf.gz`
or a template with `{sample}`; `hg002_cram=VCF`, `hg002_cohort=VCF`). A tag directory is
never overwritten by a new run (`--force` to run into it anyway).

## Outputs

```
<output_root>/<tag>/
  summary/
    platinum/  overall.tsv          precision, recall, F1 per genome, mean +- SE (paper_* columns: the paper's figures)
               bins.tsv             NA12878 recall by length (50-100, 100-500, 500-1000, >=1000 bp) and type
               by_type.tsv          recall by truth type, precision by call type, pooled over the 4 genomes
               by_class.tsv         truth insertions classed tandem DUP / INS; recall by class, DUP precision
               by_class_bins.tsv    NA12878 recall by class x length
               dup_only.tsv         tandem duplications on the copy interval (recall tandem / VNTR, strict and loose precision)
               dup_only_bins.tsv    the same by length and subclass
               inv_only.tsv         inversions: test genomes (NA12879/81/82) and NA12878
               resources.tsv        per tool: jobs, median wall and CPU hours, peak RSS (sacct); frozen tools from frozen_resources
               resources_time.tsv   per genome and step (call, filter): wall, CPU, peak RSS (GNU time)
               figures/fig1_overall.png ... fig5_resources.png
    hg002/     <truth>.comparison.tsv, <truth>.comparison_f1_by_size.png, resources*.tsv
    ghfc/      recall.tsv, per_event.tsv, volume.tsv, resources*.tsv
  platinum/ hg002/ ghfc/   calls/, work/ (SVengers outputs, time logs), eval/ (Truvari), truth/
  jobs/*.sh  jobs.tsv  logs/   the generated job scripts (re-submittable as is), their SLURM ids and logs
  provenance.txt           commit, branch, uncommitted files, command line, date
  config.toml              the configuration used
  src/ bin/ bench/ models/ snapshots of the checkout
```

## Requirements

- SLURM; Apptainer with a Truvari 4.2.2 container (`truvari_sif`, Platinum arm); bcftools,
  samtools; GNU time (optional).
- `[run] python`: an environment with SVengers' dependencies (`containers/environment.yml`)
  plus pandas and matplotlib (summary scripts) and truvari (HG002 arm). It runs the driver
  too (Python >= 3.11). SVengers itself need not be installed in it.

## Files

| file | purpose |
|---|---|
| `bench.sh` | entry point: finds a Python >= 3.11 (`$BENCH_PYTHON`, `[run] python`, `python3`) and runs `bench.py` |
| `bench.py` | the driver: reads the configuration, snapshots the checkout, writes and submits the job scripts |
| `bench.example.toml` | the site configuration, every key documented |
| `jobs/lib.sh` | shell helpers of the job scripts (read-group sample, timing, VCF finishing, truth sets, Truvari) |
| `summarize.py` | `overall.tsv`, `bins.tsv` |
| `by_type.py` | `by_type.tsv` |
| `by_class.py` | `by_class.tsv`, `by_class_bins.tsv` (and the truth classes `<S>.class.tsv`) |
| `eval_dup.py` | `dup_only.tsv`, `dup_only_bins.tsv` |
| `eval_inv.py` | `inv_only.tsv` |
| `eval_ghfc.py` | GHFC `recall.tsv`, `per_event.tsv`, `volume.tsv` |
| `resources.py` | `resources.tsv` (sacct), `resources_time.tsv` (GNU time) |
| `figures.py` | `fig1_overall` ... `fig5_resources` |

The Python scripts are the harness of the published Platinum and GHFC comparisons, with
paths taken from arguments; their logic is unchanged, and on the reference runs' Truvari
outputs and calls they reproduce the reference tables byte for byte (`overall`, `bins`,
`by_type`, `by_class`, `by_class_bins`, `dup_only`, `dup_only_bins`, `inv_only`, GHFC
`recall`, `per_event`, `volume`). Each runs on its own (`python summarize.py --help`).
Their pure logic is tested in `tests/test_benchmark_workflow.py`.

## Caveats

- Truvari differs between arms: 4.2.2 in a container on the Platinum arm (the paper's
  version), the environment's on the HG002 arm (`svengers bench compare`, as the README
  tables). Compare a tag with frozen numbers of the same arm only.
- `resources.tsv` reads SLURM accounting; on sites where `sacct` shows only one's own jobs,
  the frozen callers' rows come from `frozen_resources` as they are. Figure 5 replaces the
  Octopus (24 per-contig jobs per genome) and ClinSV accounting by the per-genome figures of
  the reference runs (two fixed rows in `figures.py`).
- The figures' tool order and label offsets were tuned on the reference runs; a new tool
  gets default offsets.
