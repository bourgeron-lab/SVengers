# Golden outputs

Expected outputs of `tests/test_golden.py`: the whole chain (call → filter → mosaic → merge →
genotype → cohort-filter → ped-annotate → bnd → report) on a simulated trio built by
`tests/golden_sim.py` from a fixed seed. The fixture is rebuilt at every run (about 5 s); the
chain takes about 40 s.

## When the test fails

The diff in the failure message shows which outputs moved. If the change is meant to move
them, regenerate the files and commit them with the change:

```bash
SVENGERS_UPDATE_GOLDEN=1 pytest tests/test_golden.py
```

The pull request then says, file by file, why each difference is expected. A diff nobody can
explain is a regression.

## What is compared

- per sample: raw calls and filtered VCF records, mosaic, bnd and terminal-loss tables, a
  digest of the evidence store (attributes, and per array its shape, dtype and a hash of its
  values);
- the son on the self-contained CRAM path (100 bp bins): raw calls and store digest;
- cohort: sites VCF, cohort VCF records and its INFO/FORMAT/FILTER declarations, the
  Mendelian report and summary, the family export (TSV, QC TSV, JSON).

Timestamps, paths, the command line and the version number are dropped; floats are rounded
to 3 decimals.

## The fixture

Reference: chr1 (900 kb), chr2 (700 kb), chrX (2.8 Mb of N, then 600 kb: outside PAR1).
Father `DAD`, mother `MUM`, son `SON`; 30x, 150 bp reads, 400 bp fragments, SNPs every ~800 bp.

| Event | Where | Carriers |
|---|---|---|
| deletion 6 kb | chr1:200,000-206,000 | father, son (paternal) |
| de novo deletion 25 kb | chr1:400,000-425,000 | son |
| homozygous deletion 3 kb | chr1:600,000-603,000 | father, mother het; son hom |
| deletion 60 bp (CIGAR) | chr1:750,000-750,060 | mother, son |
| tandem duplication 12 kb | chr2:150,000-162,000 | mother, son |
| deletion 500 bp | chr2:350,000-350,500 | father only |
| inversion 8 kb | chr2:500,000-508,000 | father, son |
| deletion 10 kb | chrX:3,000,000-3,010,000 | mother het; son hemizygous |

## Known behaviours in the expected files (2.8.1)

These are recorded as they are, not as they should be: fixing them changes the expected
files, which is the point.

- The father's 500 bp heterozygous deletion is genotyped `1/1` (GQ 10-12): the junction
  read expectation is too low. In the cohort it makes a Mendelian violation in the son.
- The son's hemizygous chrX deletion is written `1/1` (diploid notation for a haploid call).
- The 12 kb tandem duplication is LowSQ (SQ 0.3) in both carriers and never becomes a cohort
  site.
- The inversion is not called by `filter` (0 inversions); `bnd` reports its junction.
- No panel of normals: the PoN path is not covered yet.
