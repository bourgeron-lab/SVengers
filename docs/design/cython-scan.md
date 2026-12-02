# Porting the CRAM scan to Cython

Status: done on `dev/3.0` (M2). `scan_contig`'s per-record loop is
`_cscan.scan_records`, the default engine (`extract.scan_engine = "cython"`); the Python
loop stays as its reference (`scan_engine = "python"`, `scan._scan_records_py`), and the
two give the same evidence bit for bit (`tests/test_scan_engines.py`). What was built,
how it differs from the plan below, and the measurements: "Implementation" at the end.
Pending: the comparison on one chromosome of a real 30x CRAM, both engines (step 3 of
"Bit-for-bit comparison"). Decision: Cython, not Rust
(PyO3/rust-htslib, ROADMAP "Industrialization"): Cython reads the very `bam1_t` records
pysam decodes, through pysam's C API, in the same process and with the same htslib, so
the port changes the per-record loop and nothing else (no second htslib, no second CRAM
decoder whose behaviour could differ, no new toolchain in the containers).

## Why the scan, and what costs

`scan_contig` (`src/svengers/extract/scan.py`) walks every record of a contig once. Per
record, the Python loop makes an `AlignedSegment` object and calls several of its
properties (`flag`, `mapping_quality`, `reference_start`, `cigarstring`, and for clipped
or gapped reads `cigartuples`, `query_qualities`, `query_sequence`, `reference_end`,
`template_length`, `next_reference_*`), each one building Python objects. At 30x a
human genome is ~800 million records, so the per-record overhead, not the CRAM
decoding, is what the port removes. Measure before and after (Profiling below).

## Build

setuptools + Cython (`setup.py`, metadata in `pyproject.toml`; pins: setuptools 84.2.1,
Cython 3.3.2). Chosen over meson-python because the package is a large pure-Python tree
with one or a few extension modules: setuptools discovers the packages by itself
(meson-python would need every Python file or directory listed in `meson.build`),
editable installs are plain PEP 660 installs that work the same with pip and uv
(meson-python's rebuild-on-import editable mode needs the build tools in the runtime
environment and no build isolation), and its sdist does not depend on `git`. What
meson brings (parallel builds of many extensions, cross-compilation) does not apply.

The extension cimports pysam's `.pxd` files and includes the htslib headers pysam ships
(`pysam.get_include()`); it uses htslib macros and pysam's cdef classes only (cdef
attributes and methods go through pysam's vtables), so it links against nothing. It is
tied to the struct layouts of the pysam it was compiled against: `setup.py` compiles the
pysam version in, and `svengers.extract.cscan` refuses to import under another version
(Cython's own type-size check catches some, not all, layout changes). Hence:

| install path | compiled against |
|---|---|
| uv (`uv sync`, `uv run`, `uv build`) | the pysam of `uv.lock` (`tool.uv.build-constraint-dependencies`; keep it equal to the lock) |
| conda / CI conda job | the environment's pysam (`pip install --no-build-isolation`, tools from `containers/build-environment.yml`) |
| Docker, Apptainer | the lock's pysam, in a builder stage; the runtime stage installs the wheel over the unchanged lock |
| plain pip with build isolation | the newest pysam on PyPI (refused at import if the environment holds another one) |

The extension is required, with no pure-Python fallback: a scientific tool should not
silently run a different code path from the one tested, and a failed build or a
mismatched pysam must stop the run with a clear message, not slow it down or change it.

## Port design

One `cdef` function in `_cscan.pyx`, `scan_records(AlignmentFile af, contig, tid,
params, columns)`, replaces the `for rec in af.fetch(contig)` loop; `scan_contig` keeps
opening the file (`_open_reads`, same CRAM decoding options), the insert model, the
buffers' flushing and the `ContigEvidence` assembly. Per record:

- iteration: `IteratorRowRegion.cnext()` then `.retval` / `.b` (as `count_flags` does):
  no `AlignedSegment` is ever made;
- fields from `bam1_t.core`: `flag`, `qual` (MAPQ), `pos`, `tid`, `mtid`, `mpos`,
  `isize`, `l_qseq` (`query_length`), `n_cigar`;
- CIGAR from `bam_get_cigar`: the "has S or D" test, the leading and trailing soft clips
  (`_soft_clips`, already tested against the Python reading), the D-run merge, and
  `reference_end` computed by walking the reference-consuming operations (M, D, N, =,
  X), which is what `bam_endpos` returns for a mapped record with a CIGAR (no call into
  libchtslib, so no linking);
- clip base quality from `bam_get_qual`: the mean as `(double)sum / (double)n`, the
  value Python's `float(sum(q) / max(len(q), 1))` gives; missing qualities (`qual[0] ==
  0xff`, pysam's `None`) give 40.0, as `_mean_clip_qual`;
- clip sequence from `bam_get_seq` / `bam_seqi` through `seq_nt16_str`, appended to the
  same byte blob and offsets as now (`PackedSeqs`); a record without sequence
  (`l_qseq == 0`) appends an empty sequence, as `if seq:` does.

Outputs go to the same containers the Python scan fills today, `array.array` objects of
the same typecodes (`"I"`, `"i"`, `"B"`, `"H"`, `"Q"`), appended through Cython's
`cpython.array` (`resize_smart` + a write through the data pointer), and the same
`_np()` conversion: the dtypes and byte layouts of every output array cannot drift.
Depth (read starts per bin, int64) and the insert-size track (`ins_sum` float64,
`ins_n` uint32) are accumulated per record in the same order as the buffered
`np.bincount` / `np.add.at` (integer counts are order-free; the float64 sums are added in
record order both ways, so they are equal bit for bit), then cast to float32 as now.
Parameters (`min_mapq_*`, `min_clip_len`, `min_clip_baseq`, `max_discordant_insert`, the
discordant threshold, `min_cigar_sv`, `cigar_merge_gap`, `bin_size`, `insert_bin_size`)
pass as a small `cdef struct` filled once per contig. `fit_insert_model` can use the same
iteration later; it reads far fewer records.

## Bit-for-bit comparison

During the port the Python loop stays, as `scan_contig_py` (test reference only once the
port is accepted), and the tests compare the two on the same files:

1. Synthetic BAM and CRAM built with pysam, as `tests/test_cscan.py` does, with records
   reaching every branch: soft clips just below, at and above `min_clip_len`; clip
   qualities around `min_clip_baseq`, missing qualities and missing sequences; hard
   clips; clips over 65,535 bp (the `cliplen` cap); several D operations within and
   beyond `cigar_merge_gap`; N, =, X operations; MAPQ at the depth and evidence
   thresholds; supplementary, secondary, duplicate, QC-fail and unmapped records; mates
   unmapped, on another contig (both tid orders), at the same position (both strands),
   everted, same-strand, stretched; template lengths at 0 and 100,000; reads at both ends
   of the contig; `count_depth` on and off. Every array of `ContigEvidence` is compared
   with `np.array_equal` and equal dtypes, the clip blob and offsets byte for byte, and
   `n_reads`. Randomized record sets (several seeds) on top of the hand-written ones.
2. The golden-output test (`tests/test_golden.py`) unchanged: the whole pipeline on the
   simulated trio must give the same outputs.
3. Once, on real data: one chromosome of a public 30x CRAM (GIAB HG002), both scans,
   every array of the resulting evidence stores compared; the result goes in the PR.

## Profiling

- Baseline and after: `scan_contig` on one contig in-process (spawned workers hide
  from `cProfile`), wall time and records per second, peak RSS with `/usr/bin/time -v`
  (Linux) or `-l` (macOS); then `svengers call --threads N` on a whole genome for the
  share of the scan in the total (the ROADMAP criterion was > 40 %).
- Where the time goes: `py-spy record --native -o scan.svg -- python -c "..."` (Python
  and C frames: htslib CRAM decoding vs the loop), `py-spy record --subprocesses` on a
  full `svengers call`; `perf record -g` on Linux for the C side.
- Inside the extension: `cython -a src/svengers/extract/_cscan.pyx` (the HTML marks
  lines that touch Python objects: the loop body should have none); line-level timing
  only in a development build (`linetrace=True` and `CYTHON_TRACE_NOGIL=1`), never in a
  release build.

## Implementation (done)

**Code.** `scan_contig` sets up the buffers (`scan.ScanBuffers`: the same `array.array`
typecodes and byte blobs as before), the per-contig parameters (`scan.ScanParams`), the
depth (int64) and insert-size (float64 sum, uint32 count) arrays, opens the file as before
(`_open_reads`, same CRAM decoding options), then hands them to one of two loops and
assembles `ContigEvidence` from the buffers (shared code, so dtypes and layouts cannot
drift between engines):

- `"cython"` (default): `_cscan.scan_records(af, contig, params, buffers, tids, depth_n,
  ins_sum, ins_n, mate_mapq, first_sa)`. Iteration by `IteratorRowRegion.cnext()` /
  `.retval` / `.b`, no `AlignedSegment`; every field read from `bam1_t` (`core.flag`,
  `qual`, `pos`, `mtid`, `mpos`, `isize`, `l_qseq`, `n_cigar`, `bam_get_cigar`,
  `bam_get_qual`, `bam_get_seq`/`bam_seqi` through a local copy of `seq_nt16_str`,
  `bam_get_aux`). Appends go through `cpython.array.resize_smart` and a write through the
  data pointer, sequences into the `bytearray` blobs (`PyByteArray_Resize` + decode in
  place); the depth and insert track are incremented per record through typed
  memoryviews. `reference_end` is `bam_endpos` re-done with `BAM_CIGAR_TYPE` (pos + 1 when
  the CIGAR consumes no reference base, e.g. `100S`); the clip mean quality is `(double)sum
  / (double)n` over Python's slice bounds (`py_slice`), 40.0 without qualities. The
  module still links against nothing (htslib macros and pysam's cdef API only).
  `cython -a`: inside the loop only error paths and the aux fallbacks touch Python.
- `"python"`: `scan._scan_records_py`, the former loop unchanged apart from reading its
  locals from `ScanParams`/`ScanBuffers` (the batch sizes of its depth and insert buffers
  are module constants, `_DEPTH_FLUSH`, `_INSERT_FLUSH`, so a test can flush often).

**Aux tags** (`extract.aux_evidence` only). `find_aux` walks the aux block as
`bam_aux_get` does and returns the first tag of the name, or "absent"; MQ of an integer
type (c C s S i I, non-negative) is capped at 255 in C; an SA of type Z, ASCII, with at
least five fields in its first alignment, pos and mapQ plain digits (1-10) and pos - 1
within uint32 is parsed in C (contig name looked up in the same `tids` dict). Everything
else (float, string or array MQ, a negative MQ, SA with spaces, signs, underscores, more
digits, fewer fields; a malformed aux block) goes through `makeAlignedSegment` and the
Python helpers `scan._mate_mapq` / `scan._first_sa`, then `array.append`: the result, or
the exception, is the Python loop's.

**Departures from the plan above.** Parameters pass as the `ScanParams` dataclass, read
once into a C struct (thresholds as doubles: compared with integers below 2**53 the
comparison is Python's, int or float threshold alike; bin sizes through
`operator.index`). The depth and insert track are counted per record, not buffered. Where
the Python loop raises (a read start outside the depth bins: `np.bincount` broadcast; a
template midpoint outside the insert track: `np.add.at`; a value that does not fit its
`array` typecode), the compiled loop raises the same exception type, at the record rather
than at the next buffer flush. `scan_engine` is a configuration key
(`[extract] scan_engine`, checked in `ExtractConfig`) and a `call --scan-engine` option,
and `scan_contig(..., engine=)` for tests.

**Reference tracks and all-MAPQ depth** (schema 0.8,
[store-0.8-reference-reads-and-depth.md](store-0.8-reference-reads-and-depth.md)).
`scan_records` also takes `allmq_n` (int64 read starts at every MAPQ), the two grid
difference arrays `span_diff` and `gap_diff` (int32, grid length + 1; `scan_contig` turns
them into uint8 tracks by a cumulative sum saturated at 255, shared code) and a third
Python helper, `scan._mate_cigar_feature`. A flag set at every `sr/`, `cig/` and
`cig_ins/` row of the record tells whether its blocks count; the blocks are walked from
`bam_get_cigar` in the same iteration, the ref/gap test runs on the leftmost read before
the discordant-pair branch. The `MC` tag (rule `mc`, aux only) of type Z and ASCII is
parsed in C in two passes (the grammar, then the merged D runs and insertions); a
non-ASCII value or a malformed aux block goes through `_mate_cigar_feature` on an
`AlignedSegment`, the `MQ` tag as for `pe/mate_mapq`. The Python loop buffers grid
indices and flushes them with `np.bincount` per million, the compiled one increments the
difference arrays per record; both equal the brute force of `tests/ref_tracks_bruteforce.py`.

**Not reproduced, by design.** CIGAR operation codes 10-15 (invalid; htslib's SAM
parser refuses them, its BAM reader does not): pysam's `cigarstring` indexes past the end
of `"MIDNSHP=XB"` for them (undefined behaviour), so whether the Python loop's "S/D/I in
the CIGAR string" test fires is not defined; the compiled loop treats them as neither.
Records whose CIGAR and sequence lengths differ cannot be read at all (htslib refuses
them on BAM and CRAM), so the Python slice semantics kept for them (`py_slice`) are
defensive only.

**Equivalence tests** (`tests/test_scan_engines.py`, 105 tests, ~5 s): both engines on the
same files, every array of `ContigEvidence` compared by dtype, shape and bytes (float32
depth and insert sums included), the clip and insertion blobs and offsets, `n_reads`, and
which optional groups are present (`sa`, `pe/mate_mapq` with aux only). Matrix: BAM and
CRAM × aux off/on × read-start depth on (CRAM path) / off (fast path) × default
thresholds / a set that moves every threshold (odd bin sizes 37 and 53, MAPQ 0 accepted,
merge gap 0, fractional clip quality 20.5, 5 kb span limit, z 2.5) × the three contigs
(mates on lower and higher tids). Hand-written records: skipped and supplementary flags,
MAPQ at both thresholds, clips at 9-16 bp, hard clips outside soft clips, `100S` and `15S`
(single-operation CIGARs: both clips, reference end pos + 1), clip qualities exactly at,
just below and around fractional thresholds, missing qualities and missing sequences,
clips over 65,535 bp, D runs merged at gaps 0, 5, 30 (exactly) and 31, I inside and after
runs, N, =, X, P, leading D and I, pairs DEL / concordant / INV ++ and -- / DUP at and
around the discordant threshold, the same-position tie on both strands, mates on other
contigs and on none (-1), one-end-anchored reads, template lengths 0, 1, 99,999, 100,000
and negative, reads at both ends of the contig, MQ in every aux type, 14 SA forms (parsed
in C or in Python) behind tags of every type (A c C s S i I f d Z H B); on BAM only, the
records CRAM refuses (mapped without CIGAR, B operations, `d` tags). Randomized: 5 seeds ×
8,000 records (random flags, 1-12-operation CIGARs over S H I D N P = X and B, random or
missing qualities, missing sequences, MQ and SA forms, other tags in random order, mates
anywhere), each contig scanned. Failure parity: negative/NaN/non-numeric/array MQ, SA
with too few fields, pos 0, non-numeric pos, negative MAPQ, pos beyond uint32, a read
outside the depth bins, a template midpoint outside the track: same exception type in
both. Plus the Python loop's flushes (batch sizes 3 and 2), the default engine, the TOML
key and the CLI option. Mutations of the compiled loop fail tens of these tests each
(merge gap `<=` to `<`; the SA strand test; the pos + 1 rule and the MQ cap together). The
golden-output test passes unchanged with the compiled loop as default.

**Measurements** (Apple M4 Max, Python 3.14, pysam 0.24.1, one process; synthetic
coordinate-sorted files of simulated reads: 150 bp reads, 400 ± 40 bp
fragments, bwa-like tags RG AS XS MC MQ, SA on half the clipped reads, XA on 5 %; best of 3
alternating runs; ns per record fetched, 4.0 M records on a 20 Mb contig at 30x with 5 %
of reads clipped):

| file | path | aux | Python loop | Cython loop | speed-up | iteration alone |
|---|---|---|---|---|---|---|
| BAM | CRAM path (depth) | off | 844 | 353 | 2.39 | 346 |
| BAM | fast path | off | 793 | 353 | 2.25 | 346 |
| BAM | CRAM path | on | 878 | 357 | 2.46 | 346 |
| BAM | fast path | on | 822 | 355 | 2.31 | 346 |
| CRAM | CRAM path | off | 747 | 260 | 2.88 | 253 |
| CRAM | fast path | off | 692 | 260 | 2.67 | 253 |
| CRAM | CRAM path | on | 861 | 338 | 2.55 | 328 |
| CRAM | fast path | on | 810 | 338 | 2.40 | 328 |

"Iteration alone" is `count_flags` over the same file with the same decoding options:
htslib's decoding plus a flag test. The compiled loop adds 7-10 ns per record to it,
against 440-550 ns for the Python loop: the scan is now the CRAM (BAM) decoding. On a
junction-dense file (0.67 M records, 25 % clipped, CRAM): 942 → 315 ns (aux off, 2.99x),
1162 → 428 ns (aux on, 2.72x), iteration alone 299 and 398 ns. Every run above compared
the two engines' outputs: identical. Still to do: the same on one chromosome of a real
30x CRAM, and the share of the scan in a whole `svengers call` on the cluster.
