# Porting the CRAM scan to Cython

Status: build system and first helpers in place (`src/svengers/extract/_cscan.pyx`,
`tests/test_cscan.py`); `scan_contig` itself not ported yet. Decision: Cython, not Rust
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
