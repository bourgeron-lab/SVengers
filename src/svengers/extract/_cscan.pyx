# cython: language_level=3
"""Compiled per-read helpers for the CRAM scan, reading htslib's bam1_t through pysam's
C API (no AlignedSegment property calls, no Python object per CIGAR operation).

First building block of the Cython port of ``scan_contig`` (svengers/extract/scan.py,
docs/design/cython-scan.md); the scan does not use it yet. Import it through
``svengers.extract.cscan``, which checks that the pysam imported is the one this module
was compiled against.
"""

from libc.stdint cimport uint16_t, uint32_t

from pysam.libcalignedsegment cimport AlignedSegment
from pysam.libcalignmentfile cimport AlignmentFile, IteratorRowRegion
from pysam.libchtslib cimport bam1_t, bam_cigar_op, bam_cigar_oplen, bam_get_cigar

cdef extern from *:
    """
    #ifndef SVENGERS_PYSAM_VERSION
    #error "SVENGERS_PYSAM_VERSION is not defined: build svengers through its setup.py"
    #endif
    """
    const char *SVENGERS_PYSAM_VERSION

# the pysam version whose .pxd files and htslib headers this module was compiled with
PYSAM_BUILD_VERSION = SVENGERS_PYSAM_VERSION.decode("ascii")

# SAM flags (as in scan.py)
cdef enum:
    F_UNMAPPED = 0x4
    F_SECONDARY = 0x100
    F_QCFAIL = 0x200
    F_DUP = 0x400
    F_SUPPLEMENTARY = 0x800
    # records the scan skips without counting them
    SKIP_ALWAYS = F_UNMAPPED | F_SECONDARY | F_QCFAIL | F_DUP

# CIGAR operation code of a soft clip (BAM_CSOFT_CLIP)
cdef enum:
    CIGAR_SOFT_CLIP = 4

# names of the 12 SAM flag bits, lowest bit first
FLAG_NAMES = (
    "paired", "proper_pair", "unmapped", "mate_unmapped", "reverse", "mate_reverse",
    "read1", "read2", "secondary", "qcfail", "duplicate", "supplementary",
)


cdef inline void _soft_clips(bam1_t *b, uint32_t *left, uint32_t *right) noexcept nogil:
    """Lengths of the soft clips that are the first and the last CIGAR operation, 0 when
    that operation is anything else: what scan_contig reads from ``cigartuples[0]`` and
    ``cigartuples[-1]``. A soft clip behind a hard clip (5H10S...) is not a leading
    operation and gives 0, as in the scan; a record without a CIGAR gives (0, 0)."""
    cdef uint32_t n = b.core.n_cigar
    cdef uint32_t *cigar
    left[0] = 0
    right[0] = 0
    if n == 0:
        return
    cigar = bam_get_cigar(b)
    if bam_cigar_op(cigar[0]) == CIGAR_SOFT_CLIP:
        left[0] = bam_cigar_oplen(cigar[0])
    if bam_cigar_op(cigar[n - 1]) == CIGAR_SOFT_CLIP:
        right[0] = bam_cigar_oplen(cigar[n - 1])


def clip_lengths(AlignedSegment rec not None):
    """``(left_soft, right_soft)``: the length of the soft clip that opens the record's
    CIGAR and of the one that closes it, 0 when the first (last) operation is not a soft
    clip. Hard clips are outermost, so a hard-clipped end gives 0 (the scan reads only
    the first and last operations); no CIGAR (unmapped records) gives (0, 0)."""
    cdef uint32_t left, right
    _soft_clips(rec._delegate, &left, &right)
    return left, right


def count_flags(AlignmentFile af not None, contig, start=None, stop=None):
    """Counts of the records ``af.fetch(contig, start, stop)`` yields, by flag category,
    read from bam1_t without making an AlignedSegment per record.

    Keys: ``records`` (every record); one key per SAM flag bit (``FLAG_NAMES``: records
    with that bit set); the scan's categories: ``n_reads`` (records the scan counts:
    none of unmapped, secondary, QC-fail, duplicate; scan_contig's ``n_reads``),
    ``evidence`` (those that are not supplementary either, the reads the scan takes
    evidence from), ``left_soft_clip`` and ``right_soft_clip`` (evidence reads whose
    first, last CIGAR operation is a soft clip, of any length).
    """
    it = af.fetch(contig, start, stop)
    if not isinstance(it, IteratorRowRegion):
        raise TypeError(f"expected a region iterator from fetch, got {type(it).__name__}")
    cdef IteratorRowRegion rows = <IteratorRowRegion>it
    cdef bam1_t *b
    cdef uint16_t flag
    cdef uint32_t left, right
    cdef int ret, bit
    cdef long long records = 0, n_reads = 0, evidence = 0, n_left = 0, n_right = 0
    cdef long long by_bit[12]
    for bit in range(12):
        by_bit[bit] = 0
    while True:
        # cnext() stores htslib's return code in .retval (its own return value is not
        # it): >= 0 a record in .b, -1 the end of the region, below -1 an error
        rows.cnext()
        ret = rows.retval
        if ret < 0:
            break
        b = rows.b
        flag = b.core.flag
        records += 1
        for bit in range(12):
            if flag & (1 << bit):
                by_bit[bit] += 1
        if flag & SKIP_ALWAYS:
            continue
        n_reads += 1
        if flag & F_SUPPLEMENTARY:
            continue
        evidence += 1
        _soft_clips(b, &left, &right)
        if left:
            n_left += 1
        if right:
            n_right += 1
    if ret < -1:
        raise OSError(f"error {ret} reading {contig} from {af.filename!r} (truncated file?)")
    counts = {"records": records}
    for bit in range(12):
        counts[FLAG_NAMES[bit]] = by_bit[bit]
    counts.update(
        n_reads=n_reads, evidence=evidence, left_soft_clip=n_left, right_soft_clip=n_right
    )
    return counts
