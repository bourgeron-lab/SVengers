# cython: language_level=3
"""Compiled per-read loop of the CRAM scan, reading htslib's bam1_t through pysam's C
API: no AlignedSegment per record, no Python object per CIGAR operation.

``scan_records`` is the loop of ``scan_contig`` (svengers/extract/scan.py) with
``extract.scan_engine = "cython"`` (the default); the Python loop of
``_scan_records_py`` is its reference, and both fill the same buffers bit for bit
(tests/test_scan_engines.py, docs/design/cython-scan.md). ``clip_lengths`` and
``count_flags`` are the first helpers, kept for their tests. Import this module
through ``svengers.extract.cscan``, which checks that the pysam imported is the one it
was compiled against.
"""

from cpython cimport array
from cpython.bytearray cimport PyByteArray_AS_STRING, PyByteArray_GET_SIZE, PyByteArray_Resize
from cpython.object cimport Py_SIZE
from cpython.unicode cimport PyUnicode_DecodeASCII
from libc.math cimport fabs
from libc.stdint cimport int8_t, int16_t, int32_t, int64_t, uint8_t, uint16_t, uint32_t, uint64_t

from pysam.libcalignedsegment cimport AlignedSegment, makeAlignedSegment
from pysam.libcalignmentfile cimport AlignmentFile, IteratorRowRegion
from pysam.libchtslib cimport (
    bam1_t, bam_cigar_op, bam_cigar_oplen, bam_get_aux, bam_get_cigar, bam_get_qual,
    bam_get_seq, bam_seqi,
)

import operator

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
    F_PAIRED = 0x1
    F_PROPER_PAIR = 0x2
    F_UNMAPPED = 0x4
    F_MATE_UNMAPPED = 0x8
    F_REVERSE = 0x10
    F_MATE_REVERSE = 0x20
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


# ---------------------------------------------------------------------------------------
# scan_records: the per-record loop of scan_contig
# ---------------------------------------------------------------------------------------

# htslib's BAM_CIGAR_TYPE: bit 1 of (BAM_CIGAR_TYPE >> (2 * op)) set for the operations
# that consume the reference (M D N = X); 0 for B and for the undefined codes 10-15
cdef enum:
    CIGAR_TYPE = 0x3C1A7

# bounds of the buffers' integer types (C constants: a literal above 2**31 would be a
# Python object)
cdef extern from "<stdint.h>":
    const int64_t U32_MAX "UINT32_MAX"
    const int64_t I32_MIN "INT32_MIN"
    const int64_t I32_MAX "INT32_MAX"

# seq_nt16_str: the base letter of each 4-bit code (pysam's query_sequence); a copy, as
# this module links against nothing
cdef const char *NT16 = b"=ACMGRSVTWYHKDBN"

# what find_aux returns
cdef enum:
    AUX_MALFORMED = -1   # not a well-formed aux block: read the tag through pysam
    AUX_ABSENT = 0
    AUX_FOUND = 1


cdef struct ScanParams:
    int32_t tid
    int64_t bin_size, n_bins, ins_bin, n_ins_bins
    # thresholds as doubles: compared with integers below 2**53, exactly as Python
    # compares an int with an int or a float
    double min_mapq_depth, min_mapq_ev, min_clip, min_clip_q, max_span, max_insert
    double min_ins, min_cigar, merge_gap
    bint aux
    uint8_t pe_del, pe_dup, pe_inv, pe_inter, sr_left, sr_right
    # all-MAPQ read starts, reference-track grids (scan.ScanParams has their meaning)
    bint count_allmq, mate_rule_mc
    int64_t allmq_bin, n_allmq_bins, span_stride, span_anchor, n_span, gap_stride, n_gap
    double gap_mu, gap_max_dev, mate_min_span


cdef double _num(object value, str name) except? -1:
    """A threshold as the double the loop compares with: Python numbers only (a string
    in the configuration must fail as Python's comparison would, not be parsed)."""
    if isinstance(value, (int, float)):
        return <double>value
    raise TypeError(f"scan parameter {name} must be a number, not {type(value).__name__}")


cdef array.array _typed(object values, str typecode, str name):
    if not isinstance(values, array.array) or values.typecode != typecode:
        raise TypeError(f"scan buffer {name} must be array.array({typecode!r})")
    return <array.array>values


# ---- appends to array.array buffers: amortized growth (resize_smart) and a write
# through the data pointer. Out-of-range values raise OverflowError, as array.append
# does in the Python loop.

cdef inline int push_u8(array.array a, int64_t v) except -1:
    cdef Py_ssize_t n
    if v < 0 or v > 0xFF:
        raise OverflowError(f"{v} does not fit an unsigned 8-bit buffer")
    n = Py_SIZE(a)
    array.resize_smart(a, n + 1)
    a.data.as_uchars[n] = <uint8_t>v
    return 0


cdef inline int push_u16(array.array a, int64_t v) except -1:
    cdef Py_ssize_t n
    if v < 0 or v > 0xFFFF:
        raise OverflowError(f"{v} does not fit an unsigned 16-bit buffer")
    n = Py_SIZE(a)
    array.resize_smart(a, n + 1)
    a.data.as_ushorts[n] = <uint16_t>v
    return 0


cdef inline int push_u32(array.array a, int64_t v) except -1:
    cdef Py_ssize_t n
    if v < 0 or v > U32_MAX:
        raise OverflowError(f"{v} does not fit an unsigned 32-bit buffer")
    n = Py_SIZE(a)
    array.resize_smart(a, n + 1)
    a.data.as_uints[n] = <uint32_t>v
    return 0


cdef inline int push_i32(array.array a, int64_t v) except -1:
    cdef Py_ssize_t n
    if v < I32_MIN or v > I32_MAX:
        raise OverflowError(f"{v} does not fit a signed 32-bit buffer")
    n = Py_SIZE(a)
    array.resize_smart(a, n + 1)
    a.data.as_ints[n] = <int32_t>v
    return 0


cdef inline int push_u64(array.array a, uint64_t v) except -1:
    cdef Py_ssize_t n = Py_SIZE(a)
    array.resize_smart(a, n + 1)
    a.data.as_ulonglongs[n] = <unsigned long long>v
    return 0


cdef inline void py_slice(Py_ssize_t n, Py_ssize_t start, Py_ssize_t stop,
                          Py_ssize_t *a, Py_ssize_t *z) noexcept nogil:
    """The bounds Python gives ``x[start:stop]`` on a sequence of length n (a negative
    bound counts from the end, then both are clamped to [0, n])."""
    if start < 0:
        start += n
        if start < 0:
            start = 0
    elif start > n:
        start = n
    if stop < 0:
        stop += n
        if stop < 0:
            stop = 0
    elif stop > n:
        stop = n
    if stop < start:
        stop = start
    a[0] = start
    z[0] = stop


cdef inline double mean_clip_qual(bam1_t *b, Py_ssize_t start, Py_ssize_t stop) noexcept nogil:
    """scan._mean_clip_qual(rec.query_qualities, start, stop): 40.0 without base
    qualities (no sequence, or qualities stored as 0xff: pysam's None), else
    ``sum(q) / max(len(q), 1)`` over the slice; the sum and the length are integers
    below 2**53, so the double division is Python's int / int, correctly rounded."""
    cdef Py_ssize_t n = b.core.l_qseq
    cdef Py_ssize_t a, z, k
    cdef uint8_t *q
    cdef int64_t total = 0
    if n <= 0:
        return 40.0
    q = bam_get_qual(b)
    if q[0] == 0xff:
        return 40.0
    py_slice(n, start, stop, &a, &z)
    for k in range(a, z):
        total += q[k]
    return <double>total / <double>(z - a if z > a else 1)


cdef inline int append_seq(bytearray blob, array.array ends, bam1_t *b,
                           Py_ssize_t start, Py_ssize_t stop) except -1:
    """``if seq: blob += seq[start:stop].encode()`` then ``ends.append(len(blob))``,
    seq being pysam's query_sequence (None without sequence)."""
    cdef Py_ssize_t n = b.core.l_qseq
    cdef Py_ssize_t a, z, k
    cdef Py_ssize_t size = PyByteArray_GET_SIZE(blob)
    cdef char *out
    cdef uint8_t *s
    if n > 0:
        py_slice(n, start, stop, &a, &z)
        if z > a:
            PyByteArray_Resize(blob, size + (z - a))
            out = PyByteArray_AS_STRING(blob) + size
            s = bam_get_seq(b)
            for k in range(a, z):
                out[k - a] = NT16[bam_seqi(s, k)]
            size += z - a
    return push_u64(ends, <uint64_t>size)


cdef inline int64_t reference_end(bam1_t *b) noexcept nogil:
    """bam_endpos (pysam's reference_end) of a mapped record with a CIGAR: pos plus the
    reference length of the CIGAR, or pos + 1 when it consumes no reference base."""
    cdef uint32_t *cigar = bam_get_cigar(b)
    cdef uint32_t k, op
    cdef int64_t rlen = 0
    for k in range(b.core.n_cigar):
        op = bam_cigar_op(cigar[k])
        if (CIGAR_TYPE >> (op << 1)) & 2:
            rlen += bam_cigar_oplen(cigar[k])
    if rlen == 0:
        rlen = 1
    return b.core.pos + rlen


cdef int find_aux(bam1_t *b, char t0, char t1, uint8_t **found) noexcept nogil:
    """bam_aux_get on a well-formed aux block: AUX_FOUND with ``found`` on the type
    byte of the first tag t0t1, AUX_ABSENT when no tag has that name. Anything else
    (a truncated value, an unknown type, a string without its NUL) gives AUX_MALFORMED
    and the caller reads the tag through pysam, so the outcome is htslib's in every
    case."""
    cdef uint8_t *s = bam_get_aux(b)
    cdef uint8_t *end = b.data + b.l_data
    cdef uint8_t *v
    cdef uint8_t *q
    cdef uint8_t typ, sub
    cdef int64_t size, elem, count
    while s < end:
        if end - s < 3:
            return AUX_MALFORMED
        typ = s[2]
        v = s + 3
        if typ == c'A' or typ == c'c' or typ == c'C':
            size = 1
        elif typ == c's' or typ == c'S':
            size = 2
        elif typ == c'i' or typ == c'I' or typ == c'f':
            size = 4
        elif typ == c'd':
            size = 8
        elif typ == c'Z' or typ == c'H':
            q = v
            while q < end and q[0] != 0:
                q += 1
            if q >= end:
                return AUX_MALFORMED
            size = q - v + 1
        elif typ == c'B':
            if end - v < 5:
                return AUX_MALFORMED
            sub = v[0]
            if sub == c'c' or sub == c'C':
                elem = 1
            elif sub == c's' or sub == c'S':
                elem = 2
            elif sub == c'i' or sub == c'I' or sub == c'f':
                elem = 4
            else:
                return AUX_MALFORMED
            count = (<int64_t>v[1] | (<int64_t>v[2] << 8) | (<int64_t>v[3] << 16)
                     | (<int64_t>v[4] << 24))
            size = 5 + elem * count
        else:
            return AUX_MALFORMED
        if end - v < size:
            return AUX_MALFORMED
        if s[0] == <uint8_t>t0 and s[1] == <uint8_t>t1:
            found[0] = s + 2
            return AUX_FOUND
        s = v + size
    return AUX_ABSENT


cdef inline bint aux_int(uint8_t *t, int64_t *value) noexcept nogil:
    """The value of an integer aux field (``t`` on its type byte), little-endian as in
    BAM; False for any other type."""
    cdef uint8_t typ = t[0]
    cdef uint8_t *v = t + 1
    cdef uint32_t u
    if typ == c'c':
        value[0] = <int8_t>v[0]
    elif typ == c'C':
        value[0] = v[0]
    elif typ == c's':
        value[0] = <int16_t>(<uint16_t>v[0] | (<uint16_t>v[1] << 8))
    elif typ == c'S':
        value[0] = <uint16_t>(<uint16_t>v[0] | (<uint16_t>v[1] << 8))
    elif typ == c'i' or typ == c'I':
        u = (<uint32_t>v[0] | (<uint32_t>v[1] << 8) | (<uint32_t>v[2] << 16)
             | (<uint32_t>v[3] << 24))
        if typ == c'i':
            value[0] = <int32_t>u
        else:
            value[0] = u
    else:
        return False
    return True


cdef inline bint parse_digits(const uint8_t *s, Py_ssize_t n, int64_t *value) noexcept nogil:
    """1 to 10 ASCII digits, which int() reads the same way; False for anything else
    (signs, spaces, underscores, other digits: left to Python's int())."""
    cdef Py_ssize_t k
    cdef int64_t v = 0
    if n < 1 or n > 10:
        return False
    for k in range(n):
        if s[k] < c'0' or s[k] > c'9':
            return False
        v = v * 10 + (s[k] - c'0')
    value[0] = v
    return True


cdef bint parse_sa(const uint8_t *z, Py_ssize_t *name_len, int64_t *pos, int *strand,
                   int64_t *mapq) noexcept nogil:
    """scan._first_sa on a NUL-terminated SA value ``rname,pos,strand,CIGAR,mapQ,NM;...``
    in its common form: ASCII only, at least five fields in the first alignment, pos and
    mapQ plain digits, pos - 1 within uint32. False otherwise (Python parses it)."""
    cdef Py_ssize_t k = 0
    cdef Py_ssize_t seg_end = 0
    cdef Py_ssize_t nf = 0
    cdef Py_ssize_t starts[5]
    cdef Py_ssize_t ends[5]
    while z[k] != 0:
        if z[k] >= 0x80:
            return False
        k += 1
    while z[seg_end] != 0 and z[seg_end] != c';':
        seg_end += 1
    # str.split(",")[:5]: field i runs from starts[i] to ends[i]
    starts[0] = 0
    k = 0
    while k < seg_end and nf < 5:
        if z[k] == c',':
            ends[nf] = k
            nf += 1
            if nf < 5:
                starts[nf] = k + 1
        k += 1
    if nf < 4:
        return False            # fewer than five fields: Python's unpacking fails
    if nf == 4:
        ends[4] = seg_end       # the fifth field runs to the end of the alignment
    if not parse_digits(z + starts[1], ends[1] - starts[1], pos):
        return False
    if pos[0] < 1 or pos[0] - 1 > U32_MAX:
        return False
    pos[0] -= 1
    strand[0] = 1 if (ends[2] - starts[2] == 1 and z[starts[2]] == c'-') else 0
    if not parse_digits(z + starts[4], ends[4] - starts[4], mapq):
        return False
    if mapq[0] > 255:
        mapq[0] = 255
    name_len[0] = ends[0]
    return True


cdef int _push_mate_mapq(bam1_t *b, header, mate_mapq, array.array out) except -1:
    """scan._mate_mapq: the MQ tag capped at 255, 255 without one. Integer tags are read
    here; any other form (another type, a negative value, a malformed aux block) goes
    through ``mate_mapq`` on an AlignedSegment and array.append, as in Python."""
    cdef uint8_t *t
    cdef int64_t v
    cdef int status = find_aux(b, c'M', c'Q', &t)
    if status == AUX_ABSENT:
        return push_u8(out, 255)
    if status == AUX_FOUND and aux_int(t, &v) and v >= 0:
        return push_u8(out, v if v < 255 else 255)
    out.append(mate_mapq(makeAlignedSegment(b, header)))
    return 0


cdef int _push_sa(bam1_t *b, header, dict tids, first_sa, int64_t pos, uint32_t left,
                  uint32_t right, ScanParams *p, array.array sa_pos, array.array sa_side,
                  array.array sa_tid, array.array sa_apos, array.array sa_strand,
                  array.array sa_mapq) except -1:
    """One sa/ row for a primary read with a soft clip >= min_clip and an SA tag (none
    without the tag): scan._first_sa of its value, at the junction of its longer clip
    (left on a tie). The common form is parsed here; any other (parse_sa, find_aux)
    goes through pysam and ``first_sa``, as in Python."""
    cdef uint8_t *t
    cdef Py_ssize_t name_len
    cdef int64_t apos, amapq
    cdef int astrand
    cdef int status = find_aux(b, c'S', c'A', &t)
    if status == AUX_ABSENT:
        return 0
    if status == AUX_FOUND and t[0] == c'Z' and parse_sa(
        t + 1, &name_len, &apos, &astrand, &amapq
    ):
        stid = tids.get(PyUnicode_DecodeASCII(<char *>(t + 1), name_len, NULL), -1)
        if left >= right:
            push_u32(sa_pos, pos)
            push_u8(sa_side, p.sr_left)
        else:
            push_u32(sa_pos, reference_end(b))
            push_u8(sa_side, p.sr_right)
        push_i32(sa_tid, stid)
        push_u32(sa_apos, apos)
        push_u8(sa_strand, astrand)
        push_u8(sa_mapq, amapq)
        return 0
    rec = makeAlignedSegment(b, header)
    if not rec.has_tag("SA"):
        return 0
    stid, spos, sstrand, smapq = first_sa(rec.get_tag("SA"), tids)
    if left >= right:
        push_u32(sa_pos, pos)
        push_u8(sa_side, p.sr_left)
    else:
        push_u32(sa_pos, reference_end(b))
        push_u8(sa_side, p.sr_right)
    sa_tid.append(stid)
    sa_apos.append(spos)
    sa_strand.append(sstrand)
    sa_mapq.append(smapq)
    return 0


cdef int _mate_mapq_ok(bam1_t *b, header, mate_mapq, double min_mapq_ev,
                       object min_mapq_ev_obj) except -1:
    """``scan._mate_mapq(rec) >= min_mapq_evidence`` (1 or 0): integer MQ tags read
    here, any other form through ``mate_mapq`` on an AlignedSegment, as in Python."""
    cdef uint8_t *t
    cdef int64_t v
    cdef int status = find_aux(b, c'M', c'Q', &t)
    if status == AUX_ABSENT:
        return 255 >= min_mapq_ev
    if status == AUX_FOUND and aux_int(t, &v) and v >= 0:
        return (v if v < 255 else 255) >= min_mapq_ev
    return 1 if mate_mapq(makeAlignedSegment(b, header)) >= min_mapq_ev_obj else 0


cdef inline int cigar_op_code(uint8_t c) noexcept nogil:
    """The BAM code of a CIGAR operation letter among MIDNSHP=X, -1 for any other."""
    if c == c'M':
        return 0
    if c == c'I':
        return 1
    if c == c'D':
        return 2
    if c == c'N':
        return 3
    if c == c'S':
        return 4
    if c == c'H':
        return 5
    if c == c'P':
        return 6
    if c == c'=':
        return 7
    if c == c'X':
        return 8
    return -1


cdef int cigar_text_feature(const uint8_t *z, ScanParams *p) noexcept nogil:
    """scan._cigar_string_feature on a NUL-terminated string: 1 a junction feature,
    0 none, -1 not a CIGAR string; -2 for a string with a non-ASCII byte (left to
    Python, which decodes the tag)."""
    cdef Py_ssize_t k = 0
    cdef Py_ssize_t n_ops = 0
    cdef int digits = 0
    cdef int op, first_op = -1, last_op = -1
    cdef int64_t n = 0, first_len = 0, last_len = 0
    cdef int64_t ref_cursor, run_len, run_end
    cdef uint8_t c
    # pass 1: the grammar (1-9 digits then one of MIDNSHP=X), first and last operations
    while z[k] != 0:
        c = z[k]
        if c >= 0x80:
            return -2
        k += 1
    k = 0
    while z[k] != 0:
        c = z[k]
        k += 1
        if c >= c'0' and c <= c'9':
            digits += 1
            if digits > 9:
                return -1
            n = n * 10 + (c - c'0')
            continue
        op = cigar_op_code(c)
        if op < 0 or digits == 0:
            return -1
        if n_ops == 0:
            first_op = op
            first_len = n
        last_op = op
        last_len = n
        n_ops += 1
        digits = 0
        n = 0
    if digits or n_ops == 0:
        return -1
    if (first_op == 4 and first_len >= p.min_clip) or (last_op == 4 and last_len >= p.min_clip):
        return 1
    if n_ops <= 2:
        return 0
    # pass 2: merged D runs and I operations (the string is known to be well formed)
    ref_cursor = 0
    run_len = 0
    run_end = -1
    k = 0
    n = 0
    while z[k] != 0:
        c = z[k]
        k += 1
        if c >= c'0' and c <= c'9':
            n = n * 10 + (c - c'0')
            continue
        op = cigar_op_code(c)
        if op == 2:
            if run_end >= 0 and ref_cursor - run_end <= p.merge_gap:
                run_len += n
            else:
                run_len = n
            if run_len >= p.min_cigar:
                return 1
            ref_cursor += n
            run_end = ref_cursor
        elif op == 1:
            if n >= p.min_ins:
                return 1
        elif op == 0 or op == 3 or op == 7 or op == 8:
            ref_cursor += n
        n = 0
    return 0


cdef int _mate_cigar(bam1_t *b, header, mate_cigar_feature, params,
                     ScanParams *p) except -3:
    """scan._mate_cigar_feature(rec, params): 1, 0, or -1 without a usable MC tag. The
    common form (a Z tag of ASCII text) is read here; anything else through
    ``mate_cigar_feature`` on an AlignedSegment, as in Python."""
    cdef uint8_t *t
    cdef int r
    cdef int status = find_aux(b, c'M', c'C', &t)
    if status == AUX_ABSENT:
        return -1
    if status == AUX_FOUND:
        if t[0] != c'Z':
            return -1
        r = cigar_text_feature(t + 1, p)
        if r != -2:
            return r
    return <int>mate_cigar_feature(makeAlignedSegment(b, header), params)


cdef inline int span_block(int32_t[::1] diff, int64_t start, int64_t end,
                           ScanParams *p) except -1:
    """A read block [start, end) into the ref/span difference array: +1 at the first
    grid point it spans by span_anchor on each side, -1 after the last (as Python's
    ceil and floor divisions; a negative index fails as np.bincount does)."""
    cdef int64_t lo, hi
    if end - start < 2 * p.span_anchor + 1:
        return 0
    lo = -((-(start + p.span_anchor)) // p.span_stride)
    hi = (end - 1 - p.span_anchor) // p.span_stride + 1
    if hi > p.n_span:
        hi = p.n_span
    if lo < hi:
        if lo < 0:
            raise ValueError(f"read block at {start} before the first ref/span grid point")
        diff[lo] += 1
        diff[hi] -= 1
    return 0


def scan_records(AlignmentFile af not None, contig, params, buffers, dict tids not None,
                 int64_t[::1] depth_n, double[::1] ins_sum, uint32_t[::1] ins_n,
                 int64_t[::1] allmq_n, int32_t[::1] span_diff, int32_t[::1] gap_diff,
                 mate_mapq, first_sa, mate_cigar_feature):
    """The per-record loop of scan_contig (svengers/extract/scan.py) in C.

    Iterates ``af.fetch(contig)`` with IteratorRowRegion.cnext, reads each record from
    its bam1_t and appends to ``buffers`` (scan.ScanBuffers: the same typed arrays and
    byte blobs, in the same order, as scan._scan_records_py), counts the read starts in
    ``depth_n`` and the proper pairs' template lengths in ``ins_sum`` and ``ins_n``.
    Also the all-MAPQ read starts in ``allmq_n`` (with params.count_allmq) and the
    reference tracks as grid difference arrays ``span_diff`` and ``gap_diff``.
    ``params``: scan.ScanParams. ``mate_mapq``, ``first_sa`` and ``mate_cigar_feature``
    (scan._mate_mapq, scan._first_sa, scan._mate_cigar_feature) read the MQ, SA and MC
    tags of the rare records whose tags are not in their common form, through an
    AlignedSegment. Returns ``n_reads``.
    """
    cdef ScanParams p
    p.tid = params.tid
    p.bin_size = operator.index(params.bin_size)
    p.ins_bin = operator.index(params.ins_bin)
    if p.bin_size <= 0 or p.ins_bin <= 0:
        raise ValueError("bin sizes must be positive")
    p.n_bins = depth_n.shape[0]
    p.n_ins_bins = ins_sum.shape[0]
    if ins_n.shape[0] != p.n_ins_bins:
        raise ValueError("ins_sum and ins_n differ in length")
    p.min_mapq_depth = _num(params.min_mapq_depth, "min_mapq_depth")
    p.min_mapq_ev = _num(params.min_mapq_ev, "min_mapq_ev")
    p.min_clip = _num(params.min_clip, "min_clip")
    p.min_clip_q = _num(params.min_clip_q, "min_clip_q")
    p.max_span = _num(params.max_span, "max_span")
    p.max_insert = _num(params.max_insert, "max_insert")
    p.min_ins = _num(params.min_ins, "min_ins")
    p.min_cigar = _num(params.min_cigar, "min_cigar")
    p.merge_gap = _num(params.merge_gap, "merge_gap")
    p.aux = bool(params.aux)
    p.pe_del = params.pe_del
    p.pe_dup = params.pe_dup
    p.pe_inv = params.pe_inv
    p.pe_inter = params.pe_inter
    p.sr_left = params.sr_left
    p.sr_right = params.sr_right
    p.count_allmq = bool(params.count_allmq)
    p.allmq_bin = operator.index(params.allmq_bin)
    p.n_allmq_bins = allmq_n.shape[0]
    if p.allmq_bin <= 0:
        raise ValueError("bin sizes must be positive")
    if p.count_allmq and p.n_allmq_bins != operator.index(params.n_allmq_bins):
        raise ValueError("allmq_n differs in length from params.n_allmq_bins")
    p.span_stride = operator.index(params.span_stride)
    p.span_anchor = operator.index(params.span_anchor)
    p.gap_stride = operator.index(params.gap_stride)
    if p.span_stride <= 0 or p.gap_stride <= 0 or p.span_anchor < 0:
        raise ValueError("reference-track strides must be positive, the anchor >= 0")
    p.n_span = operator.index(params.n_span)
    p.n_gap = operator.index(params.n_gap)
    if span_diff.shape[0] != p.n_span + 1 or gap_diff.shape[0] != p.n_gap + 1:
        raise ValueError("a reference-track difference array is not its grid length + 1")
    p.gap_mu = _num(params.gap_mu, "gap_mu")
    p.gap_max_dev = _num(params.gap_max_dev, "gap_max_dev")
    p.mate_rule_mc = bool(params.mate_rule_mc)
    p.mate_min_span = _num(params.mate_min_span, "mate_min_span")
    min_mapq_ev_obj = params.min_mapq_ev

    cdef array.array pe_pos1 = _typed(buffers.pe_pos1, "I", "pe_pos1")
    cdef array.array pe_pos2 = _typed(buffers.pe_pos2, "I", "pe_pos2")
    cdef array.array pe_mate_tid = _typed(buffers.pe_mate_tid, "i", "pe_mate_tid")
    cdef array.array pe_orient = _typed(buffers.pe_orient, "B", "pe_orient")
    cdef array.array pe_mapq = _typed(buffers.pe_mapq, "B", "pe_mapq")
    cdef array.array pe_strand = _typed(buffers.pe_strand, "B", "pe_strand")
    cdef array.array pe_mate_mapq = _typed(buffers.pe_mate_mapq, "B", "pe_mate_mapq")
    cdef array.array sa_pos = _typed(buffers.sa_pos, "I", "sa_pos")
    cdef array.array sa_side = _typed(buffers.sa_side, "B", "sa_side")
    cdef array.array sa_tid = _typed(buffers.sa_tid, "i", "sa_tid")
    cdef array.array sa_apos = _typed(buffers.sa_apos, "I", "sa_apos")
    cdef array.array sa_strand = _typed(buffers.sa_strand, "B", "sa_strand")
    cdef array.array sa_mapq = _typed(buffers.sa_mapq, "B", "sa_mapq")
    cdef array.array oea_pos = _typed(buffers.oea_pos, "I", "oea_pos")
    cdef array.array oea_strand = _typed(buffers.oea_strand, "B", "oea_strand")
    cdef array.array oea_mapq = _typed(buffers.oea_mapq, "B", "oea_mapq")
    cdef array.array sr_pos = _typed(buffers.sr_pos, "I", "sr_pos")
    cdef array.array sr_side = _typed(buffers.sr_side, "B", "sr_side")
    cdef array.array sr_mapq = _typed(buffers.sr_mapq, "B", "sr_mapq")
    cdef array.array sr_cliplen = _typed(buffers.sr_cliplen, "H", "sr_cliplen")
    cdef bytearray sr_blob = buffers.sr_blob
    cdef array.array sr_end = _typed(buffers.sr_end, "Q", "sr_end")
    cdef array.array cig_pos = _typed(buffers.cig_pos, "I", "cig_pos")
    cdef array.array cig_len = _typed(buffers.cig_len, "I", "cig_len")
    cdef array.array cig_end = _typed(buffers.cig_end, "I", "cig_end")
    cdef array.array cig_net = _typed(buffers.cig_net, "i", "cig_net")
    cdef array.array ins_pos = _typed(buffers.ins_pos, "I", "ins_pos")
    cdef array.array ins_len = _typed(buffers.ins_len, "I", "ins_len")
    cdef bytearray ins_blob = buffers.ins_blob
    cdef array.array ins_end = _typed(buffers.ins_end, "Q", "ins_end")
    if len(sr_end) == 0 or sr_end[len(sr_end) - 1] != len(sr_blob):
        raise ValueError("scan buffer sr_end must end with the length of sr_blob")
    if len(ins_end) == 0 or ins_end[len(ins_end) - 1] != len(ins_blob):
        raise ValueError("scan buffer ins_end must end with the length of ins_blob")

    it = af.fetch(contig)
    if not isinstance(it, IteratorRowRegion):
        raise TypeError(f"expected a region iterator from fetch, got {type(it).__name__}")
    cdef IteratorRowRegion rows = <IteratorRowRegion>it
    header = af.header

    cdef bam1_t *b
    cdef uint32_t *cigar
    cdef uint32_t n_cigar, k, op, oplen, op0, len0, opn, lenn, left, right
    cdef uint16_t flag
    cdef uint8_t mapq
    cdef int64_t pos, mate_pos, tlen, mid, span, qlen, bin_
    cdef int64_t ref_cursor, qry_cursor, run_start, run_len, run_end, run_ins, gap_ins
    cdef int32_t mate_tid
    cdef bint has_sdi, self_rev, mate_rev, featured, ends, mate_ok
    cdef int64_t read_end, block_start, block_end, lo, hi
    cdef int mate_feature
    cdef uint8_t orient
    cdef long long n_reads = 0
    cdef int ret
    cdef int paired_mate_mapped = F_PAIRED | F_MATE_UNMAPPED
    cdef int proper = F_PAIRED | F_PROPER_PAIR

    while True:
        # cnext() stores htslib's return code in .retval: >= 0 a record in .b, -1 the
        # end of the region, below -1 an error
        rows.cnext()
        ret = rows.retval
        if ret < 0:
            break
        b = rows.b
        flag = b.core.flag
        if flag & SKIP_ALWAYS:
            continue
        n_reads += 1
        if flag & F_SUPPLEMENTARY:
            continue  # counted, no depth/clip/insert/pair evidence
        mapq = b.core.qual
        pos = b.core.pos

        # ---- depth (primary only); np.bincount of pos // bin_size in Python, which
        # fails on a read start outside the contig's bins
        if mapq >= p.min_mapq_depth:
            if pos < 0 or pos // p.bin_size >= p.n_bins:
                raise ValueError(
                    f"read start {pos} outside the {p.n_bins} depth bins of {contig}"
                )
            depth_n[pos // p.bin_size] += 1
        if p.count_allmq:
            if pos < 0 or pos // p.allmq_bin >= p.n_allmq_bins:
                raise ValueError(
                    f"read start {pos} outside the {p.n_allmq_bins} all-MAPQ depth bins "
                    f"of {contig}"
                )
            allmq_n[pos // p.allmq_bin] += 1

        if mapq < p.min_mapq_ev:
            continue
        featured = False    # a row written to sr/, cig/ or cig_ins/ for this read

        # ---- split reads, CIGAR deletions and insertions, SA: records whose CIGAR has
        # a soft clip, a deletion or an insertion (the Python loop's cigarstring test)
        n_cigar = b.core.n_cigar
        if n_cigar > 0:
            cigar = bam_get_cigar(b)
            has_sdi = False
            for k in range(n_cigar):
                op = bam_cigar_op(cigar[k])
                if op == 1 or op == 2 or op == 4:
                    has_sdi = True
                    break
            if has_sdi:
                op0 = bam_cigar_op(cigar[0])
                len0 = bam_cigar_oplen(cigar[0])
                if op0 == 4 and len0 >= p.min_clip:  # leading soft clip
                    if mean_clip_qual(b, 0, len0) >= p.min_clip_q:
                        featured = True
                        push_u32(sr_pos, pos)
                        push_u8(sr_side, p.sr_left)
                        push_u8(sr_mapq, mapq)
                        push_u16(sr_cliplen, len0 if len0 < 65535 else 65535)
                        append_seq(sr_blob, sr_end, b, 0, len0)
                # CIGAR walk over records of 3+ operations: merged D runs, I operations
                # (scan._scan_records_py has the rules)
                if n_cigar > 2:
                    ref_cursor = pos
                    qry_cursor = 0
                    run_start = -1
                    run_len = 0
                    run_end = -1
                    run_ins = 0
                    gap_ins = 0
                    for k in range(n_cigar):
                        op = bam_cigar_op(cigar[k])
                        oplen = bam_cigar_oplen(cigar[k])
                        if op == 2:  # D
                            if run_start >= 0 and ref_cursor - run_end <= p.merge_gap:
                                run_len += oplen
                                run_ins += gap_ins
                            else:
                                if run_len >= p.min_cigar:
                                    featured = True
                                    push_u32(cig_pos, run_start)
                                    push_u32(cig_len, run_len)
                                    push_u32(cig_end, run_end)
                                    push_i32(cig_net, run_len - run_ins)
                                run_start = ref_cursor
                                run_len = oplen
                                run_ins = 0
                            gap_ins = 0
                            ref_cursor += oplen
                            run_end = ref_cursor
                        elif op == 1:  # I: query only
                            gap_ins += oplen
                            if oplen >= p.min_ins:
                                featured = True
                                push_u32(ins_pos, ref_cursor)
                                push_u32(ins_len, oplen)
                                append_seq(ins_blob, ins_end, b, qry_cursor,
                                           qry_cursor + oplen)
                            qry_cursor += oplen
                        elif op == 0 or op == 7 or op == 8:  # M, =, X
                            ref_cursor += oplen
                            qry_cursor += oplen
                        elif op == 3:  # N: reference only
                            ref_cursor += oplen
                        elif op == 4:  # S: query only (H, P, B: neither)
                            qry_cursor += oplen
                    if run_len >= p.min_cigar:
                        featured = True
                        push_u32(cig_pos, run_start)
                        push_u32(cig_len, run_len)
                        push_u32(cig_end, run_end)
                        push_i32(cig_net, run_len - run_ins)
                opn = bam_cigar_op(cigar[n_cigar - 1])
                lenn = bam_cigar_oplen(cigar[n_cigar - 1])
                if opn == 4 and lenn >= p.min_clip:  # trailing soft clip
                    qlen = b.core.l_qseq
                    if mean_clip_qual(b, qlen - lenn, qlen) >= p.min_clip_q:
                        featured = True
                        push_u32(sr_pos, reference_end(b))
                        push_u8(sr_side, p.sr_right)
                        push_u8(sr_mapq, mapq)
                        push_u16(sr_cliplen, lenn if lenn < 65535 else 65535)
                        append_seq(sr_blob, sr_end, b, qlen - lenn, qlen)
                # supplementary alignment (aux only), keyed by the longer clip
                if p.aux:
                    left = len0 if op0 == 4 else 0
                    right = lenn if opn == 4 else 0
                    if (left if left > right else right) >= p.min_clip:
                        _push_sa(b, header, tids, first_sa, pos, left, right, &p,
                                 sa_pos, sa_side, sa_tid, sa_apos, sa_strand, sa_mapq)

        # ---- reference reads (ref/span): the aligned blocks of a read without a recorded
        # feature, split at D/N >= min_cigar and I >= min_ins; read_end (position plus
        # the CIGAR's reference length) for ref/gap, -1 = not counted
        read_end = -1
        if n_cigar > 0 and not featured:
            cigar = bam_get_cigar(b)
            ref_cursor = pos
            block_start = -1
            block_end = -1
            for k in range(n_cigar):
                op = bam_cigar_op(cigar[k])
                oplen = bam_cigar_oplen(cigar[k])
                if op == 0 or op == 7 or op == 8:   # M, =, X
                    if block_start < 0:
                        block_start = ref_cursor
                    ref_cursor += oplen
                    block_end = ref_cursor
                    continue
                if op == 2 or op == 3:              # D, N
                    ends = oplen >= p.min_cigar
                    ref_cursor += oplen
                elif op == 1:                       # I
                    ends = oplen >= p.min_ins
                else:                               # S, H, P, B
                    continue
                if ends and block_start >= 0:
                    span_block(span_diff, block_start, block_end, &p)
                    block_start = -1
            if block_start >= 0:
                span_block(span_diff, block_start, block_end, &p)
            read_end = ref_cursor

        # ---- local insert-size track (proper pairs, leftmost read); np.add.at at
        # (pos + tlen // 2) // ins_bin in Python, which fails outside the track
        if (flag & proper) == proper:
            tlen = b.core.isize
            if 0 < tlen < 100_000:
                mid = pos + tlen // 2
                if mid < 0 or mid // p.ins_bin >= p.n_ins_bins:
                    raise IndexError(
                        f"template midpoint {mid} outside the {p.n_ins_bins} insert-size "
                        f"bins of {contig}"
                    )
                bin_ = mid // p.ins_bin
                ins_sum[bin_] += <double>tlen
                ins_n[bin_] += 1

        # ---- one end anchored: paired, mate unmapped
        if (flag & paired_mate_mapped) == paired_mate_mapped:
            push_u32(oea_pos, pos)
            push_u8(oea_strand, (flag >> 4) & 1)
            push_u8(oea_mapq, mapq)
            continue

        # ---- discordant pairs (record once, from the leftmost read)
        if (flag & paired_mate_mapped) != F_PAIRED:
            continue
        mate_tid = b.core.mtid
        mate_pos = b.core.mpos
        if mate_tid != p.tid:
            if p.tid < mate_tid:  # record the pair once, from the lower tid
                push_u32(pe_pos1, pos)
                push_u32(pe_pos2, mate_pos)
                push_i32(pe_mate_tid, mate_tid)
                push_u8(pe_orient, p.pe_inter)
                push_u8(pe_mapq, mapq)
                push_u8(pe_strand, (flag >> 4) & 3)
                if p.aux:
                    _push_mate_mapq(b, header, mate_mapq, pe_mate_mapq)
            continue
        if pos > mate_pos or (pos == mate_pos and flag & F_REVERSE):
            continue  # rightmost read of the pair: already recorded
        # ---- reference pairs (ref/gap): a concordant FR pair, from its leftmost read
        if (read_end >= 0 and (flag & (F_REVERSE | F_MATE_REVERSE)) == F_MATE_REVERSE
                and fabs(<double>b.core.isize - p.gap_mu) <= p.gap_max_dev):
            if p.mate_rule_mc:
                mate_ok = _mate_mapq_ok(b, header, mate_mapq, p.min_mapq_ev, min_mapq_ev_obj)
                if mate_ok:
                    mate_feature = _mate_cigar(b, header, mate_cigar_feature, params, &p)
                    if mate_feature < 0:     # no usable MC tag: the span rule
                        mate_ok = <double>(pos + b.core.isize - mate_pos) > p.mate_min_span
                    else:
                        mate_ok = mate_feature == 0
            else:
                mate_ok = <double>(pos + b.core.isize - mate_pos) > p.mate_min_span
            if mate_ok:
                lo = -((-read_end) // p.gap_stride)
                hi = -((-mate_pos) // p.gap_stride)
                if hi > p.n_gap:
                    hi = p.n_gap
                if lo < hi:
                    if lo < 0:
                        raise ValueError(f"read end {read_end} before the first ref/gap "
                                         "grid point")
                    gap_diff[lo] += 1
                    gap_diff[hi] -= 1
        span = mate_pos - pos
        if span > p.max_span:
            continue
        self_rev = (flag & F_REVERSE) != 0
        mate_rev = (flag & F_MATE_REVERSE) != 0
        if self_rev == mate_rev:
            orient = p.pe_inv
        elif self_rev and not mate_rev:
            orient = p.pe_dup  # everted: leftmost read is reverse (tandem dup)
        else:
            # normal orientation, stretched: the fragment (TLEN, what the insert model
            # is fitted on; the start-to-start span when TLEN is 0) beyond the model
            tlen = b.core.isize
            if tlen < 0:
                tlen = -tlen
            if (tlen if tlen != 0 else span) <= p.max_insert:
                continue  # concordant
            orient = p.pe_del
        push_u32(pe_pos1, pos)
        push_u32(pe_pos2, mate_pos)
        push_i32(pe_mate_tid, mate_tid)
        push_u8(pe_orient, orient)
        push_u8(pe_mapq, mapq)
        push_u8(pe_strand, (flag >> 4) & 3)
        if p.aux:
            _push_mate_mapq(b, header, mate_mapq, pe_mate_mapq)

    if ret < -1:
        raise OSError(f"error {ret} reading {contig} from {af.filename!r} (truncated file?)")
    return n_reads
