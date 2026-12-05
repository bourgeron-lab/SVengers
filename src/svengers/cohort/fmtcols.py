"""FORMAT columns of the cohort VCF for a block of sites at once.

`cohort-filter` used to set GT/GQ/CN/RD/PE/SR/RQ/FT sample by sample on a
pysam record (~6 ms a record at 2,670 samples, most of the stage). This
module writes the same text from the block's (sites x samples) arrays in a
numba kernel. What htslib writes, and so what this reproduces:

- GT comes first, then the other keys in the order they were first set
  while the samples were filled in turn (each sample sets FT, GT, GQ, CN,
  RD, PE, SR, RQ, skipping the absent ones): a key absent from the first
  called sample comes after RQ;
- a key absent from a sample is '.', and a no-call is './.' (GT is set for
  every sample, FT for every sample of a record that has it);
- floats as htslib's ``kputd``, which is ``%g`` of the float32 value in
  [1e-4, 1e6) (checked against pysam on 430,000 values); other magnitudes,
  never met in a copy ratio, are rendered by pysam itself.
"""

from __future__ import annotations

import numpy as np

try:
    from numba import njit
except ImportError:  # pragma: no cover - numba is a hard dependency
    def njit(*args, **kwargs):
        if args and callable(args[0]):
            return args[0]
        return lambda f: f

KEYS = ("GT", "FT", "GQ", "CN", "RD", "PE", "SR", "RQ")
K_GT, K_FT, K_GQ, K_CN, K_RD, K_PE, K_SR, K_RQ = range(8)
# FT values (int8 per sample): -1 the record has no FT
FT_MISSING, FT_PASS, FT_WEAK = 0, 1, 2

# the order a sample sets its keys in (metrics._write_chunk used to): FT, GT, GQ, ...
_RANK = np.array([1, 0, 2, 3, 4, 5, 6, 7], dtype=np.int64)   # by key code

_FT_TEXT = (b".", b"PASS", b"WeakSupport")


@njit(cache=True)
def key_order(nalt, cn, rdi, rq, has_ft, order, nkeys):  # pragma: no cover - numba
    """Per record (row): the FORMAT keys in htslib's order (codes of KEYS)."""
    n_rec, n_s = nalt.shape
    first = np.empty(8, dtype=np.int64)
    for j in range(n_rec):
        big = n_s + 1
        for k in range(8):
            first[k] = big
        first[K_FT] = 0 if has_ft[j] else big
        for s in range(n_s):
            if nalt[j, s] >= 0:
                if first[K_GQ] == big:
                    first[K_GQ] = s
                    first[K_PE] = s
                    first[K_SR] = s
                if first[K_CN] == big and cn[j, s] >= 0:
                    first[K_CN] = s
                if first[K_RD] == big and rdi[j, s] >= 0:
                    first[K_RD] = s
                if first[K_RQ] == big and rq[j, s] >= 0:
                    first[K_RQ] = s
                if first[K_CN] < big and first[K_RD] < big and first[K_RQ] < big:
                    break
        order[j, 0] = K_GT
        m = 1
        # selection by (first sample, rank in the sample); 7 keys at most
        used = np.zeros(8, dtype=np.bool_)
        while True:
            best = -1
            best_v = 0
            for k in range(1, 8):
                if used[k] or first[k] == big:
                    continue
                v = first[k] * 8 + (1 if k == K_FT else k)
                if best < 0 or v < best_v:
                    best, best_v = k, v
            if best < 0:
                break
            used[best] = True
            order[j, m] = best
            m += 1
        nkeys[j] = m


@njit(cache=True)
def _put_int(out, p, v):  # pragma: no cover - numba
    if v < 0:
        out[p] = 45   # '-'
        p += 1
        v = -v
    if v == 0:
        out[p] = 48
        return p + 1
    n = 0
    t = v
    while t > 0:
        n += 1
        t //= 10
    q = p + n
    while v > 0:
        q -= 1
        out[q] = 48 + v % 10
        v //= 10
    return p + n


@njit(cache=True)
def _put(out, p, src, a, b):  # pragma: no cover - numba
    for k in range(a, b):
        out[p] = src[k]
        p += 1
    return p


@njit(cache=True)
def render(j0, j1, order, nkeys, nalt, gq, cn, rdi, pe, sr, rq, ft,
           rd_bytes, rd_off, ft_bytes, ft_off, gtp, out, ends):  # pragma: no cover - numba
    """The sample columns of records [j0, j1) ('\\tS1\\tS2...', no newline)
    into ``out``; ``ends[j - j0]``: end offset of record j. ``gtp``: ploidy of each
    GT (1: haploid, '0' / '1' / '.'; 0: no copy, '.'), else diploid."""
    n_s = nalt.shape[1]
    p = 0
    for j in range(j0, j1):
        nk = nkeys[j]
        for s in range(n_s):
            out[p] = 9
            p += 1
            a = nalt[j, s]
            for k in range(nk):
                if k:
                    out[p] = 58   # ':'
                    p += 1
                key = order[j, k]
                if key == K_GT and gtp[j, s] <= 1:
                    if a < 0:
                        out[p] = 46
                    else:
                        out[p] = 49 if a > 0 else 48
                    p += 1
                elif key == K_GT:
                    if a < 0:
                        out[p] = 46
                        out[p + 1] = 47
                        out[p + 2] = 46
                    else:
                        out[p] = 49 if a == 2 else 48
                        out[p + 1] = 47
                        out[p + 2] = 48 if a == 0 else 49
                    p += 3
                elif key == K_FT:
                    f = ft[j, s]
                    p = _put(out, p, ft_bytes, ft_off[f], ft_off[f + 1])
                elif a < 0:
                    out[p] = 46
                    p += 1
                elif key == K_GQ:
                    p = _put_int(out, p, np.int64(gq[j, s]))
                elif key == K_CN:
                    if cn[j, s] >= 0:
                        p = _put_int(out, p, np.int64(cn[j, s]))
                    else:
                        out[p] = 46
                        p += 1
                elif key == K_RD:
                    r = rdi[j, s]
                    if r >= 0:
                        p = _put(out, p, rd_bytes, rd_off[r], rd_off[r + 1])
                    else:
                        out[p] = 46
                        p += 1
                elif key == K_PE:
                    p = _put_int(out, p, np.int64(pe[j, s]))
                elif key == K_SR:
                    p = _put_int(out, p, np.int64(sr[j, s]))
                else:   # K_RQ
                    if rq[j, s] >= 0:
                        p = _put_int(out, p, np.int64(rq[j, s]))
                    else:
                        out[p] = 46
                        p += 1
        ends[j - j0] = p
    return p


def format_float(v: float) -> str:
    """A float32 FORMAT value as htslib writes it."""
    if v == 0 or (1e-4 <= abs(v) < 1e6):
        return "%g" % v
    return _htslib_float(v)


_FLOAT_HDR = None


def _htslib_float(v: float) -> str:
    global _FLOAT_HDR
    import pysam

    if _FLOAT_HDR is None:
        h = pysam.VariantHeader()
        h.contigs.add("c", length=10)
        h.formats.add("RD", "1", "Float", "x")
        h.add_sample("s")
        _FLOAT_HDR = h
    r = _FLOAT_HDR.new_record(contig="c", start=0, stop=1, alleles=("N", "<DEL>"))
    r.samples["s"]["RD"] = float(v)
    return str(r).rstrip("\n").split("\t")[-1]


def _tokens(texts: list[bytes]) -> tuple[np.ndarray, np.ndarray]:
    off = np.zeros(len(texts) + 1, dtype=np.int64)
    off[1:] = np.cumsum([len(t) for t in texts])
    data = np.frombuffer(b"".join(texts), dtype=np.uint8) if texts else np.zeros(0, np.uint8)
    return data, off


FT_BYTES, FT_OFF = _tokens(list(_FT_TEXT))


_GRID_MAX = 1 << 20   # copy ratios on the 4-decimal grid up to ~105


def _rd_tokens(nalt: np.ndarray, rd: np.ndarray) -> tuple[np.ndarray, list[bytes]]:
    """Index of each called sample's RD text in the block's token list (-1:
    no RD), and the tokens. The genotyper rounds RD to 4 decimals: such
    values are indexed through their integer k = RD x 10000 (one pass, no
    sort of millions of floats); any other value through np.unique."""
    rdi = np.full(nalt.shape, -1, dtype=np.int32)
    valid = (nalt >= 0) & ~np.isnan(rd)
    if not valid.any():
        return rdi, []
    v = rd[valid]
    k = np.rint(v.astype(np.float64) * 1e4)
    grid = (k >= 0) & (k < _GRID_MAX) & ~np.signbit(v)   # -0.0 is written '-0'
    grid[grid] = (k[grid] / 1e4).astype(np.float32) == v[grid]
    ki = k[grid].astype(np.int64)
    present = np.zeros(_GRID_MAX, dtype=bool)
    present[ki] = True
    uniq_k = np.flatnonzero(present)
    rank = np.cumsum(present, dtype=np.int64) - 1
    idx = np.empty(len(v), dtype=np.int32)
    idx[grid] = rank[ki]
    texts = [format_float(float(np.float32(x / 1e4))).encode() for x in uniq_k]
    if not grid.all():
        uniq, inv = np.unique(v[~grid], return_inverse=True)
        idx[~grid] = len(texts) + inv.astype(np.int32)
        texts += [format_float(float(x)).encode() for x in uniq]
    rdi[valid] = idx
    return rdi, texts


class BlockFormatter:
    """FORMAT column text of a block of records (rows) x samples (columns).

    Arrays (rows x samples): nalt/gq/cn/rq int8, rd float32, pe/sr uint16,
    ft int8 (FT code, any value where ``has_ft`` is False)."""

    def __init__(self, nalt, gq, cn, rd, pe, sr, rq, ft, has_ft, gtp=None):
        self.nalt, self.gq, self.cn, self.pe, self.sr, self.rq = nalt, gq, cn, pe, sr, rq
        self.ft = ft
        self.gtp = (np.full(nalt.shape, 2, dtype=np.int8) if gtp is None
                    else np.ascontiguousarray(gtp, dtype=np.int8))
        n_rec = nalt.shape[0]
        self.rdi, texts = _rd_tokens(nalt, rd)
        self.rd_bytes, self.rd_off = _tokens(texts)
        self.rd_max = max((len(t) for t in texts), default=1)
        self.order = np.zeros((n_rec, 8), dtype=np.int8)
        self.nkeys = np.zeros(n_rec, dtype=np.int64)
        key_order(nalt, cn, self.rdi, rq, np.asarray(has_ft, dtype=np.bool_),
                  self.order, self.nkeys)

    def keys(self, j: int) -> str:
        return ":".join(KEYS[k] for k in self.order[j, : self.nkeys[j]])

    def samples(self, j0: int, j1: int) -> tuple[np.ndarray, np.ndarray]:
        """(bytes, end offsets) of the sample columns of records [j0, j1)."""
        n_s = self.nalt.shape[1]
        out = np.empty((j1 - j0) * n_s * (44 + self.rd_max), dtype=np.uint8)
        ends = np.zeros(j1 - j0, dtype=np.int64)
        n = render(j0, j1, self.order, self.nkeys, self.nalt, self.gq, self.cn, self.rdi,
                   self.pe, self.sr, self.rq, self.ft, self.rd_bytes, self.rd_off,
                   FT_BYTES, FT_OFF, self.gtp, out, ends)
        return out[:n], ends


def warm_up() -> None:
    """Compile the kernels once (in the parent, before the workers fork)."""
    a = np.zeros((1, 1), dtype=np.int8)
    u = np.zeros((1, 1), dtype=np.uint16)
    f = BlockFormatter(a, a, a, np.zeros((1, 1), np.float32), u, u, a, a, np.zeros(1, bool), a)
    f.samples(0, 1)
