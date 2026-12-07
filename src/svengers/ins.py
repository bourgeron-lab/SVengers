"""Insertion calling from the evidence store (no CRAM).

An insertion of S bases at position P (between ref[P-1] and ref[P]) leaves two clip
pileups: reads from the left flank aligned up to P and clipped on their RIGHT (the
clip starts with the inserted bases), reads from the right flank aligned from P and
clipped on their LEFT (the clip ends with them). With a target-site duplication of t
bases the right pileup sits t bases after the left one; in a repeat (an expansion)
the left clips gather at the repeat's left end and the right clips at its right end.

Candidates: a pileup of >= MIN_CLIPS left clips (MAPQ >= MIN_MAPQ, positions within
CLUSTER_GAP of each other) at a, and the first pileup of >= MIN_CLIPS right clips at b,
a - LEFT_SLACK <= b <= a + MAX_GAP. Each is then checked, cheapest first:

- allele fraction: clipped reads / (clipped reads + 2 x reference reads spanning the
  pileups, store track ref/span; each read crossing an insertion clips once, on one
  side, while a reference read spans both); median 0.26 at true insertions, 0.15 at
  other candidates (HG002);
- agreement: on each side, the share of clips (>= MIN_CLIP_LEN bases, at most CAP)
  sharing >= 2 13-mers with another clip of that side. A real insertion's reads carry
  the same inserted bases, noise clips do not;
- length: a clip that rejoins the reference (a 13-mer unique within REJOIN_WIN bp of the
  pileup, found within REJOIN_TOL bp of it) gives the inserted length; otherwise the
  longest clip is a lower bound (INFO/INS_LEN_MIN), unless the clips map to the AluY
  consensus (alu_length, INFO/INS_LEN_ALU; sizing only, mobile elements are MEGAnE's).
  Shorter than MIN_LEN: a small insertion, not reported (most agreeing candidates are
  real 10-49 bp insertions).

HG002 (GIAB v5.0q, 17,377 insertions >= 50 bp in the benchmark regions; a call is right
within 50 bp of one): agreement + length + AF >= 0.25 within 100 bp, precision 0.61,
recall 0.19 (novel sequence 0.46, tandem copies 0.08: those are duplications of the
flanking sequence, plan item 5.2). Hard filters only, no trained model.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from .extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP
from .genotype.clipverify import encode
from .sexes import written_gt
from .vcfout import new_header, ref_base

logger = logging.getLogger(__name__)

KM = 13                 # k-mer of the agreement and rejoin tests
MIN_MAPQ = 20           # clips counted
CLUSTER_GAP = 5         # clips of one pileup: positions this close to the previous one
MIN_CLIPS = 2           # clips of a pileup
MIN_CLIP_LEN = 15       # clips compared (agreement, length)
CAP = 30                # clips compared per side
REJOIN_CLIPS = 15       # clips searched for a rejoin per side
LEFT_SLACK = 10         # the right pileup may sit this far before the left one
MAX_GAP = 100           # ... and this far after it (HG002: 1 kb adds recall 0.015 at precision -0.06)
AGREE_MIN = 0.6         # clip agreement on both sides
MIN_LEN = 50            # inserted length (lower bound from a clip)
REJOIN_MIN = 45         # inserted length from rejoining clips (they read a few bases short)
MIN_REJOIN = 2          # rejoining clips for a measured length
REJOIN_WIN = 200        # 13-mers unique within this window around a pileup
REJOIN_TOL = 40         # a rejoining 13-mer sits this close to the pileup
SPAN_PAD = 20           # reference reads counted over [a - SPAN_PAD, b + SPAN_PAD]
AF_KEEP = 0.15          # candidates below this allele fraction are not written
AF_MIN = 0.25           # PASS from this allele fraction (InsLowAF below)
MEASURE_TOL = 10        # forced genotyping: left clips this close to the site
# genotype: clipped reads ~ BetaBinomial(clipped + 2 x spanning, p, overdispersion RHO) with p by genotype.
# HG002 true insertions: AF median 0.44 at 0/1 (quartiles 0.33-0.72), 0.85 at 1/1 (0.57-1.0); these values
# give the best genotype concordance (0.73; binomial 0.30/0.85: 0.70) and GQs that are not overconfident
P_NOISE, P_HET, P_HOM, RHO = 0.03, 0.50, 0.95, 0.10
# Alu insertions are ~300 bp, longer than the clips (75-100 bp): their length is a lower bound unless
# the clips are mapped to the Alu consensus (alu_length). AluY, Dfam DF000000002.4 (release 4.0, CC0;
# Storer et al., Mob DNA 2021), 311 bp with its poly-A tail
ALUY = ("GGCCGGGCGCGGTGGCTCACGCCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGCGGATCACGAGGTCAGGAGATCGAGACCATCCTGGCTAACACGGTGAAACCCCGTCTCTACTAA"
        "AAATACAAAAAATTAGCCGGGCGTGGTGGCGGGCGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGCAGGAGAATGGCGTGAACCCGGGAGGCGGAGCTTGCAGTGAGCCGAGATCGCGC"
        "CACTGCACTCCAGCCTGGGCGACAGAGCGAGACTCCGTCTCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA")
ALU_MIN_HITS = 3        # 13-mers of a clip on one diagonal of the consensus
ALU_POLYA = 20          # poly-A length when no clip measures it (HG002 median 19)
ALU_POLYA_MIN = -10     # a measured poly-A shorter than this: the clips do not fit an Alu

_POW = 4 ** np.arange(KM - 1, -1, -1, dtype=np.int64)


@dataclass
class Insertion:
    contig: str
    pos: int                # 0-based insertion point: the inserted bases come before ref[pos]
    gap: int = 0            # right pileup - left pileup (target-site duplication, repeat)
    n_l: int = 0            # left clips (right-flank reads)
    n_r: int = 0            # right clips (left-flank reads)
    agree_l: float = 0.0
    agree_r: float = 0.0
    length: int = 0
    length_min: bool = False   # length is a lower bound (longest clip), not a rejoin
    length_alu: bool = False   # length from the clips mapped to the Alu consensus (alu_length)
    n_rejoin: int = 0
    span: float = 0.0       # reference reads spanning the pileups
    af: float = 0.0
    mapq: float = 0.0
    filters: list[str] = field(default_factory=list)
    gt: str = "0/1"
    gq: int = 0

    @property
    def support(self) -> int:
        return self.n_l + self.n_r


def kmers(x: np.ndarray) -> set[int]:
    """2-bit-packed 13-mers of an encoded sequence (windows with N left out)."""
    if len(x) < KM:
        return set()
    w = np.lib.stride_tricks.sliding_window_view(x, KM)
    w = w[(w < 4).all(axis=1)].astype(np.int64)
    return set((w * _POW).sum(axis=1).tolist())


def agreement(sets: list[set[int]]) -> float:
    """Share of clips sharing >= 2 13-mers with another clip of the same side (0 below two clips)."""
    if len(sets) < 2:
        return 0.0
    ok = sum(any(len(a & b) >= 2 for j, b in enumerate(sets) if j != i) for i, a in enumerate(sets))
    return ok / len(sets)


def kmer_index(ref: np.ndarray, lo: int, hi: int) -> dict[int, int]:
    """{13-mer: position} of the 13-mers of ref[lo:hi) found there once (repeats give false lengths)."""
    lo = max(lo, 0)
    seg = ref[lo:hi]
    if len(seg) < KM:
        return {}
    w = np.lib.stride_tricks.sliding_window_view(seg, KM).astype(np.int64)
    good = (w < 4).all(axis=1)
    v = (w * _POW).sum(axis=1)
    vals, first, n = np.unique(v[good], return_index=True, return_counts=True)
    pos = np.flatnonzero(good)[first] + lo
    return {int(k): int(p) for k, p, c in zip(vals, pos, n, strict=True) if c == 1}


def rejoin(clip: np.ndarray, p: int, idx: dict[int, int], right: bool) -> int:
    """Inserted length at which a clip rejoins the reference near its pileup p, or -1.

    Right clip (junction at its start): inserted bases, then ref[p + d...]; its first 13-mer
    found at x (|x - p| <= REJOIN_TOL), at clip offset o, gives o - (x - p). Left clip
    (junction at its end): mirrored."""
    n = len(clip)
    if n < KM:
        return -1
    w = np.lib.stride_tricks.sliding_window_view(clip, KM).astype(np.int64)
    v = (w * _POW).sum(axis=1)
    order = range(len(v)) if right else range(len(v) - 1, -1, -1)
    for o in order:
        x = idx.get(int(v[o]))
        if x is None or abs(x - p) > REJOIN_TOL:
            continue
        if right:
            return o - (x - p)
        return (n - (o + KM)) - (p - (x + KM))
    return -1


_ALU: dict = {}


def _alu_index() -> dict:
    """{strand: {13-mer: consensus position}}: 13-mers found once in the AluY body (poly-A left out),
    forward ("+") and on the reverse complement ("-", positions on the reverse complement)."""
    if not _ALU:
        f = encode(ALUY)
        r = np.where(f < 4, 3 - f, 4)[::-1].copy()
        body = len(ALUY.rstrip("A"))
        for s, x, ok in (("+", f, lambda i: i + KM <= body), ("-", r, lambda i: i >= len(ALUY) - body)):
            v = (np.lib.stride_tricks.sliding_window_view(x, KM).astype(np.int64) * _POW).sum(axis=1)
            vals, n = np.unique(v, return_counts=True)
            once = set(vals[n == 1].tolist())
            _ALU[s] = {int(k): i for i, k in enumerate(v.tolist()) if k in once and ok(i)}
    return _ALU


def _alu_diagonals(clip: np.ndarray) -> dict[str, int]:
    """{strand: diagonal (consensus position - clip offset)} of a clip with >= ALU_MIN_HITS 13-mers
    within 2 of the median diagonal."""
    if len(clip) < KM:
        return {}
    v = (np.lib.stride_tricks.sliding_window_view(clip, KM).astype(np.int64) * _POW).sum(axis=1).tolist()
    out = {}
    for s, idx in _alu_index().items():
        d = np.array([idx[x] - k for k, x in enumerate(v) if x in idx], dtype=np.int64)
        if len(d) >= ALU_MIN_HITS:
            m = int(np.median(d))
            if np.count_nonzero(np.abs(d - m) <= 2) >= ALU_MIN_HITS:
                out[s] = m
    return out


def alu_length(right: list[tuple[np.ndarray, int]], left: list[tuple[np.ndarray, int]]) -> int:
    """Inserted length of an Alu from its clips, or -1 (the clips do not map to the consensus, or
    not the side carrying its 5' end).

    ``right``: (clip, t) of left-flank reads, the clip starting at insertion offset t (pileup position
    - b); ``left``: (clip, u) of right-flank reads, the clip ending u bases before the insertion's end
    (a - pileup position). The strand most clips map to orients the Alu. The side reading its 5' end
    gives the 5' truncation s5 (young Alus are mostly full length), the side reading its 3' end the
    poly-A length pa (ALU_POLYA if no clip there maps); length = body - s5 + pa, the target-site
    duplication not included. HG002, calls near a 280-350 bp insertion of the truth: median 1.00 of
    the true length, all within 0.7 of it, against 2 % for the longest clip."""
    dr = [(_alu_diagonals(c), len(c), t) for c, t in right]
    dl = [(_alu_diagonals(c), len(c), u) for c, u in left]
    votes = {s: sum(s in d for d, _, _ in dr + dl) for s in "+-"}
    if not max(votes.values()):
        return -1
    n_alu, body = len(ALUY), len(ALUY.rstrip("A"))
    if votes["+"] >= votes["-"]:   # Alu as in the consensus: 5' end in the right clips, poly-A in the left ones
        v5 = [d["+"] - t for d, _, t in dr if "+" in d]
        v3 = [n + u + d["+"] - body for d, n, u in dl if "+" in d]
    else:                          # reverse complement: poly-T in the right clips, 5' end in the left ones
        v3 = [n_alu - body - d["-"] + t for d, _, t in dr if "-" in d]
        v5 = [n_alu - n - u - d["-"] for d, n, u in dl if "-" in d]
    if not v5:
        return -1
    s5 = max(int(np.median(v5)), 0)
    pa = int(np.median(v3)) if v3 else ALU_POLYA
    if pa < ALU_POLYA_MIN:
        return -1
    return body - s5 + (pa if pa >= 0 else ALU_POLYA)


def _pileups(pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(start, end) index ranges of the pileups of sorted positions (gaps > CLUSTER_GAP split them)."""
    if not len(pos):
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    s = np.r_[0, np.flatnonzero(np.diff(pos) > CLUSTER_GAP) + 1]
    e = np.r_[s[1:], len(pos)]
    return s, e


class ContigEvidence:
    """One contig's clips (MAPQ >= MIN_MAPQ, with sequences) and reference-read counts, loaded once."""

    def __init__(self, store, contig: str):
        self.ok = store.has_contig(contig)
        self.pos = np.zeros(0, np.int64)
        self.side = np.zeros(0, np.int8)
        self.mapq = np.zeros(0, np.int64)
        self.off = np.zeros(1, np.int64)
        self.seq = np.zeros(0, np.uint8)
        self.span_pos = self.span_n = None
        self.span_default = 0.0
        if not self.ok:
            return
        g = store.root[contig]
        if "sr" in g:
            sr = g["sr"]
            pos = np.asarray(sr["pos"][:]).astype(np.int64)
            keep = np.flatnonzero(np.asarray(sr["mapq"][:]) >= MIN_MAPQ)
            self.pos = pos[keep]
            self.side = np.asarray(sr["side"][:])[keep]
            self.mapq = np.asarray(sr["mapq"][:])[keep].astype(np.int64)
            try:
                off = np.asarray(sr["seq_offset"][:]).astype(np.int64)
                self.seq = encode(np.asarray(sr["seq_blob"][:]))
                self.start_off, self.end_off = off[keep], off[keep + 1]
            except KeyError:   # schema 0.1: no clip sequences
                self.start_off = self.end_off = np.zeros(len(keep), np.int64)
        sp = store.ref_span(contig)
        if sp is not None:
            self.span_pos = sp["pos"].astype(np.int64)
            self.span_n = sp["count"].astype(float)
        else:   # before schema 0.8: reads spanning a point by 25 bp on both sides, from the coverage
            cov = float(store.meta.get("coverage", 0) or 0)
            rl = float(store.read_length or 150.0)
            self.span_default = cov * max(rl - 50.0, 1.0) / rl

    def clip(self, i: int) -> np.ndarray:
        return self.seq[self.start_off[i]:self.end_off[i]]

    def span(self, lo: int, hi: int) -> float:
        """Median reference reads spanning the grid points in [lo, hi]."""
        if self.span_pos is None:
            return self.span_default
        u, v = np.searchsorted(self.span_pos, [lo, hi + 1])
        if v <= u:   # window between two grid points: the nearest one
            u = min(max(int(np.searchsorted(self.span_pos, lo)), 0), len(self.span_pos) - 1)
            v = u + 1
        return float(np.median(self.span_n[u:v])) if len(self.span_pos) else 0.0


def allele_fraction(n_clips: int, span: float) -> float:
    return n_clips / (n_clips + 2 * span) if n_clips + span > 0 else 0.0


def scan_contig(ev: ContigEvidence, contig: str, ref: np.ndarray) -> list[Insertion]:
    """Insertions of one contig (written candidates: agreement, length and AF >= AF_KEEP)."""
    if not ev.ok or not len(ev.pos):
        return []
    li = np.flatnonzero(ev.side == SR_LEFT_CLIP)
    ri = np.flatnonzero(ev.side == SR_RIGHT_CLIP)
    lpos, rpos = ev.pos[li], ev.pos[ri]
    ls, le = _pileups(lpos)
    rs, re_ = _pileups(rpos)
    big = (re_ - rs) >= MIN_CLIPS
    rs, re_ = rs[big], re_[big]
    r_first = rpos[rs] if len(rs) else np.zeros(0, np.int64)
    calls: dict[int, Insertion] = {}   # by right pileup: one call each
    for s0, e0 in zip(ls, le, strict=True):
        if e0 - s0 < MIN_CLIPS:
            continue
        a = int(np.median(lpos[s0:e0]))
        j = int(np.searchsorted(r_first, a - LEFT_SLACK))
        if j >= len(r_first) or r_first[j] > a + MAX_GAP:
            continue
        b = int(np.median(rpos[rs[j]:re_[j]]))
        n_l, n_r = int(e0 - s0), int(re_[j] - rs[j])
        span = ev.span(min(a, b) - SPAN_PAD, max(a, b) + SPAN_PAD)
        af = allele_fraction(n_l + n_r, span)
        if af < AF_KEEP:
            continue
        Li = [i for i in li[s0:e0][:CAP] if len(ev.clip(i)) >= MIN_CLIP_LEN]
        Ri = [i for i in ri[rs[j]:re_[j]][:CAP] if len(ev.clip(i)) >= MIN_CLIP_LEN]
        L_, R_ = [ev.clip(i) for i in Li], [ev.clip(i) for i in Ri]
        if len(L_) < MIN_CLIPS or len(R_) < MIN_CLIPS:
            continue
        agree_l, agree_r = agreement([kmers(c) for c in L_]), agreement([kmers(c) for c in R_])
        if min(agree_l, agree_r) < AGREE_MIN:
            continue
        ia = kmer_index(ref, a - REJOIN_WIN, a + REJOIN_WIN)
        ib = ia if a == b else kmer_index(ref, b - REJOIN_WIN, b + REJOIN_WIN)
        rj = [rejoin(c, b, ib, True) for c in R_[:REJOIN_CLIPS]] + [rejoin(c, a, ia, False) for c in L_[:REJOIN_CLIPS]]
        lens = [len(c) for c in R_[:REJOIN_CLIPS]] + [len(c) for c in L_[:REJOIN_CLIPS]]
        hits = [t for t in rj if t >= 1]
        if len(hits) >= MIN_REJOIN:
            length, length_min = int(round(float(np.median(hits)))), False
            if length < REJOIN_MIN:
                continue
        else:
            length, length_min = max((n for t, n in zip(rj, lens, strict=True) if t < 1), default=0), True
            if length < MIN_LEN:
                continue
        length_alu = False
        if length_min:   # longer than the clips: an Alu's length from the consensus
            n_alu = alu_length([(ev.clip(i), int(ev.pos[i]) - b) for i in Ri],
                               [(ev.clip(i), a - int(ev.pos[i])) for i in Li])
            if n_alu >= 0 and n_alu + b - a > length:
                length, length_min, length_alu = n_alu + b - a, False, True
        mq = np.r_[ev.mapq[li[s0:e0]], ev.mapq[ri[rs[j]:re_[j]]]]
        call = Insertion(contig, min(a, b), gap=b - a, n_l=n_l, n_r=n_r,
                         agree_l=round(agree_l, 3), agree_r=round(agree_r, 3), length=length,
                         length_min=length_min, length_alu=length_alu, n_rejoin=len(hits), span=span, af=af,
                         mapq=float(np.mean(mq)))
        prev = calls.get(j)
        if prev is None or call.support > prev.support:
            calls[j] = call
    return sorted(calls.values(), key=lambda c: c.pos)


def measure(ev: ContigEvidence, pos: int) -> dict:
    """Evidence for an insertion at ``pos`` in one sample (forced genotyping at cohort sites): left
    clips within MEASURE_TOL of it, the largest right-clip pileup in [pos - MEASURE_TOL, pos + MAX_GAP],
    and the reference reads spanning them."""
    out = {"n_l": 0, "n_r": 0, "span": 0.0}
    if not ev.ok:
        return out
    i, j = np.searchsorted(ev.pos, [pos - MEASURE_TOL, pos + MAX_GAP + 1])
    p, s = ev.pos[i:j], ev.side[i:j]
    lp = p[s == SR_LEFT_CLIP]
    out["n_l"] = int(np.count_nonzero(np.abs(lp - pos) <= MEASURE_TOL))
    rp = p[s == SR_RIGHT_CLIP]
    b = pos
    if len(rp):
        lo = np.searchsorted(rp, rp - CLUSTER_GAP)
        hi = np.searchsorted(rp, rp + CLUSTER_GAP, "right")
        k = int(np.argmax(hi - lo))
        out["n_r"] = int(hi[k] - lo[k])
        b = int(rp[k])
    out["span"] = ev.span(min(pos, b) - SPAN_PAD, max(pos, b) + SPAN_PAD)
    return out


def _phred(p_wrong: float) -> int:
    return int(min(99, round(-10 * np.log10(max(p_wrong, 1e-10)))))


def genotype(ev: dict, carrier: bool = False) -> tuple[str, int, int, float]:
    """(GT, GQ, RQ, AF) of one sample at an insertion: clipped reads n out of n + 2 x spanning reads,
    beta-binomial with mean P_NOISE / P_HET / P_HOM and overdispersion RHO (flat prior).

    GQ: phred of the other genotypes' posterior. 0/1 and 1/1 overlap (HG002 true insertions: allele
    fraction 0.33-0.72 at 0/1, 0.57-1.0 at 1/1), so a carrier's GQ stays below ~20 however many reads
    support it. RQ: the quality of the carrier status alone, phred of P(carrier) at a 0/0 (as for the
    other SV types: a parent's 0/0 in the de novo check) and of P(0/0) at a carrier; the trio checks
    read it at insertion sites. ``carrier``: a sample whose own call nominated the site keeps its best
    non-reference genotype (GQ among 0/1 and 1/1)."""
    from scipy.special import betaln

    n = ev["n_l"] + ev["n_r"]
    m = 2.0 * ev["span"]
    k = (1 - RHO) / RHO
    ll = np.array([betaln(n + p * k, m + (1 - p) * k) - betaln(p * k, (1 - p) * k)
                   for p in (P_NOISE, P_HET, P_HOM)])
    post = np.exp(ll - ll.max())
    post /= post.sum()
    g = int(np.argmax(post))
    gq = _phred(1 - post[g])
    if g == 0 and carrier:
        g = 1 + int(np.argmax(post[1:]))
        gq = _phred(1 - post[g] / max(post[1] + post[2], 1e-300))
    rq = _phred(post[0]) if g else _phred(1 - post[0])
    return ("0/0", "0/1", "1/1")[g], gq, rq, allele_fraction(n, ev["span"])


def apply_filters(calls: list[Insertion]) -> None:
    for c in calls:
        c.filters = ["InsLowAF"] if c.af < AF_MIN else []


def scan_sample(store, fasta: str, contigs: list[str] | None = None) -> list[Insertion]:
    import pysam

    out = []
    with pysam.FastaFile(str(fasta)) as fa:
        names = contigs or [c for c in store.contigs if c in fa.references]
        for c in names:
            if c not in fa.references:
                continue
            ref = encode(fa.fetch(c).upper().encode())
            ev = ContigEvidence(store, c)
            calls = scan_contig(ev, c, ref)
            for v in calls:   # found by the scan: carriers
                v.gt, v.gq, _rq, _af = genotype(measure(ev, v.pos), carrier=True)
            out += calls
    apply_filters(out)
    return out


def header_lines() -> list[str]:
    """VCF header lines of the insertion records (added to a DEL/DUP header if missing)."""
    return [
        '##ALT=<ID=INS,Description="Insertion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Signed length of the variant">',
        '##INFO=<ID=INS_LEN_MIN,Number=0,Type=Flag,Description="Insertion: SVLEN is a lower bound (the longest clip; no clip rejoins the reference)">',
        '##INFO=<ID=INS_LEN_ALU,Number=0,Type=Flag,Description="Insertion: SVLEN from the clips mapped to the AluY consensus (5\' truncation and poly-A; Dfam DF000000002.4)">',
        '##INFO=<ID=INS_CLIPS_L,Number=1,Type=Integer,Description="Insertion: reads clipped on their left at POS (right flank)">',
        '##INFO=<ID=INS_CLIPS_R,Number=1,Type=Integer,Description="Insertion: reads clipped on their right at POS + INS_GAP (left flank)">',
        '##INFO=<ID=INS_GAP,Number=1,Type=Integer,Description="Insertion: right-clip pileup minus left-clip pileup (bp; target-site duplication or repeat)">',
        '##INFO=<ID=INS_AGREE,Number=1,Type=Float,Description="Insertion: clip agreement (share of clips sharing two 13-mers with another clip), lower side">',
        '##INFO=<ID=INS_REJOIN,Number=1,Type=Integer,Description="Insertion: clips that rejoin the reference (measured length)">',
        '##INFO=<ID=INS_SPAN,Number=1,Type=Float,Description="Insertion: reference reads spanning the clip pileups">',
        '##INFO=<ID=INS_AF,Number=1,Type=Float,Description="Insertion: clipped reads / (clipped + 2 x INS_SPAN)">',
        '##INFO=<ID=INS_MAPQ,Number=1,Type=Float,Description="Insertion: mean MAPQ of the clipped reads">',
        '##FILTER=<ID=InsLowAF,Description="Insertion: INS_AF below %g">' % AF_MIN,
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality (phred)">',
    ]


def add_header(header) -> None:
    for line in header_lines():
        key = line[2:line.index("=")]
        ident = line[line.index("ID=") + 3:line.index(",")]
        have = {"ALT": header.alts, "INFO": header.info, "FILTER": header.filters, "FORMAT": header.formats}[key]
        if ident not in have:
            header.add_line(line)


def new_record(vf, v: Insertion, sample: str, ident: str, copies: int = 2, fasta=None):
    """A pysam record of one insertion: POS = the base before the inserted bases, END = POS;
    REF the base at POS in ``fasta`` (a pysam.FastaFile; N without it)."""
    start = max(v.pos - 1, 0)
    rec = vf.new_record(contig=v.contig, start=start, stop=start + 1,
                        alleles=(ref_base(fasta, v.contig, start + 1), "<INS>"),
                        id=ident, filter=v.filters or ["PASS"])
    rec.info["SVTYPE"] = "INS"
    rec.info["SVLEN"] = v.length
    if v.length_min:
        rec.info["INS_LEN_MIN"] = True
    if v.length_alu:
        rec.info["INS_LEN_ALU"] = True
    rec.info["INS_CLIPS_L"], rec.info["INS_CLIPS_R"] = v.n_l, v.n_r
    rec.info["INS_GAP"] = v.gap
    rec.info["INS_AGREE"] = round(min(v.agree_l, v.agree_r), 3)
    rec.info["INS_REJOIN"] = v.n_rejoin
    rec.info["INS_SPAN"] = round(v.span, 1)
    rec.info["INS_AF"] = round(v.af, 3)
    rec.info["INS_MAPQ"] = round(v.mapq, 1)
    # one copy (a man's chrX outside the PARs, his chrY): haploid, as the DEL/DUP records
    rec.samples[sample]["GT"] = written_gt(tuple(int(x) for x in v.gt.split("/")), copies)
    rec.samples[sample]["GQ"] = v.gq
    return rec


def write_vcf(calls: list[Insertion], sample: str, fasta: str, out: str) -> None:
    """Insertions alone (development and benchmarks)."""
    import pysam

    from .reference import read_fai

    hdr = new_header()
    for c in read_fai(fasta):
        hdr.contigs.add(c.name, length=c.length)
    add_header(hdr)
    hdr.add_sample(sample)
    with pysam.VariantFile(out, "wz", header=hdr) as vf, pysam.FastaFile(str(fasta)) as fa:
        for k, v in enumerate(sorted(calls, key=lambda x: (hdr.contigs[x.contig].id, x.pos))):
            vf.write(new_record(vf, v, sample, f"svengers_INS_{k}", fasta=fa))
    pysam.tabix_index(out, preset="vcf", force=True)
