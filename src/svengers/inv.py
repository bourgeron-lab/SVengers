"""Inversion calling from the evidence store (no CRAM).

An inversion of the reference segment [A, B) makes the haplotype
ref[:A] + revcomp(ref[A:B]) + ref[B:], with two new adjacencies:

    J1  ref[..A) joined to revcomp(ref[..B)):  reads clipped on their RIGHT at A
        (the clip is revcomp(ref[B-L:B])) or at B (the clip is revcomp(ref[A-L:A])),
        and same-strand ++ pairs left of both breakpoints;
    J2  revcomp(ref[A..)) joined to ref[B..):  reads clipped on their LEFT at A
        (the clip is revcomp(ref[B:B+L])) or at B (revcomp(ref[A:A+L])), and
        same-strand -- pairs right of both breakpoints.

The store keeps every soft clip's sequence and every same-strand pair (without
strands), so each junction is verified to the base: the reverse complement of a
clip must sit, almost exactly, in the reference at the other breakpoint. An
anchor (the KMER clip bases next to the junction) is searched exactly, the
whole clip then compared (<= CLIP_MAX_MISMATCH mismatches). The search window
is the partner window of a same-strand pair cluster, or +/- SR_WINDOW around
the clip (inversions smaller than an insert make few or no discordant pairs).

A reciprocal inversion has both junctions (J1 and J2 at the same breakpoints,
within JUNCTION_PAIR_TOL); one junction alone is also what an inverted
duplication or a complex rearrangement leaves, so it is reported but flagged
(OneJunction). Pair clusters without any verified clip give IMPRECISE calls.
Hard filters only: no trained model scores inversions (no labels; the DEL/DUP
feature schema and model are untouched).
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from .breakpoints.cluster import cluster_pe, cluster_sr
from .config import BreakpointConfig
from .extract.store import PE_INV, SR_LEFT_CLIP, SR_RIGHT_CLIP
from .sexes import written_gt
from .vcfout import new_header, ref_base

logger = logging.getLogger(__name__)

KMER = 20                  # exact anchor (clip bases next to the junction)
MIN_CLIP = 20              # shorter clips are not placed
CLIP_MAX_MISMATCH = 0.10   # mismatch fraction over the verified clip bases
VERIFY_BP = 40             # clip bases verified from the anchor on
ANCHOR_OFFSETS = (0,)       # anchor next to the junction only (offsets 4-12 added noise on NA12878: v5)
SR_WINDOW = 2_000          # partner search around a clip without a pair cluster
MIN_INV = 50               # smallest inversion
MAX_INV = 5_000_000        # largest pair-cluster inversion considered
MAX_CLIPS_PER_PILEUP = 8   # longest clips placed per pileup
MAX_HITS = 1               # anchors found more often than this are ambiguous
VOTE_TOL = 20              # verified clips of one junction agree within this (bp)
JUNCTION_MIN_SR = 2        # verified clips to make a junction (one clip alone is noise)
JUNCTION_PAIR_TOL = 200    # J1 and J2 of one inversion: breakpoints this close
READ_HALF = 75             # half a read: pair positions are read starts
PE_MIN = 3                 # same-strand pairs to seed a cluster
MIN_SR = 2                 # verified clips of a precise PASS call (both junctions together)
JUNCTION_PE = 3            # pairs that alone support a junction
MIN_MAPQ = 30.0            # mean MAPQ of the support
MAX_PE_PER_COV = 3.0       # more pairs than this x coverage: a repeat, not one inversion
MIN_PE_PER_COV = 0.125     # fewer pairs (both junctions) than this x coverage: noise (PE_HET / 2; see apply_filters)
SINGLE_SR = 5              # one junction alone passes with this many verified clips ...
SINGLE_PE = 3              # ... and pairs (v7; NA12878 dev: true inversions with one visible junction)
SINGLE_PE_IMPRECISE = 4    # an imprecise call with one junction passes with this many pairs ...
SINGLE_MAPQ_IMPRECISE = 50.0  # ... of this mean MAPQ
MEASURE_TOL = 30           # breakpoint jitter allowed when measuring a known inversion
HET_FRAC, HOM_FRAC = 0.28, 0.47   # verified clips / clips expected at full efficiency (genotype)
NOISE_SR, NOISE_PE = 0.3, 0.5      # Poisson mean of spurious support at 0/0
PE_HET, PE_HOM = 0.25, 0.5         # pairs / coverage at an imprecise inversion
BP_WIN = 250               # breakpoint window for the repeat context

_COMP = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")


def revcomp(seq: bytes) -> bytes:
    return seq.translate(_COMP)[::-1]


@dataclass
class Vote:
    junction: int       # 1 / 2
    a: int
    b: int
    mapq: int


@dataclass
class Inversion:
    contig: str
    start: int          # A, 0-based: first inverted base
    end: int            # B, 0-based exclusive
    sr_j1: int = 0      # verified clips of J1
    sr_j2: int = 0
    pe_j1: int = 0      # same-strand pairs left of the breakpoints (++)
    pe_j2: int = 0      # (--)
    mapq: float = 0.0
    precise: bool = True
    cipos: tuple[int, int] = (0, 0)
    ciend: tuple[int, int] = (0, 0)
    filters: list[str] = field(default_factory=list)
    gt: str = "0/1"
    invdup: bool = False   # one junction of a pair sharing one breakpoint only (inverted insertion)
    ev: dict = field(default_factory=dict)   # uncapped evidence (measure)
    ratio: float = 0.0     # alt clips / expected at full efficiency
    gq: int = 0

    @property
    def size(self) -> int:
        return self.end - self.start

    @property
    def support(self) -> int:
        return self.sr_j1 + self.sr_j2 + self.pe_j1 + self.pe_j2

    @property
    def reciprocal(self) -> bool:
        """Both junctions supported (a verified clip, or JUNCTION_PE pairs, each)."""
        return ((self.sr_j1 >= 1 or self.pe_j1 >= JUNCTION_PE)
                and (self.sr_j2 >= 1 or self.pe_j2 >= JUNCTION_PE))


def _place_clip(seq: bytes, side: int, p: int, ref: bytes, lo: int, hi: int) -> int | None:
    """Partner breakpoint q of a clip at p if its reverse complement sits in ref[lo:hi], else None.
    An anchor of KMER clip bases is searched exactly (unique in the window), first next to the junction,
    then ANCHOR_OFFSETS bases away from it (non-templated bases inserted at the junction); the VERIFY_BP
    clip bases from the anchor away from the junction must then match (<= CLIP_MAX_MISMATCH). Long clips
    are not compared to their end: they run into indels the comparison does not align."""
    L = len(seq)
    if L < MIN_CLIP:
        return None
    rc = revcomp(seq.upper())
    win = ref[lo:hi]
    for off in ANCHOR_OFFSETS:
        if off + KMER > L:
            break
        if side == SR_RIGHT_CLIP:       # clip = revcomp(ref[q-L:q]): rc ends at q
            anchor = rc[L - off - KMER:L - off]
        else:                           # clip = revcomp(ref[q:q+L]): rc starts at q
            anchor = rc[off:off + KMER]
        j = win.find(anchor)
        if j < 0 or win.find(anchor, j + 1) >= 0:
            continue
        j += lo
        v = min(VERIFY_BP, L - off)
        if side == SR_RIGHT_CLIP:
            s0, query, q = j + KMER - v, rc[L - off - v:L - off], j + KMER + off
        else:
            s0, query, q = j, rc[off:off + v], j - off
        if s0 < 0 or s0 + v > len(ref):
            continue
        target = ref[s0:s0 + v]
        if sum(1 for x, y in zip(query, target, strict=True) if x != y) <= CLIP_MAX_MISMATCH * v:
            return q
    return None


def _cluster_votes(votes: list[Vote]) -> list[tuple[int, int, int, int, float]]:
    """(junction, a, b, n, mean mapq) per group of votes within VOTE_TOL."""
    out = []
    for jn in (1, 2):
        vs = sorted((v for v in votes if v.junction == jn), key=lambda v: (v.a, v.b))
        used = [False] * len(vs)
        for i, v in enumerate(vs):
            if used[i]:
                continue
            grp = [v]
            used[i] = True
            for k in range(i + 1, len(vs)):
                if vs[k].a - v.a > VOTE_TOL:
                    break
                if not used[k] and abs(vs[k].b - v.b) <= VOTE_TOL:
                    used[k] = True
                    grp.append(vs[k])
            if len(grp) < JUNCTION_MIN_SR:
                continue
            a = int(np.median([g.a for g in grp]))
            b = int(np.median([g.b for g in grp]))
            out.append((jn, a, b, len(grp), float(np.mean([g.mapq for g in grp]))))
    return out


def scan_contig(store, contig: str, ref: bytes, config: BreakpointConfig | None = None) -> list[Inversion]:
    """Inversions of one contig of one sample (ref: the contig's sequence, upper case)."""
    config = config or BreakpointConfig()
    if not store.has_contig(contig):
        return []
    insert = store.insert_model()
    mu = int(insert.mu) or 500
    spread = int(mu + 3 * (insert.sigma or 100))
    g = store.root[contig]

    # same-strand pairs
    p1 = p2 = mq = np.zeros(0, np.int64)
    clusters = []
    if "pe" in g:
        pe = g["pe"]
        o = np.asarray(pe["orient"][:])
        m = o == PE_INV
        if m.any():
            p1 = np.asarray(pe["pos1"][:])[m].astype(np.int64)
            p2 = np.asarray(pe["pos2"][:])[m].astype(np.int64)
            mq = np.asarray(pe["mapq"][:])[m].astype(np.int64)
            keep = (p2 - p1 >= MIN_INV) & (p2 - p1 <= MAX_INV)
            p1, p2, mq = p1[keep], p2[keep], mq[keep]
            order = np.argsort(p1, kind="stable")
            p1, p2, mq = p1[order], p2[order], mq[order]
            cfg = BreakpointConfig(**{**config.__dict__, "min_pe": PE_MIN})
            clusters = cluster_pe({"pos1": p1, "pos2": p2, "mapq": mq,
                                   "orient": np.full(len(p1), PE_INV, np.uint8)}, insert, cfg, PE_INV)

    # clips (with sequences) and their pileups
    sr = store.sr(contig, 0, 2**32 - 1, with_seq=True)
    votes: list[Vote] = []
    if len(sr["pos"]):
        pos = np.asarray(sr["pos"]).astype(np.int64)
        side = np.asarray(sr["side"])
        clen = np.asarray(sr["cliplen"]).astype(np.int64)
        smq = np.asarray(sr["mapq"]).astype(np.int64)
        seqs = sr["seq"]
        piles = cluster_sr({"pos": pos, "side": side, "mapq": smq, "cliplen": clen}, config)
        # partner windows from pair clusters: a pileup inside a cluster's A (B) window
        # searches the cluster's B (A) window
        win = np.array([(max(c.pos1_lo - spread, 0), c.pos1_hi + spread, max(c.pos2_lo - spread, 0), c.pos2_hi + spread)
                        for c in clusters], np.int64).reshape(-1, 4)
        oa = np.argsort(win[:, 0], kind="stable")
        ob = np.argsort(win[:, 2], kind="stable")
        a_lo_s, b_lo_s = win[oa, 0], win[ob, 2]
        wmax_a = int((win[:, 1] - win[:, 0]).max()) if len(win) else 0
        wmax_b = int((win[:, 3] - win[:, 2]).max()) if len(win) else 0
        by_side = {}
        for s in (SR_LEFT_CLIP, SR_RIGHT_CLIP):
            idx = np.flatnonzero((side == s) & (clen >= MIN_CLIP))
            idx = idx[np.argsort(pos[idx], kind="stable")]
            by_side[s] = (pos[idx], idx)
        L = len(ref)
        for bp in piles:
            sp, si = by_side[bp.side]
            lo_i = np.searchsorted(sp, bp.pos - config.sr_pos_tolerance, "left")
            hi_i = np.searchsorted(sp, bp.pos + config.sr_pos_tolerance, "right")
            members = si[lo_i:hi_i]
            if len(members) == 0:
                continue
            members = members[np.argsort(-clen[members], kind="stable")][:MAX_CLIPS_PER_PILEUP]
            windows = [(max(bp.pos - SR_WINDOW, 0), min(bp.pos + SR_WINDOW, L))]
            # pair-cluster windows containing this pileup: search the other end's window
            for k in oa[np.searchsorted(a_lo_s, bp.pos - wmax_a, "left"):np.searchsorted(a_lo_s, bp.pos, "right")]:
                if bp.pos <= win[k, 1]:
                    windows.append((int(win[k, 2]), min(int(win[k, 3]), L)))
            for k in ob[np.searchsorted(b_lo_s, bp.pos - wmax_b, "left"):np.searchsorted(b_lo_s, bp.pos, "right")]:
                if bp.pos <= win[k, 3]:
                    windows.append((int(win[k, 0]), min(int(win[k, 1]), L)))
            for idx in members:
                p = int(pos[idx])
                for lo, hi in windows:
                    q = _place_clip(seqs[idx], bp.side, p, ref, lo, hi)
                    if q is None or abs(q - p) < MIN_INV:
                        continue
                    a, b = (p, q) if p < q else (q, p)
                    votes.append(Vote(1 if bp.side == SR_RIGHT_CLIP else 2, a, b, int(smq[idx])))
                    break

    junctions = _cluster_votes(votes)
    # pair J1 and J2
    j1 = sorted([j for j in junctions if j[0] == 1], key=lambda j: j[1])
    j2 = [j for j in junctions if j[0] == 2]
    used2 = [False] * len(j2)
    calls: list[Inversion] = []
    for _, a, b, n, q in j1:
        best, bd = None, None
        for k, (_, a2, b2, _n2, _q2) in enumerate(j2):
            if used2[k] or abs(a2 - a) > JUNCTION_PAIR_TOL or abs(b2 - b) > JUNCTION_PAIR_TOL:
                continue
            d = abs(a2 - a) + abs(b2 - b)
            if bd is None or d < bd:
                best, bd = k, d
        inv = Inversion(contig, a, b, sr_j1=n, mapq=q)
        if best is not None:
            used2[best] = True
            _, a2, b2, n2, q2 = j2[best]
            inv.sr_j2 = n2
            inv.mapq = (q * n + q2 * n2) / (n + n2)
            # J1 places A at the right clips' position; J2's left clips can be shifted
            # by micro-homology / a small loss at the breakpoint: keep J1's
        calls.append(inv)
    for k, (_, a, b, n, q) in enumerate(j2):
        if not used2[k]:
            calls.append(Inversion(contig, a, b, sr_j2=n, mapq=q))
    # a J1-only and a J2-only call sharing ONE breakpoint (the other ones apart): the two junctions of an
    # inverted copy inserted at the shared breakpoint (a dispersed inverted duplication), not an inversion
    single = [v for v in calls if (v.sr_j1 > 0) != (v.sr_j2 > 0)]
    for x in single:
        for y in single:
            if x is y or (x.sr_j1 > 0) == (y.sr_j1 > 0):
                continue
            sa, sb = abs(x.start - y.start) <= JUNCTION_PAIR_TOL, abs(x.end - y.end) <= JUNCTION_PAIR_TOL
            if sa != sb:
                x.invdup = y.invdup = True

    # pairs supporting each call; clusters with no call nearby -> imprecise calls
    covered = np.zeros(len(clusters), bool)
    for inv in calls:
        _count_pairs(inv, p1, p2, mq, spread)
        for k, c in enumerate(clusters):
            if (c.pos1_lo - spread <= inv.start <= c.pos1_hi + spread
                    and c.pos2_lo - spread <= inv.end <= c.pos2_hi + spread):
                covered[k] = True
    for k, c in enumerate(clusters):
        if covered[k]:
            continue
        m = (p1 >= c.pos1_lo) & (p1 <= c.pos1_hi) & (p2 >= c.pos2_lo) & (p2 <= c.pos2_hi)
        a = (c.pos1_lo + c.pos1_hi) // 2 + READ_HALF   # pair positions are read starts
        b = (c.pos2_lo + c.pos2_hi) // 2 + READ_HALF
        if b - a < MIN_INV:
            continue
        inv = Inversion(contig, a, b, precise=False, mapq=float(mq[m].mean()) if m.any() else 0.0,
                        cipos=(c.pos1_lo - a, c.pos1_hi + mu - a), ciend=(c.pos2_lo - b, c.pos2_hi + mu - b))
        # ++ pairs lie left of the breakpoints, -- pairs right: split at the cluster's midpoints
        left = m & (p1 < a)
        inv.pe_j1, inv.pe_j2 = int(left.sum()), int((m & ~left).sum())
        calls.append(inv)

    calls.sort(key=lambda v: (v.start, v.end))
    return calls


class ContigEvidence:
    """One contig's clips (with sequences) and same-strand pairs of one sample, loaded once: measuring
    thousands of sites through store.sr / store.pe re-reads the contig's position arrays each time."""

    def __init__(self, store, contig: str):
        self.ok = store.has_contig(contig)
        g = store.root[contig] if self.ok else None
        self.sr_pos = np.zeros(0, np.int64)
        self.p1 = self.p2 = np.zeros(0, np.int64)
        if not self.ok:
            return
        if "sr" in g:
            sr = g["sr"]
            self.sr_pos = np.asarray(sr["pos"][:]).astype(np.int64)
            self.sr_side = np.asarray(sr["side"][:])
            self.sr_len = np.asarray(sr["cliplen"][:]).astype(np.int64)
            try:
                self.off = np.asarray(sr["seq_offset"][:]).astype(np.int64)
                self.blob = np.asarray(sr["seq_blob"][:]).tobytes()
            except KeyError:   # schema 0.1: no clip sequences
                self.off = None
        if "pe" in g:
            pe = g["pe"]
            m = np.asarray(pe["orient"][:]) == PE_INV
            p1 = np.asarray(pe["pos1"][:])[m].astype(np.int64)
            p2 = np.asarray(pe["pos2"][:])[m].astype(np.int64)
            o = np.argsort(p1, kind="stable")
            self.p1, self.p2 = p1[o], p2[o]

    def clips(self, lo: int, hi: int):
        """(pos, side, sequence) of the clips >= MIN_CLIP at positions [lo, hi]."""
        if getattr(self, "off", None) is None:
            return
        i, j = np.searchsorted(self.sr_pos, lo, "left"), np.searchsorted(self.sr_pos, hi, "right")
        for k in range(i, j):
            if self.sr_len[k] >= MIN_CLIP:
                yield int(self.sr_pos[k]), int(self.sr_side[k]), self.blob[self.off[k]:self.off[k + 1]]


def measure(store, contig: str, a: int, b: int, ref: bytes, ev: ContigEvidence | None = None) -> dict:
    """Evidence for the inversion [a, b) in one sample, uncapped: verified clips of each junction (clips within
    MEASURE_TOL of a breakpoint whose reverse complement sits within MEASURE_TOL of the other) and same-strand
    pairs around both breakpoints. Used for the genotype and for forced genotyping at cohort sites."""
    out = {"sr_j1": 0, "sr_j2": 0, "pe_j1": 0, "pe_j2": 0}
    ev = ev or ContigEvidence(store, contig)
    if not ev.ok:
        return out
    t = MEASURE_TOL
    for here, there in ((a, b), (b, a)):
        for p, side, seq in ev.clips(here - t, here + t):
            q = _place_clip(seq, side, p, ref, max(there - t - KMER, 0), there + t + KMER)
            if q is not None and abs(q - there) <= t:
                out["sr_j1" if side == SR_RIGHT_CLIP else "sr_j2"] += 1
    insert = store.insert_model()
    spread = int((insert.mu or 500) + 3 * (insert.sigma or 100))
    i, j = np.searchsorted(ev.p1, a - spread, "left"), np.searchsorted(ev.p1, a + spread, "right")
    p1, p2 = ev.p1[i:j], ev.p2[i:j]
    near = np.abs(p2 - b) <= spread
    left = near & (p1 < a) & (p2 < b)
    right = near & (p1 >= a - 50) & (p2 >= b - 50) & ~left
    out["pe_j1"], out["pe_j2"] = int(left.sum()), int(right.sum())
    return out


def genotype(ev: dict, coverage: float, read_length: float = 150.0, precise: bool = True) -> tuple[str, int, int, float]:
    """(GT, GQ, RQ, ratio) of one sample at an inversion, from its uncapped evidence (measure).

    Precise sites count verified clips: a homozygous inversion is crossed at its two junctions by
    E = 2 x coverage x (read length - MIN_CLIP - 30) / read length reads with a verifiable clip; the observed
    medians are 0.28 E (0/1) and 0.47 E (1/1) on NA12878's true inversions, as Poisson means against
    NOISE_SR at 0/0. Imprecise sites count same-strand pairs (PE_HET / PE_HOM x coverage). GQ: phred of the
    other genotypes' posterior (flat prior); RQ: phred confidence in 0/0 from the likelihood alone (a
    parent's 0/0 in the de novo check). ratio = clips / E (INV_HOM_RATIO)."""
    eff = max(read_length - MIN_CLIP - 30, 1) / read_length
    big_e = 2 * coverage * eff if coverage > 0 else 0.0
    if precise:
        n = ev["sr_j1"] + ev["sr_j2"]
        lam = (NOISE_SR, max(HET_FRAC * big_e, 1.0), max(HOM_FRAC * big_e, 2.0))
    else:
        n = ev["pe_j1"] + ev["pe_j2"]
        lam = (NOISE_PE, max(PE_HET * coverage, 1.0), max(PE_HOM * coverage, 2.0))
    ll = np.array([n * np.log(x) - x for x in lam])
    post = np.exp(ll - ll.max())
    post /= post.sum()
    g = int(np.argmax(post))
    gq = int(min(99, round(-10 * np.log10(max(1 - post[g], 1e-10)))))
    rq = int(min(99, round(-10 * np.log10(max(1 - post[0], 1e-10)))))
    ratio = (ev["sr_j1"] + ev["sr_j2"]) / big_e if big_e else 0.0
    return ("0/0", "0/1", "1/1")[g], gq, rq, ratio


def apply_filters(calls: list[Inversion], coverage: float, annot=None) -> None:
    """FILTER of each call (hard rules; PASS when none applies)."""
    for inv in calls:
        f = []
        if inv.precise:
            if inv.sr_j1 + inv.sr_j2 < MIN_SR:
                f.append("InvLowSupport")
        elif max(inv.pe_j1, inv.pe_j2) < JUNCTION_PE:
            f.append("InvLowSupport")
        strong_single = max(inv.sr_j1, inv.sr_j2) >= SINGLE_SR and max(inv.pe_j1, inv.pe_j2) >= SINGLE_PE
        if not inv.precise:   # pairs only: one junction passes when strong and well mapped
            strong_single = max(inv.pe_j1, inv.pe_j2) >= SINGLE_PE_IMPRECISE and inv.mapq >= SINGLE_MAPQ_IMPRECISE
        if inv.invdup:
            f.append("InvInsertion")
        elif not inv.reciprocal and not strong_single:
            f.append("InvOneJunction")
        if inv.mapq < MIN_MAPQ:
            f.append("InvLowMapQ")
        if coverage > 0 and inv.pe_j1 + inv.pe_j2 > MAX_PE_PER_COV * coverage:
            f.append("InvHighPairDepth")
        # The pair thresholds above are counts, but a heterozygous inversion gives PE_HET x coverage pairs,
        # so 4 pairs mean less the deeper the genome. dataset_paper trios: children's PASS calls under
        # 0.125x coverage break Mendel 0.85-0.96 (imprecise) and 0.54-0.73 (precise); on Platinum the
        # floor removes 63 calls, 2 of them true.
        if coverage > 0 and inv.pe_j1 + inv.pe_j2 < MIN_PE_PER_COV * coverage:
            f.append("InvLowPairs")
        if annot is not None:
            ca = annot.annotate(inv.contig, max(inv.start - BP_WIN, 0), inv.start + BP_WIN)
            cb = annot.annotate(inv.contig, max(inv.end - BP_WIN, 0), inv.end + BP_WIN)
            if (ca["exclude_ovl"] > 0 or cb["exclude_ovl"] > 0
                    or (ca["segdup_ovl"] > 0.5 and cb["segdup_ovl"] > 0.5)):
                f.append("InvRepeat")
        inv.filters = f


def _count_pairs(inv: Inversion, p1, p2, mq, spread: int) -> None:
    """Same-strand pairs around both breakpoints: ++ (left of them, J1), -- (right, J2)."""
    if not len(p1):
        return
    lo = np.searchsorted(p1, inv.start - spread, "left")
    hi = np.searchsorted(p1, inv.start + spread, "right")
    a1, a2, q = p1[lo:hi], p2[lo:hi], mq[lo:hi]
    m = np.abs(a2 - inv.end) <= spread
    left = m & (a1 < inv.start) & (a2 < inv.end)
    right = m & (a1 >= inv.start - 50) & (a2 >= inv.end - 50) & ~left
    inv.pe_j1, inv.pe_j2 = int(left.sum()), int(right.sum())
    if m.any() and inv.sr_j1 + inv.sr_j2 == 0:
        inv.mapq = float(q[m].mean())
    elif m.any():
        n_sr = inv.sr_j1 + inv.sr_j2
        inv.mapq = (inv.mapq * n_sr + float(q[m].sum())) / (n_sr + int(m.sum()))


def scan_sample(store, fasta: str, contigs: list[str] | None = None,
                config: BreakpointConfig | None = None, annot=None) -> list[Inversion]:
    import pysam

    out = []
    with pysam.FastaFile(str(fasta)) as fa:
        names = contigs or [c for c in store.contigs if c in fa.references]
        for c in names:
            if c not in fa.references:
                continue
            ref = fa.fetch(c).upper().encode()
            calls = scan_contig(store, c, ref, config)
            cov = float(store.meta.get("coverage", 0) or 0)
            rl = store.read_length or 150.0
            cev = ContigEvidence(store, c)
            for v in calls:
                if v.precise:
                    v.ev = measure(store, c, v.start, v.end, ref, cev)
                    v.gt, v.gq, _rq, v.ratio = genotype(v.ev, cov, read_length=rl)
                    if v.gt == "0/0":
                        v.gt = "0/1"   # found by the scan: carrier (clips beyond MEASURE_TOL)
            out += calls
    apply_filters(out, float(store.meta.get("coverage", 0) or 0), annot)
    return out


def header_lines() -> list[str]:
    """VCF header lines of the inversion records (added to a DEL/DUP header if missing)."""
    return [
        '##ALT=<ID=INV,Description="Inversion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Signed length of the variant">',
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Breakpoints not base-pair resolved">',
        '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS">',
        '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END">',
        '##INFO=<ID=INV_SR_J1,Number=1,Type=Integer,Description="Inversion: verified right clips (junction ref[..A) + revcomp ref[..B))">',
        '##INFO=<ID=INV_SR_J2,Number=1,Type=Integer,Description="Inversion: verified left clips (junction revcomp ref[A..) + ref[B..))">',
        '##INFO=<ID=INV_PE_J1,Number=1,Type=Integer,Description="Inversion: same-strand pairs left of both breakpoints">',
        '##INFO=<ID=INV_PE_J2,Number=1,Type=Integer,Description="Inversion: same-strand pairs right of both breakpoints">',
        '##INFO=<ID=INV_MAPQ,Number=1,Type=Float,Description="Inversion: mean MAPQ of the supporting reads">',
        '##INFO=<ID=INV_ALT_SR,Number=1,Type=Integer,Description="Inversion: verified clips of both junctions, uncapped (genotype)">',
        '##INFO=<ID=INV_HOM_RATIO,Number=1,Type=Float,Description="Inversion: INV_ALT_SR over the clips a homozygote would give at full efficiency (medians 0.28 at 0/1, 0.47 at 1/1)">',
        '##INFO=<ID=INV_ONEJUNCTION,Number=0,Type=Flag,Description="Inversion: only one of the two junctions supported">',
        '##FILTER=<ID=InvLowSupport,Description="Inversion: fewer than %d verified clips (precise) or %d pairs on a junction (imprecise)">' % (MIN_SR, JUNCTION_PE),
        '##FILTER=<ID=InvLowMapQ,Description="Inversion: mean MAPQ of the support below %g">' % MIN_MAPQ,
        '##FILTER=<ID=InvHighPairDepth,Description="Inversion: more same-strand pairs than %g x coverage (repeat)">' % MAX_PE_PER_COV,
        '##FILTER=<ID=InvLowPairs,Description="Inversion: fewer same-strand pairs (both junctions) than %g x coverage">' % MIN_PE_PER_COV,
        '##FILTER=<ID=InvRepeat,Description="Inversion: a breakpoint in the exclude track, or both in segmental duplications">',
        '##FILTER=<ID=InvOneJunction,Description="Inversion: one junction only, weakly supported (< %d clips or < %d pairs)">' % (SINGLE_SR, SINGLE_PE),
        '##FILTER=<ID=InvInsertion,Description="One junction of an inverted insertion (the other junction shares only one breakpoint)">',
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


def new_record(vf, v: Inversion, sample: str, ident: str, copies: int = 2, fasta=None):
    """A pysam record of one inversion (POS = the base before A, padding; END = B: inverted
    bases A+1..B); REF the base at POS in ``fasta`` (a pysam.FastaFile; N without it)."""
    start = max(v.start - 1, 0)
    rec = vf.new_record(contig=v.contig, start=start, stop=v.end,
                        alleles=(ref_base(fasta, v.contig, start + 1), "<INV>"),
                        id=ident, filter=v.filters or ["PASS"])
    rec.info["SVTYPE"] = "INV"
    rec.info["SVLEN"] = v.size
    if not v.precise:
        rec.info["IMPRECISE"] = True
        rec.info["CIPOS"] = v.cipos
        rec.info["CIEND"] = v.ciend
    if not v.reciprocal:
        rec.info["INV_ONEJUNCTION"] = True
    rec.info["INV_SR_J1"], rec.info["INV_SR_J2"] = v.sr_j1, v.sr_j2
    rec.info["INV_PE_J1"], rec.info["INV_PE_J2"] = v.pe_j1, v.pe_j2
    rec.info["INV_MAPQ"] = round(v.mapq, 1)
    if v.ev:
        rec.info["INV_ALT_SR"] = v.ev["sr_j1"] + v.ev["sr_j2"]
        rec.info["INV_HOM_RATIO"] = round(v.ratio, 3)
    # one copy (a man's chrX outside the PARs, his chrY): haploid, as the DEL/DUP records
    rec.samples[sample]["GT"] = written_gt(tuple(int(x) for x in v.gt.split("/")), copies)
    if v.ev:
        rec.samples[sample]["GQ"] = v.gq
    return rec


def write_vcf(calls: list[Inversion], sample: str, fasta: str, out: str) -> None:
    """Inversions alone (development / `svengers inv`)."""
    import pysam

    from .reference import read_fai

    hdr = new_header()
    for c in read_fai(fasta):
        hdr.contigs.add(c.name, length=c.length)
    add_header(hdr)
    hdr.add_sample(sample)
    with pysam.VariantFile(out, "wz", header=hdr) as vf, pysam.FastaFile(str(fasta)) as fa:
        for k, v in enumerate(sorted(calls, key=lambda x: (hdr.contigs[x.contig].id, x.start))):
            vf.write(new_record(vf, v, sample, f"svengers_INV_{k}", fasta=fa))
    pysam.tabix_index(out, preset="vcf", force=True)
