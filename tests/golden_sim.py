"""Simulated trio for the golden-output test (tests/test_golden.py).

Everything comes from one seed, so the fixture is rebuilt identically on every
run and nothing large is committed: a random reference with GC blocks, three
genomes (father, mother, son) made of haplotypes with known structural
variants and phased SNPs, paired-end reads aligned the way an aligner would
(soft clips at junctions, CIGAR deletions for short ones), and the fast-path
inputs production uses (a 1 kb median depth bedgraph and a VAF bedgraph).

The truth (``EVENTS``) is a test aid, not an evaluation set: the golden test
compares outputs between versions, it does not score them.
"""

from __future__ import annotations

import bisect
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pysam

SEED = 20261201
READ_LEN = 150
FRAG_MU, FRAG_SD = 400, 40
COV_PER_HAP = 15          # 30x diploid
SNP_SPACING = 800         # one population SNP every ~800 bp
GC_BLOCK = 50_000

# chrX starts with 2.8 Mb of N so that its sequence lies outside GRCh38's PAR1
# (10,001-2,781,479), where a man is haploid
X_PAD = 2_800_000
CONTIGS = {"chr1": 900_000, "chr2": 700_000, "chrX": X_PAD + 600_000}

FATHER, MOTHER, SON = "DAD", "MUM", "SON"
SAMPLES = (FATHER, MOTHER, SON)

_COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


@dataclass(frozen=True)
class Event:
    name: str
    contig: str
    start: int       # 0-based, half-open
    end: int
    kind: str        # DEL, DUP (tandem), INV
    carriers: dict = field(default_factory=dict)   # {sample: haplotype indices}


# haplotype 0 of the son is his father's haplotype 0 (plus the de novo
# deletion), haplotype 1 his mother's haplotype 0; on chrX he has his mother's
# haplotype 0 only, his father one X
EVENTS = (
    Event("inherited_del_6kb", "chr1", 200_000, 206_000, "DEL", {FATHER: (0,), SON: (0,)}),
    Event("denovo_del_25kb", "chr1", 400_000, 425_000, "DEL", {SON: (0,)}),
    Event("hom_del_3kb", "chr1", 600_000, 603_000, "DEL",
          {FATHER: (0,), MOTHER: (0,), SON: (0, 1)}),
    Event("small_del_60bp", "chr1", 750_000, 750_060, "DEL", {MOTHER: (0,), SON: (1,)}),
    Event("tandem_dup_12kb", "chr2", 150_000, 162_000, "DUP", {MOTHER: (0,), SON: (1,)}),
    Event("father_del_500bp", "chr2", 350_000, 350_500, "DEL", {FATHER: (1,)}),
    Event("inherited_inv_8kb", "chr2", 500_000, 508_000, "INV", {FATHER: (0,), SON: (0,)}),
    Event("x_del_10kb", "chrX", X_PAD + 200_000, X_PAD + 210_000, "DEL",
          {MOTHER: (0,), SON: (0,)}),
)

PEDIGREE = (
    "FID\tsample_id\tFatherBarcode\tMotherBarcode\tSex\tPhenotype\n"
    f"FAM1\t{SON}\t{FATHER}\t{MOTHER}\t1\t2\n"
    f"FAM1\t{FATHER}\t0\t0\t1\t1\n"
    f"FAM1\t{MOTHER}\t0\t0\t2\t1\n"
)


def _n_haps(sample: str, contig: str) -> int:
    return 1 if contig == "chrX" and sample in (FATHER, SON) else 2


@dataclass
class Piece:
    hap_start: int
    hap_end: int
    ref_start: int
    ref_end: int
    orient: int      # +1 or -1 (inverted)


def _pieces(length: int, events: list[Event]) -> list[Piece]:
    """The haplotype as reference pieces, events applied left to right."""
    segs: list[tuple[int, int, int]] = []
    cur = 0
    for ev in sorted(events, key=lambda e: e.start):
        if ev.kind == "DEL":
            segs.append((cur, ev.start, 1))
            cur = ev.end
        elif ev.kind == "DUP":
            segs += [(cur, ev.end, 1), (ev.start, ev.end, 1)]
            cur = ev.end
        elif ev.kind == "INV":
            segs += [(cur, ev.start, 1), (ev.start, ev.end, -1)]
            cur = ev.end
    segs.append((cur, length, 1))
    out, h = [], 0
    for s, e, o in segs:
        if e > s:
            out.append(Piece(h, h + e - s, s, e, o))
            h += e - s
    return out


def _revcomp(b: bytes) -> bytes:
    return b.translate(_COMP)[::-1]


class Simulation:
    def __init__(self, seed: int = SEED):
        self.rng = np.random.default_rng(seed)
        self.ref: dict[str, np.ndarray] = {}
        self.snps: dict[str, tuple[np.ndarray, np.ndarray]] = {}       # pos, alt base
        self.alleles: dict[tuple[str, str, int], np.ndarray] = {}      # (sample, contig, hap) -> bool alt
        self._make_reference()
        self._make_snps()

    # ---- reference and variants
    def _make_reference(self) -> None:
        for name, length in CONTIGS.items():
            start = X_PAD if name == "chrX" else 0
            n = length - start
            gc = self.rng.uniform(0.35, 0.55, size=-(-n // GC_BLOCK))
            p_gc = np.repeat(gc, GC_BLOCK)[:n]
            is_gc = self.rng.random(n) < p_gc
            which = self.rng.random(n) < 0.5
            seq = np.where(is_gc, np.where(which, ord("G"), ord("C")),
                           np.where(which, ord("A"), ord("T"))).astype(np.uint8)
            if start:
                seq = np.concatenate([np.full(start, ord("N"), np.uint8), seq])
            self.ref[name] = seq

    def _make_snps(self) -> None:
        for name, length in CONTIGS.items():
            start = X_PAD if name == "chrX" else 0
            pos = np.arange(start + SNP_SPACING // 2, length - 100, SNP_SPACING)
            pos = pos + self.rng.integers(-300, 300, size=len(pos))
            ref = self.ref[name][pos]
            shift = self.rng.integers(1, 4, size=len(pos))
            bases = np.frombuffer(b"ACGT", np.uint8)
            idx = (np.searchsorted(bases, ref) + shift) % 4
            self.snps[name] = (pos, bases[idx])
            # parents: each haplotype carries the alt allele with probability 0.5
            for s in (FATHER, MOTHER):
                for h in range(_n_haps(s, name)):
                    self.alleles[(s, name, h)] = self.rng.random(len(pos)) < 0.5
            if name == "chrX":
                self.alleles[(SON, name, 0)] = self.alleles[(MOTHER, name, 0)]
            else:
                self.alleles[(SON, name, 0)] = self.alleles[(FATHER, name, 0)]
                self.alleles[(SON, name, 1)] = self.alleles[(MOTHER, name, 0)]

    def haplotype(self, sample: str, contig: str, hap: int) -> tuple[bytes, list[Piece]]:
        seq = self.ref[contig].copy()
        pos, alt = self.snps[contig]
        carry = self.alleles[(sample, contig, hap)]
        seq[pos[carry]] = alt[carry]
        evs = [e for e in EVENTS if e.contig == contig and hap in e.carriers.get(sample, ())]
        pieces = _pieces(len(seq), evs)
        parts = []
        for p in pieces:
            b = seq[p.ref_start:p.ref_end].tobytes()
            parts.append(b if p.orient == 1 else _revcomp(b))
        return b"".join(parts), pieces

    # ---- files
    def write_reference(self, path: Path) -> Path:
        with open(path, "w") as fh:
            for name, seq in self.ref.items():
                fh.write(f">{name}\n")
                s = seq.tobytes().decode()
                for i in range(0, len(s), 80):
                    fh.write(s[i:i + 80] + "\n")
        pysam.faidx(str(path))
        return path

    def write_sample(self, sample: str, out_dir: Path) -> dict[str, Path]:
        """BAM (+ .bai), 1 kb median depth bedgraph and VAF bedgraph of one sample."""
        out_dir.mkdir(parents=True, exist_ok=True)
        sam = out_dir / f"{sample}.unsorted.sam"
        cover = {c: np.zeros(n + 1, np.int32) for c, n in CONTIGS.items()}
        n_pair = 0
        with open(sam, "w") as fh:
            fh.write("@HD\tVN:1.6\tSO:unsorted\n")
            for c, n in CONTIGS.items():
                fh.write(f"@SQ\tSN:{c}\tLN:{n}\n")
            fh.write(f"@RG\tID:{sample}\tSM:{sample}\tPL:ILLUMINA\tPU:SIMFC.1\n")
            for contig in CONTIGS:
                first = X_PAD if contig == "chrX" else 0
                for hap in range(_n_haps(sample, contig)):
                    seq, pieces = self.haplotype(sample, contig, hap)
                    starts = [p.hap_start for p in pieces]
                    usable = len(seq) - first
                    n_frag = int(COV_PER_HAP * usable / (2 * READ_LEN))
                    flen = np.clip(self.rng.normal(FRAG_MU, FRAG_SD, n_frag), 250, 600).astype(int)
                    fpos = first + (self.rng.random(n_frag) * (usable - flen)).astype(int)
                    r1_first = self.rng.random(n_frag) < 0.5
                    for f, ln, r1a in zip(fpos.tolist(), flen.tolist(), r1_first.tolist(), strict=True):
                        a = _align(contig, seq, pieces, starts, f, f + READ_LEN, +1)
                        b = _align(contig, seq, pieces, starts, f + ln - READ_LEN, f + ln, -1)
                        if a is None or b is None:
                            continue
                        n_pair += 1
                        qname = f"SIMFC:1:{n_pair}"
                        for r, m, first_in_pair in ((a, b, r1a), (b, a, not r1a)):
                            fh.write(_sam_line(qname, sample, r, m, first_in_pair))
                            for s, e in r["blocks"]:
                                cover[r["contig"]][s] += 1
                                cover[r["contig"]][e] -= 1
        bam = out_dir / f"{sample}.bam"
        pysam.sort("-o", str(bam), str(sam))
        pysam.index(str(bam))
        sam.unlink()
        depth = self._write_depth(sample, cover, out_dir)
        vaf = self._write_vaf(sample, out_dir)
        return {"bam": bam, "depth": depth, "vaf": vaf}

    def _write_depth(self, sample: str, cover: dict, out_dir: Path) -> Path:
        """mosdepth -m --by 1000: median per-base depth per 1 kb bin."""
        txt = out_dir / f"{sample}.by1000.bedgraph"
        with open(txt, "w") as fh:
            for c, n in CONTIGS.items():
                per_base = np.cumsum(cover[c][:n])
                for b0 in range(0, n, 1000):
                    v = float(np.median(per_base[b0:min(b0 + 1000, n)]))
                    fh.write(f"{c}\t{b0}\t{min(b0 + 1000, n)}\t{v:g}\n")
        return Path(pysam.tabix_index(str(txt), preset="bed", force=True))

    def _write_vaf(self, sample: str, out_dir: Path) -> Path:
        """VAF of the sample's heterozygous SNPs, read counts drawn from the
        copies present (a deleted haplotype gives none, a duplicated one two)."""
        txt = out_dir / f"{sample}.vaf.bedgraph"
        with open(txt, "w") as fh:
            for c in CONTIGS:
                pos, _alt = self.snps[c]
                copies = np.zeros(len(pos), int)
                alt_copies = np.zeros(len(pos), int)
                for hap in range(_n_haps(sample, c)):
                    evs = [e for e in EVENTS if e.contig == c and hap in e.carriers.get(sample, ())]
                    n_copy = np.ones(len(pos), int)
                    for e in evs:
                        inside = (pos >= e.start) & (pos < e.end)
                        if e.kind == "DEL":
                            n_copy[inside] = 0
                        elif e.kind == "DUP":
                            n_copy[inside] = 2
                    copies += n_copy
                    alt_copies += n_copy * self.alleles[(sample, c, hap)]
                dp = self.rng.poisson(COV_PER_HAP * copies)
                n_alt = self.rng.binomial(dp, np.where(copies > 0, alt_copies / np.maximum(copies, 1), 0))
                keep = (dp > 0) & (n_alt > 0) & (n_alt < dp)
                for p, a, d in zip(pos[keep].tolist(), n_alt[keep].tolist(), dp[keep].tolist(), strict=True):
                    fh.write(f"{c}\t{p}\t{p + 1}\t{a / d:.4f}\n")
        return Path(pysam.tabix_index(str(txt), preset="bed", force=True))


def _align(contig, seq, pieces, starts, a, b, read_orient):
    """Alignment of the haplotype interval [a, b) read in ``read_orient`` (+1:
    as the haplotype runs). Returns a dict or None (read in N)."""
    s = seq[a:b]
    if b > len(seq) or b"N" in s:
        return None
    i = bisect.bisect_right(starts, a) - 1
    j = bisect.bisect_right(starts, b - 1) - 1
    if i == j or (
        j == i + 1 and pieces[i].orient == pieces[j].orient == 1
        and 0 < pieces[j].ref_start - pieces[i].ref_end <= 100
    ):
        p = pieces[i]
        if i == j:
            if p.orient == 1:
                pos = p.ref_start + a - p.hap_start
                cigar, blocks = f"{READ_LEN}M", [(pos, pos + READ_LEN)]
                stored = s
            else:
                pos = p.ref_end - (b - p.hap_start)
                cigar, blocks = f"{READ_LEN}M", [(pos, pos + READ_LEN)]
                stored = _revcomp(s)
        else:   # a short deletion inside the read: CIGAR M D M
            q = pieces[j]
            m1 = p.hap_end - a
            pos = p.ref_start + a - p.hap_start
            gap = q.ref_start - p.ref_end
            cigar = f"{m1}M{gap}D{READ_LEN - m1}M"
            blocks = [(pos, p.ref_end), (q.ref_start, q.ref_start + READ_LEN - m1)]
            stored = s
        strand = p.orient * read_orient
        return {"contig": contig, "pos": pos, "cigar": cigar, "seq": stored,
                "reverse": strand == -1, "end": blocks[-1][1], "blocks": blocks}
    # across a junction: the longest piece is the alignment, the rest clipped
    best, best_ov = None, -1
    for k in range(i, j + 1):
        p = pieces[k]
        ov = min(b, p.hap_end) - max(a, p.hap_start)
        if ov > best_ov:
            best, best_ov = p, ov
    p = best
    x0, x1 = max(a, p.hap_start), min(b, p.hap_end)
    if p.orient == 1:
        pos = p.ref_start + x0 - p.hap_start
        left, right = x0 - a, b - x1
        stored = s
    else:
        pos = p.ref_end - (x1 - p.hap_start)
        left, right = b - x1, x0 - a
        stored = _revcomp(s)
    cigar = (f"{left}S" if left else "") + f"{x1 - x0}M" + (f"{right}S" if right else "")
    strand = p.orient * read_orient
    return {"contig": contig, "pos": pos, "cigar": cigar, "seq": stored,
            "reverse": strand == -1, "end": pos + x1 - x0, "blocks": [(pos, pos + x1 - x0)]}


def _sam_line(qname: str, sample: str, r: dict, m: dict, first_in_pair: bool) -> str:
    same = r["contig"] == m["contig"]
    flag = 0x1 | (0x40 if first_in_pair else 0x80)
    if r["reverse"]:
        flag |= 0x10
    if m["reverse"]:
        flag |= 0x20
    tlen = 0
    if same:
        left, right = min(r["pos"], m["pos"]), max(r["end"], m["end"])
        span = right - left
        fwd, rev = (r, m) if not r["reverse"] else (m, r)
        if fwd["reverse"] != rev["reverse"] and fwd["pos"] <= rev["pos"] and span <= 1000:
            flag |= 0x2
        leftmost = r["pos"] < m["pos"] or (r["pos"] == m["pos"] and first_in_pair)
        tlen = span if leftmost else -span
    return (
        f"{qname}\t{flag}\t{r['contig']}\t{r['pos'] + 1}\t60\t{r['cigar']}\t"
        f"{'=' if same else m['contig']}\t{m['pos'] + 1}\t{tlen}\t{r['seq'].decode()}\t"
        f"{'I' * READ_LEN}\tRG:Z:{sample}\n"
    )


def build_fixture(out_dir: Path, seed: int = SEED) -> dict:
    """Write the reference, the three samples and the pedigree under ``out_dir``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    sim = Simulation(seed)
    fasta = sim.write_reference(out_dir / "ref.fa")
    samples = {s: sim.write_sample(s, out_dir / s) for s in SAMPLES}
    ped = out_dir / "trio.ped.tsv"
    ped.write_text(PEDIGREE)
    return {"fasta": fasta, "samples": samples, "pedigree": ped}
