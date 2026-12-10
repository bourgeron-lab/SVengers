"""GRCh38 replication-timing table for the wave QC (`reference.replication_timing`).

    python make_replication_timing.py RT_HG19.bigWig hg38ToHg19.over.chain.gz OUT.tsv.gz [STEP]

RT_HG19.bigWig: an ENCODE/UW Repli-seq wavelet-smoothed signal on hg19 (GHFC: GM12878,
wgEncodeUwRepliSeqGm12878WaveSignalRep1.bigWig, higher = earlier replication).
hg38ToHg19.over.chain.gz: the UCSC liftOver chain. Every GRCh38 point at STEP bp (10 kb)
is lifted to hg19 through the chain's ungapped blocks (points in a gap are dropped) and
the signal read there; OUT holds the mean per 100 kb GRCh38 bin with at least 5 points:
`contig  start  end  value  n_points`, gzipped, with a header naming the sources.

Needs pyBigWig (not a SVengers dependency: `uv run --with pyBigWig python ...`).
"""

from __future__ import annotations

import bisect
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import pyBigWig

BIN = 100_000
CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]


def read_chain(path: str):
    """{hg38 contig: sorted list of (t_start, t_end, q_contig, q_start, strand)} of the
    chain's ungapped blocks, and the hg38 contig sizes."""
    blocks = defaultdict(list)
    sizes = {}
    with gzip.open(path, "rt") as fh:
        t_name = None
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                t_name, t_size, t_pos = f[2], int(f[3]), int(f[5])
                q_name, q_size, q_strand, q_pos = f[7], int(f[8]), f[9], int(f[10])
                sizes[t_name] = t_size
                continue
            size = int(f[0])
            if t_name in CONTIGS:
                blocks[t_name].append((t_pos, t_pos + size, q_name, q_pos, q_strand, q_size))
            if len(f) == 3:
                t_pos += size + int(f[1])
                q_pos += size + int(f[2])
    for c in blocks:
        blocks[c].sort()
    return blocks, sizes


def lift(blocks, contig: str, pos: int):
    """(hg19 contig, position) of a GRCh38 position, None in a gap. Chains overlap
    rarely; the first block found wins."""
    lst = blocks.get(contig, [])
    i = bisect.bisect_right(lst, (pos, float("inf"))) - 1
    while i >= 0 and lst[i][1] > pos - 1_000_000:
        t0, t1, q_name, q0, strand, q_size = lst[i]
        if t0 <= pos < t1:
            off = pos - t0
            return (q_name, q0 + off) if strand == "+" else (q_name, q_size - 1 - (q0 + off))
        i -= 1
    return None


def main(bw_path: str, chain_path: str, out_path: str, step: int = 10_000) -> None:
    blocks, sizes = read_chain(chain_path)
    bw = pyBigWig.open(bw_path)
    hg19 = bw.chroms()
    n_bins = 0
    with gzip.open(out_path, "wt") as out:
        out.write(f"# replication timing (higher = earlier), mean per {BIN} bp GRCh38 bin of the "
                  f"points every {step} bp lifted to hg19\n# signal: {Path(bw_path).name}\n"
                  f"# chain: {Path(chain_path).name}\n")
        out.write("contig\tstart\tend\tvalue\tn_points\n")
        for contig in CONTIGS:
            for b0 in range(0, sizes[contig], BIN):
                vals = []
                for pos in range(b0 + step // 2, min(b0 + BIN, sizes[contig]), step):
                    hit = lift(blocks, contig, pos)
                    if hit is None or hit[0] not in hg19 or hit[1] >= hg19[hit[0]]:
                        continue
                    v = bw.values(hit[0], hit[1], hit[1] + 1)[0]
                    if v == v:   # not NaN
                        vals.append(v)
                if len(vals) >= 5:
                    out.write(f"{contig}\t{b0}\t{min(b0 + BIN, sizes[contig])}\t"
                              f"{sum(vals) / len(vals):.4f}\t{len(vals)}\n")
                    n_bins += 1
    print(f"{n_bins} bins -> {out_path}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], *(int(a) for a in sys.argv[4:5]))
