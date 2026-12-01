"""Duplication-only evaluation on the Platinum truth. The truth encodes a duplication as an INS at one point
(END = POS), so Truvari cannot pair it with a DUP call spanning the copy once the copy exceeds its refdist (500 bp).
Here (truth classes from by_class.py, <class-dir>/<S>.class.tsv)
  truth     DUP-class INS, 50 bp - 50 kb (the HQ sample, NA12878: inside the HQ BED), placed on the reference at the
            copy: the span of the inserted sequence's k-mers found next to the insertion point
  subclass  VNTR when >= 50 % of the inserted sequence's k-mers recur inside it (repeat expansion), else tandem
  recall    a PASS DUP call with reciprocal overlap >= 0.5 with the copy (dup); or, for tools that report tandem
            duplications as insertions, a PASS INS call within 500 bp of the copy with size ratio >= 0.7 (dup_or_ins)
  precision PASS DUP calls 50 bp - 50 kb (NA12878: inside the HQ BED) matching a truth DUP as above (strict), or any
            truth INS of >= 50 bp within 500 bp of the call with size ratio >= 0.5 (loose: dispersed duplications,
            partially tandem insertions)
Ported from the harness's runs/_platinum/eval_dup.py, logic unchanged.
    python eval_dup.py --calls-dir CALLS --truth-dir TRUTH --hq-bed BED --fasta REF --out-dir OUT [--tools ...]
      -> dup_only<suffix>.tsv (pooled over the 4 genomes), dup_only_bins<suffix>.tsv (pooled, by length and
         subclass); CALLS/<tool>/<S>.vcf.gz"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

SAMPLES = ["NA12878", "NA12879", "NA12881", "NA12882"]
TOOLS = ["svengers28", "svengers27", "manta", "dysgu", "svaba", "octopus", "tiddit", "delly", "clinsv", "gridss",
         "lumpy", "smoove", "tardis", "popdel", "wham", "cnvpytor", "wisecondorx"]


def read_bed(path) -> dict:
    hq = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            c, a, b = line.split()[:3]
            hq[c].append((int(a), int(b)))
    return hq


def in_hq(hq, c, a, b):
    return any(x <= a and b <= y for x, y in hq.get(c, ()))


def lbin(n):
    return "50-100" if n < 100 else "100-500" if n < 500 else "500-1000" if n < 1000 else ">=1000"


def ro(a1, b1, a2, b2):
    o = min(b1, b2) - max(a1, a2)
    return o > 0 and o >= 0.5 * (b1 - a1) and o >= 0.5 * (b2 - a2)


def copy_interval(chrom, pos, seq, fa):
    """(start, end, k) of the reference copy of an inserted sequence: span of its k-mers next to the insertion."""
    L = len(seq)
    k = 21 if L >= 63 else 11
    lo = max(0, pos - L - 50)
    win = fa.fetch(chrom, lo, pos + L + 50).upper()
    q = {seq[i:i + k] for i in range(L - k + 1)}
    hits = [i for i in range(len(win) - k + 1) if win[i:i + k] in q]
    return lo + min(hits), lo + max(hits) + k, k


def is_vntr(seq, k):
    L = len(seq)
    cnt = Counter(seq[i:i + k] for i in range(L - k + 1))
    return sum(v for v in cnt.values() if v > 1) / max(1, L - k + 1) >= 0.5


def truth(s, fa, truth_dir: Path, class_dir: Path, hq, hq_sample):
    import pandas as pd
    import pysam

    cl = pd.read_csv(class_dir / f"{s}.class.tsv", sep="\t")
    dupkeys = set(zip(cl[cl.cls == "DUP"].chrom, cl[cl.cls == "DUP"].pos, cl[cl.cls == "DUP"].id, strict=True))
    dups, ins = [], defaultdict(list)
    for r in pysam.VariantFile(str(truth_dir / f"{s}.vcf.gz")):
        if r.info.get("SVTYPE") != "INS":
            continue
        a = r.alts[0]
        seq = (a[1:] if a[0] == r.ref[0] else a).upper()
        L = len(seq)
        if L < 50:
            continue
        ins[r.chrom].append((r.pos, L))
        if (r.chrom, r.pos, r.id) not in dupkeys or L > 50_000:
            continue
        a0, b0, k = copy_interval(r.chrom, r.pos, seq, fa)
        if s == hq_sample and not in_hq(hq, r.chrom, a0, b0):
            continue
        dups.append((r.chrom, a0, b0, L, "VNTR" if is_vntr(seq, k) else "tandem"))
    return dups, {c: np.array(v) for c, v in ins.items()}


def call_record(r):
    """(type, chrom, start, end, size) of a PASS DUP / INS call of 50 bp - 50 kb, else None."""
    if list(r.filter.keys()) not in ([], ["PASS"]):
        return None
    t = str(r.info.get("SVTYPE") or "").upper() if "SVTYPE" in r.info else ""
    a = r.alts[0] if r.alts else ""
    if not t or t in ("INDEL", "BND"):
        t = a.strip("<>").upper() if a.startswith("<") else ("DEL" if len(r.ref) > len(a) else "INS")
    t = "DUP" if t.startswith(("DUP", "TDUP")) else "INS" if t.startswith("INS") else t
    if t not in ("DUP", "INS"):
        return None
    try:
        n = r.info.get("SVLEN")
    except ValueError:
        n = None
    n = abs(int(n[0] if isinstance(n, tuple) else n)) if n is not None else (
        r.stop - r.pos if t == "DUP" else abs(len(a) - len(r.ref)))
    if not 50 <= n <= 50_000:
        return None
    b = r.pos + n if t == "DUP" else r.pos
    return (t, r.chrom, r.pos, b, n)


def calls(calls_dir: Path, tool, s):
    import pysam

    out = []
    for r in pysam.VariantFile(str(calls_dir / tool / f"{s}.vcf.gz")):
        c = call_record(r)
        if c is not None:
            out.append(c)
    return out


def score_sample(dups, ins, cs, hq, is_hq_sample, tot, nb):
    """Add one genome's recall / precision counts to tot (and the recall by length and subclass to nb)."""
    dc = defaultdict(list)
    ic = defaultdict(list)
    for t, c, a, b, n in cs:
        (dc if t == "DUP" else ic)[c].append((a, b, n))
    for c, a, b, L, sub in dups:
        f1 = any(ro(a, b, x, y) for x, y, _ in dc[c])
        f2 = f1 or any(min(abs(x - a), abs(x - b)) <= 500 or a <= x <= b for x, _, m in ic[c]
                       if min(m, L) >= 0.7 * max(m, L))
        tot["truth"] += 1
        tot["rec_dup"] += f1
        tot["rec_any"] += f2
        tot[f"truth_{sub}"] += 1
        tot[f"rec_{sub}"] += f1
        for key in ((lbin(L), "all"), (lbin(L), sub)):
            nb[key][0] += f1
            nb[key][1] += 1
    byc = defaultdict(list)
    for c, a, b, _L, _ in dups:
        byc[c].append((a, b))
    for t, c, a, b, n in cs:
        if t != "DUP" or (is_hq_sample and not in_hq(hq, c, a, b)):
            continue
        tot["calls"] += 1
        ok = any(ro(a, b, x, y) for x, y in byc[c])
        tot["strict"] += ok
        v = ins.get(c)
        if v is None:
            near = False
        else:
            pos_ok = (np.abs(v[:, 0] - a) <= 500) | (np.abs(v[:, 0] - b) <= 500) | ((v[:, 0] >= a) & (v[:, 0] <= b))
            near = bool((pos_ok & (np.minimum(v[:, 1], n) >= 0.5 * np.maximum(v[:, 1], n))).any())
        tot["loose"] += ok or near


def tool_row(tool, t) -> dict:
    r = dict(tool=tool, truth=t["truth"], recall_dup=round(t["rec_dup"] / t["truth"], 3),
             recall_dup_or_ins=round(t["rec_any"] / t["truth"], 3), truth_tandem=t["truth_tandem"],
             recall_tandem=round(t["rec_tandem"] / t["truth_tandem"], 3), truth_VNTR=t["truth_VNTR"],
             recall_VNTR=round(t["rec_VNTR"] / t["truth_VNTR"], 3), n_dup_calls=t["calls"],
             prec_strict=round(t["strict"] / t["calls"], 3) if t["calls"] else np.nan,
             prec_loose=round(t["loose"] / t["calls"], 3) if t["calls"] else np.nan)
    p, rc = r["prec_strict"], r["recall_dup"]
    r["f1_strict"] = round(2 * p * rc / (p + rc), 3) if p and rc else 0.0
    return r


def main(argv: list[str] | None = None) -> None:
    import pandas as pd
    import pysam

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls-dir", type=Path, required=True, help="<tool>/<S>.vcf.gz")
    ap.add_argument("--truth-dir", type=Path, required=True, help="<S>.vcf.gz: the sample truth sets")
    ap.add_argument("--class-dir", type=Path, help="<S>.class.tsv written by by_class.py (default: --truth-dir)")
    ap.add_argument("--hq-bed", required=True, help="HQ regions of the HQ sample (uncompressed BED)")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--tools", nargs="+", default=TOOLS)
    ap.add_argument("--suffix", default="", help="output file suffix (dup_only<suffix>.tsv)")
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    ap.add_argument("--hq-sample", default="NA12878")
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    hq = read_bed(a.hq_bed)

    fa = pysam.FastaFile(a.fasta)
    T = {s: truth(s, fa, a.truth_dir, a.class_dir or a.truth_dir, hq, a.hq_sample) for s in a.samples}
    rows, bins = [], []
    for tool in a.tools:
        tot = defaultdict(int)
        nb = defaultdict(lambda: [0, 0])
        for s in a.samples:
            dups, ins = T[s]
            score_sample(dups, ins, calls(a.calls_dir, tool, s), hq, s == a.hq_sample, tot, nb)
        r = tool_row(tool, tot)
        rows.append(r)
        for (b, sub), (tp, n) in nb.items():
            bins.append(dict(tool=tool, sub=sub, length=b, TP=tp, truth=n, recall=round(tp / n, 3)))
        print(r, flush=True)
    pd.DataFrame(rows).to_csv(a.out_dir / f"dup_only{a.suffix}.tsv", sep="\t", index=False)
    pd.DataFrame(bins).to_csv(a.out_dir / f"dup_only_bins{a.suffix}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
