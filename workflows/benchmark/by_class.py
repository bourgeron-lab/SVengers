"""Platinum arm with duplications separated from insertions.
The CEPH-1463 truth has no DUP record: a duplication is an INS whose inserted sequence copies the adjacent reference.
Each truth INS is classed
  DUP   >= 80 % of the inserted sequence's 21-mers (k = 11 under 63 bp) occur in the reference within L + 50 bp of the
        insertion point (tandem duplication, VNTR/STR expansion included)
  INS   otherwise (novel sequence, mobile elements, dispersed duplications)
DEL and INV keep their truth type. From the Truvari outputs of the paper protocol (--typeignore):
  recall_<class>     tp-base + fn by truth class, pooled over the 4 genomes
  n_/prec_<type>     calls by the tool's own type (DEL / DUP / INV / INS), share matched to any truth record
  prec_DUP_dup       share of DUP calls matched to a truth DUP-class record (Truvari MatchId)
  f1_DEL, f1_DUP     2PR/(P+R) with recall of the truth class and precision of the same call type
  by_class_bins.tsv  the HQ sample (NA12878, HQ regions) recall by truth class x length
Ported from the harness's runs/_platinum/by_class.py, logic unchanged. The truth classes are cached in
CLASS_DIR/<S>.class.tsv (read back when present; eval_dup.py reads them too).
    python by_class.py --eval-dir EVAL --truth-dir TRUTH --fasta REF --out-dir OUT [--class-dir DIR]
      -> by_class.tsv, by_class_bins.tsv, <class-dir>/<S>.class.tsv"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import numpy as np

SAMPLES = ["NA12878", "NA12879", "NA12881", "NA12882"]
DROP = ["svengers", "svengers_inv", "svengers_inv_v3"]   # experimental tool directories of the reference runs


def kmers(s, k):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def svlen(r):
    n = r.info.get("SVLEN")
    n = n[0] if isinstance(n, tuple) else n
    return abs(int(n)) if n is not None else abs(len(r.ref) - len(r.alts[0]))


def ins_class(r, fa):
    """(class, fraction of the inserted k-mers found next to the insertion point) of one truth INS record."""
    a = r.alts[0]
    ins = (a[1:] if a[0] == r.ref[0] else a).upper()
    L, k = len(ins), 21 if len(ins) >= 63 else 11
    p = r.pos  # 0-based position right after the anchor base
    win = fa.fetch(r.chrom, max(0, p - L - 50), p + L + 50).upper()
    q = kmers(ins, k)
    frac = len(q & kmers(win, k)) / len(q) if q else 0.0
    return ("DUP" if frac >= 0.8 else "INS"), frac


def classify(s, fa, truth_dir: Path, class_dir: Path):
    import pandas as pd
    import pysam

    out = class_dir / f"{s}.class.tsv"
    if out.exists():
        d = pd.read_csv(out, sep="\t")
        return {(r.chrom, r.pos, r.id): r.cls for r in d.itertuples()}
    rows = []
    for r in pysam.VariantFile(str(truth_dir / f"{s}.vcf.gz")):
        t = r.info.get("SVTYPE")
        cls, frac = t, np.nan
        if t == "INS":
            cls, frac = ins_class(r, fa)
        rows.append(dict(chrom=r.chrom, pos=r.pos, id=r.id, svtype=t, svlen=svlen(r), cls=cls, frac=frac))
    d = pd.DataFrame(rows)
    d.to_csv(out, sep="\t", index=False)
    return {(x.chrom, x.pos, x.id): x.cls for x in d.itertuples()}


def calltype(r):
    t = str(r.info.get("SVTYPE") or "").upper() if "SVTYPE" in r.info else ""
    if not t or t in ("INDEL", "BND"):
        a = r.alts[0] if r.alts else ""
        t = a.strip("<>").upper() if a.startswith("<") else ("DEL" if len(r.ref) > len(a) else "INS")
    for k in ("DEL", "INS", "INV"):
        if t.startswith(k):
            return k
    return "DUP" if t.startswith(("DUP", "TDUP")) or t == "CNV" else t


def lbin(n):
    return "50-100" if n < 100 else "100-500" if n < 500 else "500-1000" if n < 1000 else ">=1000"


def mid(r):
    m = r.info.get("MatchId")
    return ",".join(m) if isinstance(m, tuple) else m


def class_row(tool: str, tb: Counter, fn: Counter, tc: Counter, fp: Counter, tcd: Counter) -> dict:
    r = {"tool": tool}
    for k in ("DEL", "DUP", "INS", "INV"):
        r[f"truth_{k}"] = tb[k] + fn[k]
        r[f"recall_{k}"] = round(tb[k] / (tb[k] + fn[k]), 3) if tb[k] + fn[k] else None
    for k in ("DEL", "DUP", "INV", "INS"):
        n = tc[k] + fp[k]
        r[f"n_{k}"] = n
        r[f"prec_{k}"] = round(tc[k] / n, 3) if n else None
    r["prec_DUP_dup"] = round(tcd["DUP"] / r["n_DUP"], 3) if r["n_DUP"] else None
    for k in ("DEL", "DUP"):
        p, rc = r[f"prec_{k}"], r[f"recall_{k}"]
        r[f"f1_{k}"] = round(2 * p * rc / (p + rc), 3) if p and rc else 0.0
    return r


def tables(eval_dir: Path, cls: dict, samples: list[str], hq_sample: str, drop: set[str]):
    import pysam

    rows, bins = [], []
    for d in sorted(eval_dir.iterdir()):
        if d.name == "truth" or d.name in drop or not all((d / s / "summary.json").exists() for s in samples):
            continue
        tb, fn, tc, fp, tcd = Counter(), Counter(), Counter(), Counter(), Counter()
        nb = {}
        for s in samples:
            base_cls = {}
            for kind in ("tp-base", "fn"):
                for r in pysam.VariantFile(str(d / s / f"{kind}.vcf.gz")):
                    c = cls[s].get((r.chrom, r.pos, r.id), r.info.get("SVTYPE"))
                    (tb if kind == "tp-base" else fn)[c] += 1
                    if kind == "tp-base":
                        base_cls[mid(r)] = c
                    if s == hq_sample:
                        for key in ((c, lbin(svlen(r))), ("all", lbin(svlen(r)))):
                            nb.setdefault(key, [0, 0])[0 if kind == "tp-base" else 1] += 1
            for kind in ("tp-comp", "fp"):
                for r in pysam.VariantFile(str(d / s / f"{kind}.vcf.gz")):
                    t = calltype(r)
                    (tc if kind == "tp-comp" else fp)[t] += 1
                    if kind == "tp-comp" and t == "DUP" and base_cls.get(mid(r)) == "DUP":
                        tcd["DUP"] += 1
        rows.append(class_row(d.name, tb, fn, tc, fp, tcd))
        for (c, b), (tp, f) in nb.items():
            bins.append(dict(tool=d.name, cls=c, length=b, TP=tp, truth=tp + f, recall=round(tp / (tp + f), 3)))
    return rows, bins


def main(argv: list[str] | None = None) -> None:
    import pandas as pd
    import pysam

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-dir", type=Path, required=True)
    ap.add_argument("--truth-dir", type=Path, required=True, help="<S>.vcf.gz: the sample truth sets")
    ap.add_argument("--class-dir", type=Path, help="cache of the truth classes <S>.class.tsv (default: --truth-dir)")
    ap.add_argument("--fasta", required=True, help="reference FASTA of the truth set")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    ap.add_argument("--hq-sample", default="NA12878")
    ap.add_argument("--drop", nargs="*", default=DROP, help="tool directories left out")
    a = ap.parse_args(argv)
    class_dir = a.class_dir or a.truth_dir
    class_dir.mkdir(parents=True, exist_ok=True)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    fa = pysam.FastaFile(a.fasta)
    cls = {s: classify(s, fa, a.truth_dir, class_dir) for s in a.samples}
    for s in a.samples:
        print(s, Counter(cls[s].values()))
    rows, bins = tables(a.eval_dir, cls, a.samples, a.hq_sample, set(a.drop))
    df = pd.DataFrame(rows).sort_values("f1_DEL", ascending=False)
    df.to_csv(a.out_dir / "by_class.tsv", sep="\t", index=False)
    pd.DataFrame(bins).to_csv(a.out_dir / "by_class_bins.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(df[["tool", "truth_DUP", "truth_INS", "recall_DEL", "recall_DUP", "recall_INS", "recall_INV", "n_DUP",
              "prec_DUP", "prec_DUP_dup", "f1_DEL", "f1_DUP"]].to_string(index=False))


if __name__ == "__main__":
    main()
