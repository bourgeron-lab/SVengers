"""Platinum arm, per SV type, pooled over the 4 samples (Truvari outputs of the paper protocol):
  recall by truth type (DEL / INS / INV) from tp-base + fn
  precision by call type (DEL / DUP / INV / INS) from tp-comp + fp; the truth has no DUP records (duplications are
  INS there), so a DUP call is a TP when Truvari (--typeignore) matched it to a truth event, typically an INS.
Ported from the harness's runs/_platinum/by_type.py, logic unchanged.
    python by_type.py --eval-dir EVAL --out-dir OUT   -> by_type.tsv"""

from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

SAMPLES = ["NA12878", "NA12879", "NA12881", "NA12882"]


def typ(r):
    t = str(r.info.get("SVTYPE") or "").upper() if "SVTYPE" in r.info else ""
    if not t or t in ("INDEL", "BND"):
        a = r.alts[0] if r.alts else ""
        if a.startswith("<"):
            t = a.strip("<>").upper()
        else:
            t = "DEL" if len(r.ref) > len(a) else "INS"
    for k in ("DEL", "INS", "INV"):
        if t.startswith(k):
            return k
    if t.startswith("DUP") or t.startswith("TDUP") or t == "CNV":
        return "DUP"
    return t


def count(f):
    import pysam

    c = Counter()
    if f.exists():
        with pysam.VariantFile(str(f)) as v:
            for r in v:
                c[typ(r)] += 1
    return c


def type_row(tool: str, tb: Counter, fn: Counter, tc: Counter, fp: Counter) -> dict:
    r = {"tool": tool}
    for k in ("DEL", "INS", "INV"):
        r[f"recall_{k}"] = round(tb[k] / (tb[k] + fn[k]), 3) if tb[k] + fn[k] else None
    for k in ("DEL", "DUP", "INV", "INS"):
        n = tc[k] + fp[k]
        r[f"n_{k}"] = n
        r[f"prec_{k}"] = round(tc[k] / n, 3) if n else None
    p, rc = r["prec_DEL"], r["recall_DEL"]
    r["f1_DEL"] = round(2 * p * rc / (p + rc), 3) if p and rc else None
    return r


def rows(eval_dir: Path, samples: list[str]) -> list[dict]:
    out = []
    for d in sorted(eval_dir.iterdir()):
        if d.name == "truth" or not all((d / s / "summary.json").exists() for s in samples):
            continue
        tb, fn, tc, fp = Counter(), Counter(), Counter(), Counter()
        for s in samples:
            tb += count(d / s / "tp-base.vcf.gz")
            fn += count(d / s / "fn.vcf.gz")
            tc += count(d / s / "tp-comp.vcf.gz")
            fp += count(d / s / "fp.vcf.gz")
        out.append(type_row(d.name, tb, fn, tc, fp))
    return out


def main(argv: list[str] | None = None) -> None:
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows(a.eval_dir, a.samples)).sort_values("f1_DEL", ascending=False)
    df.to_csv(a.out_dir / "by_type.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
