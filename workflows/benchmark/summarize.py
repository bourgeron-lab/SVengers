"""Platinum Pedigree arm, tables as in the paper (Genome Biology 2026, s13059-026-04219-3, Fig. 2):
  overall.tsv   per tool: precision, recall, F1 per sample and mean +- standard error over the samples
  bins.tsv      the HQ sample (NA12878, HQ regions): TP and recall by SV length (50-100, 100-500, 500-1000,
                >=1000 bp) and by type (DEL, INS, INV) x length, from Truvari's tp-base / fn
The paper's own figures for the tools it ran are printed beside ours (paper_* columns) to check the reproduction.
Ported from the harness's runs/_platinum/summarize.py, logic unchanged; the resources table moved to
resources.py.
    python summarize.py --eval-dir EVAL --out-dir OUT   (EVAL/<tool>/<sample>/summary.json, Truvari outputs)"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

SAMPLES = ["NA12878", "NA12879", "NA12881", "NA12882"]
# paper, Results ("Overall performance"): mean recall / precision / F1 over the 4 samples, where stated
PAPER = {"dragen": (0.36, 0.87, 0.51), "manta": (0.26, None, 0.41), "dysgu": (0.26, None, 0.37),
         "svaba": (0.23, None, 0.35), "smoove": (None, 0.94, None), "lumpy": (None, 0.91, None),
         "popdel": (None, 0.90, None)}


def overall_rows(eval_dir: Path, samples: list[str]) -> list[dict]:
    rows = []
    for d in sorted(eval_dir.iterdir()):
        if d.name == "truth" or not d.is_dir():
            continue
        r = {"tool": d.name}
        vals = {"precision": [], "recall": [], "f1": []}
        for s in samples:
            f = d / s / "summary.json"
            if not f.exists():
                continue
            with open(f) as fh:
                j = json.load(fh)
            for k in vals:
                v = j.get(k) or 0.0
                vals[k].append(v)
                r[f"{k}_{s}"] = round(v, 3)
            r[f"TP_{s}"], r[f"FP_{s}"], r[f"FN_{s}"] = j.get("TP-base"), j.get("FP"), j.get("FN")
        r["n"] = len(vals["f1"])
        for k, v in vals.items():
            if v:
                r[f"{k}_mean"] = round(float(np.mean(v)), 3)
                r[f"{k}_se"] = round(float(np.std(v, ddof=1) / np.sqrt(len(v))), 3) if len(v) > 1 else np.nan
        pr = PAPER.get(d.name, (None, None, None))
        r["paper_recall"], r["paper_precision"], r["paper_f1"] = pr
        rows.append(r)
    return rows


def length_bin(n):
    return "50-100" if n < 100 else "100-500" if n < 500 else "500-1000" if n < 1000 else ">=1000"


def svinfo(rec):
    t = rec.info.get("SVTYPE")
    n = rec.info.get("SVLEN")
    n = abs(n[0] if isinstance(n, tuple) else n) if n is not None else abs(len(rec.ref) - len(rec.alts[0]))
    if t is None:
        t = "DEL" if len(rec.ref) > len(rec.alts[0]) else "INS"
    return t, n


def bin_rows(eval_dir: Path, hq_sample: str) -> list[dict]:
    import pysam

    bins = []
    for d in sorted(eval_dir.iterdir()):
        base = d / hq_sample
        if d.name == "truth" or not (base / "tp-base.vcf.gz").exists():
            continue
        cnt = {}
        for kind in ("tp-base", "fn"):
            for rec in pysam.VariantFile(str(base / f"{kind}.vcf.gz")):
                t, n = svinfo(rec)
                for key in (("all", length_bin(n)), (t, length_bin(n))):
                    cnt.setdefault(key, [0, 0])[0 if kind == "tp-base" else 1] += 1
        for (t, b), (tp, fn) in cnt.items():
            bins.append({"tool": d.name, "svtype": t, "length": b, "TP": tp, "truth": tp + fn,
                         "recall": round(tp / (tp + fn), 3) if tp + fn else np.nan})
    return bins


def main(argv: list[str] | None = None) -> None:
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--eval-dir", type=Path, required=True, help="<tool>/<sample>/ Truvari output directories")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--samples", nargs="+", default=SAMPLES)
    ap.add_argument("--hq-sample", default="NA12878", help="sample of bins.tsv (evaluated in its HQ regions)")
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    ov = pd.DataFrame(overall_rows(a.eval_dir, a.samples)).sort_values("f1_mean", ascending=False)
    ov.to_csv(a.out_dir / "overall.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 300)
    print(ov[["tool", "n", "precision_mean", "recall_mean", "f1_mean", "f1_se", "paper_precision", "paper_recall",
              "paper_f1"]].to_string(index=False))

    bt = pd.DataFrame(bin_rows(a.eval_dir, a.hq_sample))
    if len(bt):
        bt.to_csv(a.out_dir / "bins.tsv", sep="\t", index=False)
        for t in ("all", "DEL", "INS", "INV"):
            x = bt[bt.svtype == t].pivot(index="tool", columns="length", values="recall")
            print(f"\n{a.hq_sample} recall by length, {t}:")
            print(x[[c for c in ("50-100", "100-500", "500-1000", ">=1000") if c in x]].to_string())


if __name__ == "__main__":
    main()
