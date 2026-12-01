"""Inversion-only evaluation on the Platinum truth, without the encoding traps of a Truvari --typeignore run:
the truth's INV records carry END = POS (sawfish), the size in SVLEN, and the same event is often also present
as assembly DEL/INS records (PAV / pggb). Here
  truth     INV records, END = POS + |SVLEN|, 50 bp - 50 kb (the paper's Truvari scope); the HQ sample (NA12878)
            within the HQ BED (truth interval inside one region)
  recall    a call (PASS, or any FILTER) with both breakpoints within max(500 bp, 10 % of the size) of a truth INV
  precision PASS calls 50 bp - 50 kb (NA12878: inside the HQ BED) matching a truth INV (strict), or matching one or
            having truth records of >= 50 bp starting within 500 bp of both breakpoints (loose: an assembly
            representation of the same rearrangement)
  tool      a caller's INV calls (CALLS/<tool>/<S>.vcf.gz, SVTYPE INV), for the same metrics
Ported from the harness's runs/_inv2/eval_platinum_inv.py, logic unchanged; inv_only.tsv holds, per tool and sample
set, the last line that script printed (the ALL line for several samples, the sample line for one).
    python eval_inv.py --calls-dir CALLS --truth-dir TRUTH --hq-bed BED --out OUT/inv_only.tsv [--tools ...]
      [--sets "NA12879 NA12881 NA12882" NA12878]"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from eval_dup import in_hq, read_bed

TOOLS = ["svengers27", "clinsv", "delly", "gridss", "dysgu", "svaba", "tiddit", "smoove", "lumpy", "manta", "wham",
         "tardis"]
SETS = ["NA12879 NA12881 NA12882", "NA12878"]


def svlen(r):
    n = r.info.get("SVLEN")
    n = n[0] if isinstance(n, tuple) else n
    return abs(int(n)) if n is not None else abs(len(r.ref) - len(r.alts[0]))


def calls_of(f: Path):
    import pysam

    out = []
    for r in pysam.VariantFile(str(f)):
        if "SVTYPE" not in r.info or not str(r.info["SVTYPE"]).startswith("INV"):
            continue
        out.append((r.chrom, r.pos, r.stop if r.stop > r.pos else r.pos + svlen(r),
                    list(r.filter.keys()) in ([], ["PASS"])))
    return out


def truth_of(f: Path, hq, is_hq_sample):
    """(truth INV intervals, {chrom: sorted starts of truth records >= 50 bp})."""
    import pysam

    truth, starts = [], defaultdict(list)
    for r in pysam.VariantFile(str(f)):
        n = svlen(r)
        if n >= 50:
            starts[r.chrom].append(r.pos)
        if r.info.get("SVTYPE") != "INV" or not 50 <= n <= 50_000:
            continue
        a, b = r.pos, r.pos + n
        if is_hq_sample and not in_hq(hq, r.chrom, a, b):
            continue
        truth.append((r.chrom, a, b))
    return truth, {c: np.sort(v) for c, v in starts.items()}


def match(c, a, b, pool):
    return any(c == x and abs(a - y) <= max(500, 0.1 * (b - a)) and abs(b - z) <= max(500, 0.1 * (b - a))
               for x, y, z in pool)


def score_sample(truth, starts, calls, hq, is_hq_sample) -> dict:
    by_c = defaultdict(list)
    for t in truth:
        by_c[t[0]].append(t)
    cp = [c for c in calls if c[3]]
    rec_p = sum(match(*t, [c[:3] for c in cp if c[0] == t[0]]) for t in truth)
    rec_a = sum(match(*t, [c[:3] for c in calls if c[0] == t[0]]) for t in truth)
    scope = [c for c in cp if 50 <= c[2] - c[1] <= 50_000 and (not is_hq_sample or in_hq(hq, *c[:3]))]
    strict = loose = 0
    for c, a, b, _ in scope:
        ok = match(c, a, b, by_c[c])
        strict += ok
        st = starts.get(c, np.zeros(0))
        near = lambda p, st=st: bool(len(st)) and np.abs(st - p).min() <= 500  # noqa: E731
        loose += ok or (near(a) and near(b))
    return {"truth": len(truth), "rec_pass": rec_p, "rec_any": rec_a, "calls": len(scope), "strict": strict,
            "loose": loose}


def sample_line(s, k) -> str:
    return (f"{s}: truth INV {k['truth']}, recall PASS {k['rec_pass'] / max(1, k['truth']):.3f} any "
            f"{k['rec_any'] / max(1, k['truth']):.3f} | PASS calls {k['calls']}, precision strict "
            f"{k['strict'] / max(1, k['calls']):.3f} loose {k['loose'] / max(1, k['calls']):.3f}")


def all_line(t) -> str:
    return (f"ALL: recall PASS {t['rec_pass'] / t['truth']:.3f} any {t['rec_any'] / t['truth']:.3f} | precision "
            f"strict {t['strict'] / max(1, t['calls']):.3f} loose {t['loose'] / max(1, t['calls']):.3f} "
            f"({t['calls']} calls, {t['truth']} truth)")


def evaluate(calls_dir: Path, truth_dir: Path, tool: str, samples: list[str], hq, hq_sample: str) -> list[str]:
    """The lines the original script printed, in order."""
    lines, tot = [], defaultdict(int)
    for s in samples:
        truth, starts = truth_of(truth_dir / f"{s}.vcf.gz", hq, s == hq_sample)
        k = score_sample(truth, starts, calls_of(calls_dir / tool / f"{s}.vcf.gz"), hq, s == hq_sample)
        for key, v in k.items():
            tot[key] += v
        lines.append(sample_line(s, k))
    if len(samples) > 1:
        lines.append(all_line(tot))
    return lines


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--calls-dir", type=Path, required=True, help="<tool>/<S>.vcf.gz")
    ap.add_argument("--truth-dir", type=Path, required=True, help="<S>.vcf.gz: the sample truth sets")
    ap.add_argument("--hq-bed", required=True)
    ap.add_argument("--hq-sample", default="NA12878")
    ap.add_argument("--tools", nargs="+", default=TOOLS)
    ap.add_argument("--sets", nargs="+", default=SETS, help="sample sets, each one space-separated string")
    ap.add_argument("--out", type=Path, required=True, help="inv_only.tsv")
    a = ap.parse_args(argv)
    hq = read_bed(a.hq_bed)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tool", "samples", "result"])
        for tool in a.tools:
            if not (a.calls_dir / tool).is_dir():
                print(f"{tool}: no calls, skipped")
                continue
            for st in a.sets:
                lines = evaluate(a.calls_dir, a.truth_dir, tool, st.split(), hq, a.hq_sample)
                print(tool, *lines, sep="\n  ", flush=True)
                w.writerow([tool, st, lines[-1]])


if __name__ == "__main__":
    main()
