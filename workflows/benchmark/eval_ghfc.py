"""Internal arm: recall of IGV-curated CNVs (eye-validated, all >= 10 kb) in a set of normal genomes, per tool.
Calls: per tool, a path template with {sample} (and {s1} / {s2}, the sample name's last and second-to-last
characters, for sharded sample directories): VCF (any SV VCF with SVTYPE DEL / DUP / CNV) or, for a path ending in
.bed, a WisecondorX aberrations BED.
A curated event is found when
  ro50   one PASS call of the same type (DEL / DUP) has reciprocal overlap >= 0.5 with it
  cov50  PASS calls of the same type together cover >= 50 % of it (tolerates fragmented calls)
  any    as cov50 with calls at any FILTER
Truvari (paper parameters) is not used here: its default sizemax of 50 kb would drop every curated event.
Also per genome: PASS DEL/DUP >= 10 kb (a call-volume proxy for specificity) and hits on the "absent" curated events.
Caveat: the curated events were drawn from WisecondorX candidates (and checked in IGV), which favours WisecondorX.
Ported from the harness's runs/_platinum/eval_ghfc.py, logic unchanged.
    python eval_ghfc.py --samples SAMPLES.tsv --truth PER_EVENT.tsv --out-dir OUT --call TOOL=TEMPLATE [...]
      -> OUT/{per_event,recall,volume}.tsv
SAMPLES.tsv: a `sample` column. PER_EVENT.tsv: sample, contig, start, end, svtype (DEL / DUP), validation
(present / absent)."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path


def call_path(template: str, s: str) -> Path:
    return Path(template.format(sample=s, s1=s[-1], s2=s[-2]))


def norm_type(t, alt):
    t = (t or "").upper()
    if not t and alt:
        t = alt.strip("<>").upper()
    if t.startswith("DEL") or t in ("LOSS", "CNV:LOSS"):
        return "DEL"
    if t.startswith("DUP") or t.startswith("TDUP") or t in ("GAIN", "CNV:GAIN", "INVDUP"):
        return "DUP"
    if t == "CNV" and alt:
        a = alt.upper()
        return "DEL" if "DEL" in a or "LOSS" in a else "DUP" if "DUP" in a or "GAIN" in a else None
    return None


def load_bed(p: Path):
    """WisecondorX aberrations BED -> {(chrom, type): [(start, end, True)]}."""
    d = defaultdict(list)
    with open(p) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(h)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            c = f[ix["chr"]] if f[ix["chr"]].startswith("chr") else "chr" + f[ix["chr"]]
            k = f[ix["source"]].strip().lower()
            if k in ("gain", "loss"):
                d[(c, "DUP" if k == "gain" else "DEL")].append((int(f[ix["start"]]), int(f[ix["end"]]), True))
    return d


def load(p: Path):
    """{(chrom, type): [(start, end, is_pass)]} for DEL/DUP >= 50 bp, all contigs."""
    import pysam

    if not p.exists():
        return None
    if p.name.endswith(".bed"):
        return load_bed(p)
    d = defaultdict(list)
    with pysam.VariantFile(str(p), drop_samples=True) as v:
        for r in v:
            alt = r.alts[0] if r.alts else ""
            t = norm_type(r.info.get("SVTYPE") if "SVTYPE" in r.info else None, alt)
            if t is None:
                continue
            end = r.stop
            if "END" in r.info and r.info["END"] is not None:
                end = int(r.info["END"])
            elif "SVLEN" in r.info and r.info["SVLEN"] is not None:
                n = r.info["SVLEN"]
                n = abs(n[0] if isinstance(n, tuple) else n)
                end = r.start + n
            if end - r.start < 50:
                continue
            flt = list(r.filter)
            d[(r.chrom, t)].append((r.start, end, flt in ([], ["PASS"])))
    return d


def found(ev_s, ev_e, calls, need_pass):
    """(ro50, cov50) for one curated interval against [(s, e, pass)]."""
    iv = [(a, b) for a, b, ok in calls if (ok or not need_pass) and a < ev_e and b > ev_s]
    if not iv:
        return False, False
    L = ev_e - ev_s
    ro = any(min(b, ev_e) - max(a, ev_s) >= 0.5 * max(L, b - a) for a, b in iv)
    segs = sorted((max(a, ev_s), min(b, ev_e)) for a, b in iv)
    tot = 0
    cs, ce = segs[0]
    for a, b in segs[1:]:
        if a > ce:
            tot += ce - cs
            cs, ce = a, b
        else:
            ce = max(ce, b)
    tot += ce - cs
    return ro, tot >= 0.5 * L


def evaluate(per, samples, tools: list[tuple[str, str]]):
    """per_event rows and per-genome volume rows (lists of dicts)."""
    rows, vol = [], []
    for tool, template in tools:
        for s in samples:
            d = load(call_path(template, s))
            if d is None:
                continue
            n10 = sum(1 for k, v in d.items() for a, b, ok in v if ok and b - a >= 10_000)
            vol.append({"tool": tool, "sample": s, "pass_ge10kb": n10,
                        "pass_all": sum(1 for v in d.values() for a, b, ok in v if ok)})
            for _, e in per[per["sample"] == s].iterrows():
                calls = d.get((e.contig, e.svtype), [])
                ro, cov = found(e.start, e.end, calls, True)
                _, anyc = found(e.start, e.end, calls, False)
                rows.append({"tool": tool, "sample": s, "contig": e.contig, "start": e.start, "end": e.end,
                             "svtype": e.svtype, "validation": e.validation, "size": e.end - e.start, "ro50": ro,
                             "cov50": cov, "any": anyc})
    return rows, vol


def main(argv: list[str] | None = None) -> None:
    import pandas as pd

    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", required=True, help="TSV with a `sample` column")
    ap.add_argument("--truth", required=True, help="curated events, per_event.tsv")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--call", action="append", required=True, metavar="TOOL=TEMPLATE",
                    help="call path template of one tool, repeatable (evaluated in this order)")
    a = ap.parse_args(argv)
    tools = [tuple(c.split("=", 1)) for c in a.call]
    out_dir = a.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    samples = list(pd.read_csv(a.samples, sep="\t")["sample"])

    per = pd.read_csv(a.truth, sep="\t")
    per = per[per["sample"].isin(samples)].reset_index(drop=True)
    rows, vol = evaluate(per, samples, tools)
    pe = pd.DataFrame(rows)
    pe.to_csv(out_dir / "per_event.tsv", sep="\t", index=False)
    pres = pe[pe.validation == "present"]
    rec = pres.groupby(["tool", "svtype"])[["ro50", "cov50", "any"]].mean().unstack("svtype").round(3)
    rec.columns = [f"{m}_{t}" for m, t in rec.columns]
    allr = pres.groupby("tool")[["ro50", "cov50", "any"]].mean().round(3).add_suffix("_all")
    nev = pres.groupby("tool").size().rename("n_present")
    absent = pe[pe.validation == "absent"].groupby("tool")["cov50"].sum().rename("absent_hit_cov50")
    v = pd.DataFrame(vol).groupby("tool")[["pass_ge10kb", "pass_all"]].median().add_prefix("median_")
    out = pd.concat([nev, allr, rec, absent, v], axis=1).sort_values("cov50_all", ascending=False)
    out.to_csv(out_dir / "recall.tsv", sep="\t")
    pd.DataFrame(vol).to_csv(out_dir / "volume.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(out.to_string())


if __name__ == "__main__":
    main()
