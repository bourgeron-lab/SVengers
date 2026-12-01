"""Platinum Pedigree arm, figures in the spirit of the paper (Genome Biology 2026, s13059-026-04219-3, Fig. 2-4).
Inputs (TABLES): overall.tsv (summarize.py), resources.tsv (resources.py), by_class.tsv + by_class_bins.tsv
(by_class.py), dup_only*.tsv (eval_dup.py), inv_only.tsv (eval_inv.py).
Highlight: the SVengers tool under test (--highlight) blue, ClinSV and WisecondorX (the two tools added to the paper's
list) orange, the paper's tools grey. Figure 5 replaces the accounting of Octopus (24 per-contig jobs per genome) and
ClinSV (its re-runs) by the per-genome figures of the reference runs (two fixed rows).
Ported from the harness's runs/_platinum/figures.py, drawing unchanged; the tool names, the highlighted tool and
its legend are arguments.
    python figures.py --tables TABLES --out-dir OUT --highlight svengers_TAG [--label TOOL=NAME] [--rename OLD=NEW]
      -> OUT/fig{1..5}_*.png"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, INK2, MUTED, GRID, AXIS, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"
BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#a9a8a2"
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
NAME = {"clinsv": "ClinSV", "wisecondorx": "WisecondorX", "manta": "Manta", "dysgu": "dysgu",
        "svaba": "SvABA", "octopus": "Octopus", "tiddit": "TIDDIT", "delly": "DELLY", "gridss": "GRIDSS",
        "lumpy": "LUMPY", "smoove": "smoove", "tardis": "TARDIS", "popdel": "PopDel", "wham": "Wham",
        "cnvpytor": "CNVpytor"}
# experimental SVengers directories of the reference runs (svengers28 is the one shown there)
DROP = ["svengers", "svengers27", "svengers_fix", "svengers_inv", "svengers_inv_v3"]
HL, HL_LABEL, RENAME, INV_SET = "svengers28", "SVengers v2.8", {}, "NA12879"


def name(t):
    return NAME.get(t, t)


def color(t):
    return BLUE if t == HL else ORANGE if t in ("clinsv", "wisecondorx") else GREY


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK})


def legend(ax, loc="lower right"):
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(color=BLUE, label=HL_LABEL), Patch(color=ORANGE, label="added (ClinSV, WisecondorX)"),
                       Patch(color=GREY, label="tools of the paper")], loc=loc, frameon=False, fontsize=8)


def hbars(ax, labels, vals, cols, err=None, fmt="{:.2f}", xmax=None):
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, xerr=err, color=cols, height=0.7, edgecolor=SURF, linewidth=1,
            error_kw=dict(ecolor=INK2, elinewidth=1, capsize=2))
    ax.set_yticks(y, labels)
    for yi, v, t in zip(y, vals, labels, strict=True):
        ax.text(v + (xmax or max(vals)) * 0.01 + (0 if err is None else 0.01), yi, fmt.format(v), va="center",
                fontsize=7.5, color=INK2, fontweight="bold" if t == "SVengers" else None)
    for lab in ax.get_yticklabels():
        if lab.get_text() == "SVengers":
            lab.set_fontweight("bold")
            lab.set_color(INK)
    ax.xaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    if xmax:
        ax.set_xlim(0, xmax)


def draw(P: Path, out: Path) -> None:
    # Figure 1: overall precision / recall / F1, mean +- SE over the 4 samples ----------------------------------------
    ov = pd.read_csv(P / "overall.tsv", sep="\t")
    ov = ov[~ov.tool.isin(DROP)].copy()
    ov["name"] = ov.tool.map(name)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
    ax = axes[0]
    r = np.linspace(0.005, 1, 200)
    for f in (0.1, 0.2, 0.3, 0.4, 0.5):
        p = f * r / (2 * r - f)
        ok = (p > 0) & (p <= 1)
        ax.plot(r[ok], p[ok], color=GRID, lw=0.8, zorder=0)
        ax.text(0.47, f * 0.47 / (2 * 0.47 - f) if 2 * 0.47 > f else 1, f"F1 {f}", fontsize=7, color=MUTED, va="bottom")
    for _, x in ov.iterrows():
        ax.errorbar(x.recall_mean, x.precision_mean, xerr=x.recall_se, yerr=x.precision_se, fmt="o", ms=7,
                    color=color(x.tool), mec=SURF, mew=1.5, ecolor=color(x.tool), elinewidth=1, zorder=3)
    off = {"Manta": (4, 4), "dysgu": (5, -9), "SvABA": (5, 3), "Octopus": (5, -3), "SVengers": (6, -3), "TIDDIT": (5, -9),
           "DELLY": (5, 3), "ClinSV": (5, -3), "GRIDSS": (5, -8), "LUMPY": (5, -4), "smoove": (5, 4), "TARDIS": (5, -3),
           "PopDel": (-36, 2), "Wham": (5, -3), "CNVpytor": (5, -3), "WisecondorX": (5, 2)}
    for _, x in ov.iterrows():
        dx, dy = off.get(x["name"], (5, 3))
        ax.annotate(x["name"], (x.recall_mean, x.precision_mean), xytext=(dx, dy), textcoords="offset points", fontsize=7.5,
                    color=INK if x.tool == HL else INK2, fontweight="bold" if x.tool == HL else None)
    ax.set_xlim(0, 0.5)
    ax.set_ylim(0, 1.0)
    ax.set_xlabel("recall (mean of 4 genomes)")
    ax.set_ylabel("precision (mean of 4 genomes)")
    ax.set_title("A  Precision vs recall, all SV types, 50 bp - 50 kb", loc="left")
    legend(ax, "upper right")
    ax = axes[1]
    o = ov.sort_values("f1_mean", ascending=False)
    hbars(ax, list(o["name"]), list(o.f1_mean), [color(t) for t in o.tool], err=list(o.f1_se), xmax=0.5)
    ax.set_xlabel("F1 (mean +- SE, 4 genomes)")
    ax.set_title("B  F1 score", loc="left")
    fig.suptitle("Platinum Pedigree (NA12878, NA12879, NA12881, NA12882), Truvari 4.2.2 as in the paper", x=0.01, ha="left",
                 fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(out / "fig1_overall.png", dpi=200)
    plt.close(fig)

    # Figure 2: recall by length and class (heat maps); DUP and INS separated --------------------------------------------
    # DEL / INS / INV / all: Truvari (paper protocol), NA12878 HQ regions, truth INS split by by_class.py (INS = non-tandem)
    # DUP: eval_dup.py (DUP-specific matching on the copy), simple tandem duplications, pooled over the 4 genomes
    bc = pd.read_csv(P / "by_class_bins.tsv", sep="\t")
    du = pd.read_csv(P / "dup_only_bins.tsv", sep="\t")
    LB = ["50-100", "100-500", "500-1000", ">=1000"]
    order = list(o.tool)
    PAN = [("all", "All types", "NA12878, Truvari"), ("DEL", "Deletions", "NA12878, Truvari"),
           ("DUP", "Tandem duplications", "4 genomes, copy RO >= 0.5"), ("INS", "Insertions (non-tandem)", "NA12878, Truvari"),
           ("INV", "Inversions", "NA12878, Truvari")]
    fig, axes = plt.subplots(1, 5, figsize=(17, 5.8), sharey=True)
    for ax, (c, title, sub) in zip(axes, PAN, strict=True):
        src = du[du["sub"] == "tandem"] if c == "DUP" else bc[bc.cls == c]
        m = src.pivot(index="tool", columns="length", values="recall").reindex(index=order, columns=LB)
        tr = src.groupby("length").truth.first().reindex(LB)
        im = ax.imshow(m.values, cmap=matplotlib.colors.ListedColormap(SEQ), vmin=0, vmax=0.7, aspect="auto")
        for i in range(m.shape[0]):
            for j in range(m.shape[1]):
                v = m.values[i, j]
                if np.isfinite(v):
                    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7,
                            color="#ffffff" if v >= 0.35 else INK, fontweight="bold" if order[i] == HL else None)
        ax.set_xticks(range(4), [f"{b.replace('>=', '≥')}\nn={int(n)}" for b, n in zip(LB, tr, strict=True)], fontsize=7)
        ax.set_title(f"{title}\n", loc="left")
        ax.text(0, 1.015, sub, transform=ax.transAxes, fontsize=7.5, color=INK2)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    axes[0].set_yticks(range(len(order)), [name(t) for t in order])
    for lab in axes[0].get_yticklabels():
        if lab.get_text() == "SVengers":
            lab.set_fontweight("bold")
            lab.set_color(INK)
    cb = fig.colorbar(im, ax=axes, fraction=0.012, pad=0.01)
    cb.set_label("recall")
    cb.outline.set_visible(False)
    fig.suptitle("Recall by SV length (bp) and class. The truth has no DUP record: an INS copying the adjacent reference is "
                 "a duplication (VNTR expansions apart, see fig. 3)", x=0.01, ha="left", fontsize=10.5, color=INK)
    fig.savefig(out / "fig2_recall_by_length.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Figure 3: per class, pooled over the 4 genomes ---------------------------------------------------------------------
    cl = pd.read_csv(P / "by_class.tsv", sep="\t")
    cl = cl[~cl.tool.isin(DROP)].copy()
    dp = pd.read_csv(P / "dup_only.tsv", sep="\t")
    dp = dp[~dp.tool.isin(DROP)].copy()
    fig, axes = plt.subplots(1, 4, figsize=(17, 5.4))
    ax = axes[0]
    for _, x in cl.iterrows():
        if x.n_DEL > 0:
            ax.scatter(x.recall_DEL, x.prec_DEL, s=50, color=color(x.tool), edgecolor=SURF, lw=1.5, zorder=3)
            dx, dy = {"octopus": (-36, -3), "delly": (-4, 6), "dysgu": (5, -9), "svaba": (5, 3), "manta": (5, 3)}.get(x.tool, (4, 2))
            ax.annotate(name(x.tool), (x.recall_DEL, x.prec_DEL), xytext=(dx, dy), textcoords="offset points", fontsize=7,
                        color=INK if x.tool == HL else INK2, fontweight="bold" if x.tool == HL else None)
    ax.set_xlim(0, 0.45)
    ax.set_ylim(0, 1)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("recall of truth deletions")
    ax.set_ylabel("precision of DEL calls")
    ax.set_title("A  Deletions (Truvari)", loc="left")
    legend(ax, "center left")
    d = cl.sort_values("f1_DEL", ascending=False)
    hbars(axes[1], [name(t) for t in d.tool], list(d.f1_DEL), [color(t) for t in d.tool], xmax=0.7)
    axes[1].set_title("B  Deletions: F1", loc="left")
    axes[1].set_xlabel("F1")
    ax = axes[2]
    for _, x in dp[dp.n_dup_calls > 0].iterrows():
        ax.plot([x.recall_tandem] * 2, [x.prec_strict, x.prec_loose], color=color(x.tool), lw=1.5, alpha=0.6, zorder=2)
        ax.scatter(x.recall_tandem, x.prec_strict, s=50, color=color(x.tool), edgecolor=SURF, lw=1.5, zorder=3)
        ax.scatter(x.recall_tandem, x.prec_loose, s=28, facecolor=SURF, edgecolor=color(x.tool), lw=1.5, zorder=3)
        dx, dy, ha = {"tiddit": (6, -3, "left"), HL: (-7, -3, "right"), "wham": (-7, -3, "right"),
                      "gridss": (-7, -3, "right"), "dysgu": (6, -3, "left"), "svaba": (6, -3, "left"),
                      "manta": (-7, -3, "right"), "smoove": (6, -3, "left"), "delly": (6, 3, "left"),
                      "clinsv": (8, -3, "left"), "tardis": (6, -5, "left"), "cnvpytor": (9, 2, "left"),
                      "wisecondorx": (9, -8, "left")}.get(x.tool, (6, -3, "left"))
        ax.annotate(f"{name(x.tool)} ({int(x.n_dup_calls)})", (x.recall_tandem, x.prec_strict), xytext=(dx, dy),
                    textcoords="offset points", fontsize=7, ha=ha, color=INK if x.tool == HL else INK2,
                    fontweight="bold" if x.tool == HL else None,
                    bbox=dict(boxstyle="square,pad=0.1", fc=SURF, ec="none", alpha=0.85), zorder=4)
    ax.set_xlim(0, 0.25)
    ax.set_ylim(0, 1)
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("recall of truth tandem duplications (DUP calls)")
    ax.set_ylabel("precision of PASS DUP calls")
    ax.set_title("C  Duplications (copy RO >= 0.5)", loc="left")
    ax.text(0.02, 0.98, "filled: matches a truth duplication\nopen: or a truth INS nearby (dispersed copy)", va="top",
            transform=ax.transAxes, fontsize=7, color=INK2)
    d = cl.sort_values("recall_INS", ascending=False)
    hbars(axes[3], [name(t) for t in d.tool], list(d.recall_INS), [color(t) for t in d.tool], xmax=0.25)
    axes[3].set_title("D  Insertions (non-tandem): recall", loc="left")
    axes[3].set_xlabel("recall (Truvari, any call type)")
    for a in (axes[1], axes[3]):
        for lab in a.get_yticklabels():
            if lab.get_text() == "SVengers":
                lab.set_fontweight("bold")
                lab.set_color(INK)
    fig.suptitle("Per class, pooled over the 4 genomes: deletions, tandem duplications and insertions evaluated apart",
                 x=0.01, ha="left", fontsize=11, color=INK)
    fig.tight_layout()
    fig.savefig(out / "fig3_by_type.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # Figure 4: inversions, INV-only evaluation (truth END = POS fixed), test genomes ---------------------------------
    iv = pd.read_csv(P / "inv_only.tsv", sep="\t")
    iv["tool"] = iv.tool.replace(RENAME)   # e.g. svengers27=svengers28: inversions identical in v2.8 (checked per record)
    iv = iv[iv.samples.str.contains(INV_SET)]
    rows = []
    for _, x in iv.iterrows():
        m = re.search(r"recall PASS ([\d.]+) .*strict ([\d.]+) loose ([\d.]+) \((\d+) calls", x.result)
        rows.append(dict(tool=x.tool, recall=float(m[1]), strict=float(m[2]), loose=float(m[3]), n=int(m[4])))
    iv = pd.DataFrame(rows)
    iv = iv[iv.n > 0]
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    for _, x in iv.iterrows():
        ax.plot([x.recall, x.recall], [x.strict, x.loose], color=color(x.tool), lw=1.5, alpha=0.6, zorder=2)
        ax.scatter(x.recall, x.strict, s=55, color=color(x.tool), edgecolor=SURF, lw=1.5, zorder=3)
        ax.scatter(x.recall, x.loose, s=30, facecolor=SURF, edgecolor=color(x.tool), lw=1.5, zorder=3)
        dx, dy, ha = {"svaba": (-7, -3, "right"), "tiddit": (-7, -3, "right"), HL: (7, -3, "left"),
                      "gridss": (7, -3, "left"), "delly": (5, -12, "left")}.get(x.tool, (5, -10, "left"))
        ax.annotate(f"{name(x.tool)} ({x.n})", (x.recall, x.strict), xytext=(dx, dy), textcoords="offset points", fontsize=7.5,
                    ha=ha, bbox=dict(boxstyle="square,pad=0.1", fc=SURF, ec="none", alpha=0.85), zorder=4,
                    color=INK if x.tool == HL else INK2, fontweight="bold" if x.tool == HL else None)
    r = np.linspace(0.005, 1, 200)
    for f in (0.2, 0.3, 0.4, 0.5):
        p = f * r / (2 * r - f)
        ok = (p > 0) & (p <= 1)
        ax.plot(r[ok], p[ok], color=GRID, lw=0.8, zorder=0)
        ax.text(0.78, f * 0.78 / (2 * 0.78 - f), f"F1 {f}", fontsize=7, color=MUTED)
    ax.set_xlim(0, 0.8)
    ax.set_ylim(0, 1)
    ax.set_xlabel("recall of truth inversions (PASS calls)")
    ax.set_ylabel("precision of PASS INV calls")
    ax.set_title("Inversions, test genomes NA12879/81/82 (120 truth INV, 50 bp - 50 kb)\n"
                 "filled: strict (matches a truth INV)   open: loose (or an assembly DEL/INS record at both ends)",
                 loc="left", fontsize=9)
    legend(ax, "upper right")
    fig.tight_layout()
    fig.savefig(out / "fig4_inversions.png", dpi=200)
    plt.close(fig)

    # Figure 5: resources per genome ------------------------------------------------------------------------------------
    rs = pd.read_csv(P / "resources.tsv", sep="\t")
    rs = rs[rs.tool != "octopus"]
    # Octopus ran as 24 per-contig jobs per genome: summed per genome (median of the 4); ClinSV from its sacct records
    # (bigwig..prioritize, the short prioritize-only re-runs not counted)
    rs = pd.concat([rs, pd.DataFrame([dict(tool="octopus", wall_h_median=10.38, cpu_h_median=63.6, maxrss_gb_max=11.7),
                                      dict(tool="clinsv", wall_h_median=7.88, cpu_h_median=30.5, maxrss_gb_max=37.2)])])
    rs["tool"] = rs.tool.replace(RENAME)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    d = rs.sort_values("cpu_h_median")
    hbars(axes[0], [name(t) for t in d.tool], list(d.cpu_h_median), [color(t) for t in d.tool], fmt="{:.1f}", xmax=75)
    axes[0].set_title("A  CPU time per genome (h, median)", loc="left")
    axes[0].set_xlabel("CPU hours")
    d = rs.sort_values("maxrss_gb_max")
    hbars(axes[1], [name(t) for t in d.tool], list(d.maxrss_gb_max), [color(t) for t in d.tool], fmt="{:.0f}", xmax=48)
    axes[1].set_title("B  Peak memory (GB, max over genomes)", loc="left")
    axes[1].set_xlabel("GB")
    legend(axes[0], "upper right")
    fig.suptitle("Compute per 30x genome (SLURM accounting; SVengers = call + filter)", x=0.01, ha="left", fontsize=11,
                 color=INK)
    fig.tight_layout()
    fig.savefig(out / "fig5_resources.png", dpi=200)
    plt.close(fig)


def main(argv: list[str] | None = None) -> None:
    global HL, HL_LABEL, RENAME, INV_SET, DROP
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True, help="directory of the summary tables")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--highlight", default=HL, help="the SVengers tool under test (drawn blue, named SVengers)")
    ap.add_argument("--highlight-label", default=HL_LABEL, help="its legend entry")
    ap.add_argument("--label", action="append", default=[], metavar="TOOL=NAME", help="display name of a tool")
    ap.add_argument("--drop", nargs="*", default=DROP, help="tools left out of figures 1 and 3")
    ap.add_argument("--rename", action="append", default=[], metavar="OLD=NEW",
                    help="tool renamed in inv_only.tsv and resources.tsv (e.g. svengers27=svengers28)")
    ap.add_argument("--inv-set", default=INV_SET, help="inv_only.tsv rows of the test set: samples containing this")
    a = ap.parse_args(argv)
    HL, HL_LABEL, INV_SET, DROP = a.highlight, a.highlight_label, a.inv_set, set(a.drop)
    RENAME = dict(x.split("=", 1) for x in a.rename)
    NAME[HL] = "SVengers"
    NAME.update(dict(x.split("=", 1) for x in a.label))
    a.out_dir.mkdir(parents=True, exist_ok=True)
    draw(a.tables, a.out_dir)
    print("FIGS_OK", sorted(p.name for p in a.out_dir.glob("*.png")))


if __name__ == "__main__":
    main()
