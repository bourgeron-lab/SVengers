"""Compute resources per tool and genome.
  resources.tsv       per tool: SLURM jobs, median wall time and CPU time (h), peak RSS (GB, max over jobs), from
                      sacct (the .batch steps of COMPLETED jobs; parsing as the harness's runs/_platinum/summarize.py)
                      + the rows of a frozen table for the tools not measured here (the other callers)
  resources_time.tsv  per /usr/bin/time -v log (<dir>/[<run>/]<sample>/<step>.time): wall, CPU (user + system) and peak RSS
    python resources.py --out-dir OUT [--jobs TOOL=JOBID[,JOBID]] [--names TOOL=JOBNAME --start DATE]
        [--names-from-dir DIR --name-pattern 'pl_{tool}' --user USER] [--frozen resources.tsv] [--time-dir TOOL=DIR]"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
from pathlib import Path

import numpy as np

SACCT_FIELDS = "JobID,State,ElapsedRaw,TotalCPU,MaxRSS"


def cpu_seconds(c: str) -> float:
    """sacct TotalCPU ([D-]HH:MM:SS[.ms] or MM:SS.ms) in seconds."""
    h = c.split("-")
    days = int(h[0]) if len(h) > 1 else 0
    hms = h[-1].split(":")
    return sum(float(x) * 60 ** i for i, x in enumerate(reversed(hms))) + 86400 * days


def parse_sacct(lines: list[str]):
    """(elapsed s, cpu s, maxrss GB) lists over the COMPLETED .batch steps of `sacct -n -P -o SACCT_FIELDS`."""
    el, cpu, rss = [], [], []
    for line in lines:
        j, st, e, c, m = line.split("|")
        if j.endswith(".batch") and st == "COMPLETED":
            el.append(int(e))
            cpu.append(cpu_seconds(c))
            rss.append(float(m.rstrip("K")) / 1e6 if m.endswith("K") else np.nan)
    return el, cpu, rss


def summary_row(tool: str, el, cpu, rss) -> dict | None:
    if not el:
        return None
    return {"tool": tool, "jobs": len(el), "wall_h_median": round(np.median(el) / 3600, 2),
            "cpu_h_median": round(np.median(cpu) / 3600, 2), "maxrss_gb_max": round(np.nanmax(rss), 1)}


def sacct(args: list[str]) -> list[str]:
    q = subprocess.run(["sacct", "-n", "-P", *args, "-o", SACCT_FIELDS], capture_output=True, text=True)
    return q.stdout.splitlines()


_TIME = {"wall": re.compile(r"Elapsed \(wall clock\) time .*: (.+)$"),
         "user": re.compile(r"User time \(seconds\): ([\d.]+)"),
         "sys": re.compile(r"System time \(seconds\): ([\d.]+)"),
         "rss": re.compile(r"Maximum resident set size \(kbytes\): (\d+)"),
         "status": re.compile(r"Exit status: (\d+)")}


def parse_time_v(text: str) -> dict:
    """Wall, CPU (s) and peak RSS (GB) of one GNU /usr/bin/time -v report."""
    got = {}
    for line in text.splitlines():
        for k, rx in _TIME.items():
            m = rx.search(line.strip())
            if m:
                got[k] = m.group(1)
    if "wall" not in got:
        return {}
    wall = cpu_seconds(got["wall"])
    return {"wall_s": round(wall, 1), "cpu_s": round(float(got.get("user", 0)) + float(got.get("sys", 0)), 1),
            "maxrss_gb": round(int(got.get("rss", 0)) / 1e6, 2), "exit": int(got.get("status", -1))}


def time_rows(tool: str, d: Path) -> list[dict]:
    """One row per <step>.time under d (<sample>/<step>.time, or deeper: run/<sample>/<step>.time)."""
    out = []
    for f in sorted(d.rglob("*.time")):
        r = parse_time_v(f.read_text(errors="replace"))
        if r:
            run = f.parent.parent.relative_to(d).as_posix()
            out.append({"tool": tool if run == "." else f"{tool}:{run}", "sample": f.parent.name, "step": f.stem,
                        **r})
    return out


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--jobs", action="append", default=[], metavar="TOOL=JOBID[,JOBID]")
    ap.add_argument("--names", action="append", default=[], metavar="TOOL=JOBNAME")
    ap.add_argument("--names-from-dir", type=Path, help="one tool per sub-directory (job name --name-pattern)")
    ap.add_argument("--name-pattern", default="pl_{tool}")
    ap.add_argument("--start", default="", help="sacct -S for --names (default: sacct's own)")
    ap.add_argument("--user", default="", help="sacct -u for --names (default: sacct's own, the current user)")
    ap.add_argument("--frozen", help="resources.tsv of the tools not measured here (rows kept as they are)")
    ap.add_argument("--time-dir", action="append", default=[], metavar="TOOL=DIR",
                    help="/usr/bin/time -v logs DIR/<sample>/<step>.time")
    a = ap.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    queries = [(t, ["-j", ids]) for t, ids in (x.split("=", 1) for x in a.jobs)]
    names = [tuple(x.split("=", 1)) for x in a.names]
    if a.names_from_dir:
        names += [(d.name, a.name_pattern.format(tool=d.name)) for d in sorted(a.names_from_dir.iterdir()) if d.is_dir()]
    queries += [(t, ["--name", n, *(["-S", a.start] if a.start else []), *(["-u", a.user] if a.user else [])])
                for t, n in names]
    res = [r for t, q in queries if (r := summary_row(t, *parse_sacct(sacct(q)))) is not None]
    measured = {r["tool"] for r in res}
    cols = ["tool", "jobs", "wall_h_median", "cpu_h_median", "maxrss_gb_max"]
    frozen = []
    if a.frozen and Path(a.frozen).exists():
        with open(a.frozen) as fh:
            frozen = [r for r in csv.DictReader(fh, delimiter="\t") if r["tool"] not in measured]
    with open(a.out_dir / "resources.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(frozen + res)
    for r in res:
        print(r)

    tr = [r for x in a.time_dir for r in time_rows(*_split(x))]
    if tr:
        with open(a.out_dir / "resources_time.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, list(tr[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(tr)


def _split(x: str) -> tuple[str, Path]:
    t, d = x.split("=", 1)
    return t, Path(d)


if __name__ == "__main__":
    main()
