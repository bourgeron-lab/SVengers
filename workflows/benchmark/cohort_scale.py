#!/usr/bin/env python3
"""Synthetic scale test of `svengers cohort-filter` (a script, not a unit test).

Generates a sites VCF of M sites and the genotype tables of N samples (text
and binary, the same values), a pedigree of trios, then runs cohort-filter:

- ``old-tsv``: the cohort-filter of a baseline revision (``--baseline-rev``,
  its src/svengers/cohort/metrics.py loaded against this checkout's package)
  on the text tables;
- ``new-tsv``: this checkout on the text tables (converted to binary first);
- ``new-npz``: this checkout on the binary tables (the production path:
  positioned reads on one descriptor held per table);
- ``new-npz-mmap``: the same through memory maps (``--mmap``);
- ``new-npz-reopen``: positioned reads opening the table for each read
  (cohort-filter's fallback under a low open-file limit);

each in its own process, timed, with its peak memory: the parent's and the
largest worker's maximum RSS (getrusage), and the peak of the summed RSS of
the process tree (sampled with ps every 0.2 s; it counts the pages the
workers share with the parent once per process, like the Nextflow trace).
The cohort VCFs are then compared as decompressed text, header included.

    uv run --offline python workflows/benchmark/cohort_scale.py \\
        --samples 500 --sites 100000 --jobs 16 --out-dir /scratch/cohort_scale

``--edge`` adds odd values (no-calls, missing CN/RD/RQ, extreme copy ratios,
saturating counts, absent rows) to check identity rather than speed.
"""

from __future__ import annotations

import argparse
import gzip
import importlib.util
import json
import os
import resource
import subprocess
import sys
import threading
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

CONTIGS = [(f"chr{k}", n) for k, n in zip(range(1, 23), (
    248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
    145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
    101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983, 50818468),
    strict=True)] + [("chrX", 156040895), ("chrY", 57227415)]

TSV_COLUMNS = [
    "site_id", "contig", "start", "end", "svtype",
    "sample", "gt", "gq", "cn", "cnq", "rd", "pe", "sr", "cig", "baf_n", "baf_dev",
    "own", "rq",
]


# ---------------------------------------------------------------- generation

def make_sites(path: Path, n_sites: int, seed: int) -> list[tuple]:
    import pysam

    from svengers.vcfout import add_coords_line, sv_record

    rng = np.random.default_rng(seed)
    lengths = np.array([n for _, n in CONTIGS], dtype=float)
    per = rng.multinomial(n_sites, lengths / lengths.sum())
    header = pysam.VariantHeader()
    header.add_line("##source=svengers-merge-synthetic")
    add_coords_line(header)
    for name, n in CONTIGS:
        header.contigs.add(name, length=n)
    for alt, desc in (("DEL", "Deletion"), ("DUP", "Duplication"), ("INV", "Inversion")):
        header.add_line(f'##ALT=<ID={alt},Description="{desc}">')
    header.info.add("SVTYPE", "1", "String", "Type of structural variant")
    header.info.add("END", "1", "Integer", "End position")
    header.info.add("SVLEN", "1", "Integer", "Signed length")
    header.info.add("NMEMBERS", "1", "Integer", "Number of clustered per-sample calls")
    header.info.add("NSAMPLES", "1", "Integer", "Number of distinct carrier samples")
    header.info.add("PRECISE_FRAC", "1", "Float", "Fraction of members with precise breakpoints")
    header.info.add("JUNC_FRAC", "1", "Float", "Fraction of members with junction evidence")
    sites = []
    k = 0
    with pysam.VariantFile(str(path), "wz", header=header) as out:
        for (contig, clen), n in zip(CONTIGS, per, strict=True):
            starts = np.sort(rng.integers(10_000, clen - 2_000_000, n))
            for start in starts:
                u = rng.random()
                svtype = "DEL" if u < 0.8 else ("DUP" if u < 0.97 else "INV")
                size = int(np.exp(rng.normal(6.5, 1.6))) + 50
                if rng.random() < 0.05:
                    size = int(rng.integers(10_000, 1_500_000))
                end = int(start) + size
                ns = 1 if rng.random() < 0.5 else int(rng.geometric(0.05))
                k += 1
                sid = f"svengers_site_{k}"
                rec = sv_record(out, contig, int(start), end, svtype, sid)
                rec.info["NMEMBERS"] = ns
                rec.info["NSAMPLES"] = ns
                rec.info["PRECISE_FRAC"] = round(float(rng.random()), 4)
                rec.info["JUNC_FRAC"] = round(float(rng.random()), 4)
                out.write(rec)
                sites.append((sid, contig, int(start), end, svtype, ns))
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return sites


def _sample_values(k: int, sites_arrays: dict, seed: int, edge: bool) -> dict:
    """Genotype columns of sample k (numpy, gtable layout; ``present``:
    the row exists)."""
    rng = np.random.default_rng(seed * 100_003 + k)
    contig, svtype, af = sites_arrays["contig"], sites_arrays["svtype"], sites_arrays["af"]
    n = len(af)
    male = k % 2 == 0
    is_x, is_y = contig == "chrX", contig == "chrY"
    ploidy = np.full(n, 2, dtype=np.int64)
    if male:
        ploidy[is_x | is_y] = 1
    else:
        ploidy[is_y] = 0
    present = ploidy > 0
    nalt = rng.binomial(2, af).astype(np.int64)
    nalt[ploidy == 1] = 2 * (rng.random(int((ploidy == 1).sum())) < af[ploidy == 1])
    nocall = rng.random(n) < 0.005
    gq = np.where(rng.random(n) < 0.8, 99, rng.integers(0, 99, n))
    is_del, is_dup, is_inv = svtype == "DEL", svtype == "DUP", svtype == "INV"
    copies = np.where(nalt == 2, ploidy, np.minimum(nalt, ploidy))
    cn = np.where(is_del, ploidy - copies, np.where(is_dup, ploidy + copies, -1))
    cn = np.where(is_inv, -1, cn)
    expected = np.where(is_del, (ploidy - copies) / np.maximum(ploidy, 1),
                        np.where(is_dup, (ploidy + copies) / np.maximum(ploidy, 1), 1.0))
    rd = np.round(np.abs(expected * rng.normal(1.0, 0.05, n)), 4)
    rd[is_inv] = np.nan
    rd[rng.random(n) < 0.01] = np.nan
    carrier = nalt > 0
    pe = np.where(carrier, rng.poisson(8, n) * (rng.random(n) < 0.7), rng.poisson(0.05, n))
    sr = np.where(carrier, rng.poisson(6, n), rng.poisson(0.05, n))
    rq = np.where(carrier, rng.integers(0, 10, n), 99)
    cnq = np.round(rng.random(n), 4)
    baf_n = rng.poisson(3, n)
    baf_dev = np.round(rng.random(n) * 0.5, 4)
    baf_dev[baf_n == 0] = np.nan
    if edge:
        u = rng.random(n)
        rd[u < 0.002] = 1e-5
        rd[(u >= 0.002) & (u < 0.004)] = 0.0
        rd[(u >= 0.004) & (u < 0.005)] = 12.5
        rd[(u >= 0.005) & (u < 0.0055)] = 1234567.0
        pe[(u >= 0.006) & (u < 0.007)] = 70_000
        cn[(u >= 0.007) & (u < 0.02)] = -1
        rq[(u >= 0.02) & (u < 0.03)] = -1
        present &= ~((u >= 0.03) & (u < 0.035))
        nocall |= (u >= 0.04) & (u < 0.06)
    nalt = np.where(nocall, -1, nalt)
    own = carrier & (rng.random(n) < 0.3)
    return {"present": present, "nalt": nalt, "gq": gq, "cn": cn, "cnq": cnq, "rd": rd,
            "pe": pe, "sr": sr, "cig": np.zeros(n, dtype=np.int64), "baf_n": baf_n,
            "baf_dev": baf_dev, "own": own, "rq": rq}


def _write_sample(task) -> None:
    k, sample, sites_file, seed, edge, out_dir, digest = task
    from svengers.cohort.gtable import COLUMNS, FLAG_GENOTYPED, FLAG_OWN, SCALE, save_table

    sa = np.load(sites_file, allow_pickle=False)
    sites_arrays = {"contig": sa["contig"], "svtype": sa["svtype"], "af": sa["af"]}
    v = _sample_values(k, sites_arrays, seed, edge)
    n = len(v["nalt"])
    # binary, as `svengers genotype` writes it
    cols = {name: np.full(n, fill, dtype=dt) for name, (dt, fill) in COLUMNS.items()}
    p = v["present"]
    cols["nalt"][p] = v["nalt"][p]
    cols["gq"][p] = np.minimum(v["gq"][p], 127)
    ok = p & (v["rq"] >= 0)
    cols["rq"][ok] = np.minimum(v["rq"][ok], 99)
    ok = p & (v["cn"] >= 0)
    cols["cn"][ok] = np.minimum(v["cn"][ok], 127)
    ok = p & (v["cn"] >= 0)
    cols["cnq"][ok] = np.round(v["cnq"][ok] * SCALE)
    cols["rd"][p] = v["rd"][p].astype(np.float32)
    for name in ("pe", "sr", "cig", "baf_n"):
        cols[name][p] = np.minimum(v[name][p], 65535)
    ok = p & ~np.isnan(v["baf_dev"])
    cols["baf_dev"][ok] = np.round(v["baf_dev"][ok] * SCALE)
    cols["flags"][p] = FLAG_GENOTYPED | np.where(v["own"][p], FLAG_OWN, 0)
    save_table(out_dir / "npz" / f"{sample}.gt.npz", cols, sample, digest, int(p.sum()))
    # text, as `svengers genotype --format tsv` writes it
    ids, contig, start, end, svtype = (sa["id"], sa["contig"], sa["start"], sa["end"],
                                       sa["svtype"])
    gts = {-1: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    lines = ["\t".join(TSV_COLUMNS) + "\n"]
    for i in np.flatnonzero(p):
        cn = int(v["cn"][i])
        rd = v["rd"][i]
        bd = v["baf_dev"][i]
        lines.append(
            f"{ids[i]}\t{contig[i]}\t{start[i]}\t{end[i]}\t{svtype[i]}\t{sample}\t"
            f"{gts[int(v['nalt'][i])]}\t{v['gq'][i]}\t{cn}\t"
            f"{float(v['cnq'][i]) if cn >= 0 else ''}\t"
            f"{'' if np.isnan(rd) else float(rd)}\t{v['pe'][i]}\t{v['sr'][i]}\t{v['cig'][i]}\t"
            f"{v['baf_n'][i]}\t{'' if np.isnan(bd) else float(bd)}\t{int(v['own'][i])}\t"
            f"{v['rq'][i]}\n"
        )
    (out_dir / "tsv" / f"{sample}.gt.tsv").write_text("".join(lines))


def generate(out_dir: Path, n_samples: int, n_sites: int, seed: int, edge: bool,
             jobs: int) -> None:
    from svengers.cohort.gtable import SiteList

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "tsv").mkdir(exist_ok=True)
    (out_dir / "npz").mkdir(exist_ok=True)
    t0 = time.time()
    sites = make_sites(out_dir / "sites.vcf.gz", n_sites, seed)
    rng = np.random.default_rng(seed + 1)
    # most sites rare (337k of 712k nominated by one genome in production)
    af = np.where(rng.random(len(sites)) < 0.6, 0.5 / max(n_samples, 1),
                  rng.beta(0.3, 3, len(sites)))
    sites_file = out_dir / "sites_arrays.npz"
    np.savez(sites_file, id=np.array([s[0] for s in sites]),
             contig=np.array([s[1] for s in sites]), start=np.array([s[2] for s in sites]),
             end=np.array([s[3] for s in sites]), svtype=np.array([s[4] for s in sites]),
             af=af)
    digest = SiteList(out_dir / "sites.vcf.gz", ids=False).digest
    samples = [f"S{k:05d}" for k in range(n_samples)]
    tasks = [(k, s, sites_file, seed, edge, out_dir, digest) for k, s in enumerate(samples)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(_write_sample, tasks))
    # trios of samples 4f (father), 4f+1 (mother), 4f+2 (son); even samples are men
    ped = []
    for f in range(n_samples // 4):
        dad, mum, kid = samples[4 * f], samples[4 * f + 1], samples[4 * f + 2]
        fam = f"F{f:05d}"
        ped += [f"{fam}\t{dad}\t0\t0\t1\t1", f"{fam}\t{mum}\t0\t0\t2\t1",
                f"{fam}\t{kid}\t{dad}\t{mum}\t1\t2"]
    (out_dir / "ped.tsv").write_text("\n".join(ped) + "\n")
    for kind in ("tsv", "npz"):
        (out_dir / f"{kind}.list").write_text(
            "\n".join(str(out_dir / kind / f"{s}.gt.{kind}") for s in samples) + "\n")
    size = {kind: sum(p.stat().st_size for p in (out_dir / kind).iterdir())
            for kind in ("tsv", "npz")}
    print(f"generated {n_samples} samples x {len(sites)} sites in {time.time() - t0:.0f} s: "
          f"text tables {size['tsv'] / 1e9:.2f} GB, binary {size['npz'] / 1e9:.2f} GB",
          flush=True)


# ---------------------------------------------------------------- one run

def _load_baseline(path: Path):
    """A metrics.py of an earlier revision, as a module of this package
    (its relative imports resolve to this checkout)."""
    spec = importlib.util.spec_from_file_location("svengers.cohort._baseline_metrics", path)
    mod = importlib.util.module_from_spec(spec)
    mod.__package__ = "svengers.cohort"
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _maxrss_mb(who: int) -> float:
    r = resource.getrusage(who).ru_maxrss
    return r / 1e6 if sys.platform == "darwin" else r / 1e3   # bytes on macOS, kB on Linux


def run_one(args) -> None:
    from svengers.ped import parse_ped

    if args.reopen:   # as where the open-file limit is below one per table
        from svengers.cohort import gtable

        gtable.allow_open_files = lambda n: False
    if args.baseline:
        run = _load_baseline(Path(args.baseline)).run_cohort_filter
    else:
        from svengers.cohort.metrics import run_cohort_filter as run
    tables = Path(args.tables).read_text().split()
    t0 = time.time()
    kw = {"mmap": True} if args.mmap else {}
    counts = run(args.sites, tables, args.out, pedigree=parse_ped(args.ped), jobs=args.jobs, **kw)
    wall = time.time() - t0
    print(json.dumps({"wall_s": wall, "parent_maxrss_mb": _maxrss_mb(resource.RUSAGE_SELF),
                      "worker_maxrss_mb": _maxrss_mb(resource.RUSAGE_CHILDREN),
                      "counts": counts}))


def _tree_rss_mb(root: int) -> float:
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True,
                         text=True).stdout
    kids: dict[int, list[int]] = {}
    rss: dict[int, int] = {}
    for line in out.splitlines():
        pid, ppid, r = (int(x) for x in line.split())
        kids.setdefault(ppid, []).append(pid)
        rss[pid] = r
    total, todo = 0, [root]
    while todo:
        p = todo.pop()
        total += rss.get(p, 0)
        todo += kids.get(p, [])
    return total / 1e3


def measure(name: str, cmd: list[str]) -> dict:
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    peak = [0.0]
    stop = threading.Event()

    def sample():
        while not stop.is_set():
            peak[0] = max(peak[0], _tree_rss_mb(proc.pid))
            stop.wait(0.2)

    th = threading.Thread(target=sample, daemon=True)
    th.start()
    out, _ = proc.communicate()
    stop.set()
    th.join()
    if proc.returncode:
        raise SystemExit(f"{name} failed ({proc.returncode})")
    res = json.loads(out.strip().splitlines()[-1])
    res["tree_rss_peak_mb"] = peak[0]
    return res


def _text(path: Path) -> bytes:
    with gzip.open(path, "rb") as fh:
        return fh.read()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", type=int, default=500)
    ap.add_argument("--sites", type=int, default=100_000)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--edge", action="store_true", help="odd values, for identity checks")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--baseline-rev", default="origin/dev/3.0",
                    help="git revision whose cohort-filter is 'old' ('' skips it)")
    ap.add_argument("--variants", default="old-tsv,new-tsv,new-npz")
    ap.add_argument("--regenerate", action="store_true")
    # internal: one run in a child process
    ap.add_argument("--_run", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--baseline", help=argparse.SUPPRESS)
    ap.add_argument("--reopen", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--mmap", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--tables", help=argparse.SUPPRESS)
    ap.add_argument("--out", help=argparse.SUPPRESS)
    ap.add_argument("--ped", help=argparse.SUPPRESS)
    ap.add_argument("--sites-vcf", dest="sites_path", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args._run:
        args.sites = args.sites_path
        run_one(args)
        return

    d = args.out_dir
    if args.regenerate or not (d / "npz.list").exists():
        generate(d, args.samples, args.sites, args.seed, args.edge, args.jobs)
    variants = [v for v in args.variants.split(",") if v]
    baseline = None
    if "old-tsv" in variants:
        if not args.baseline_rev:
            variants.remove("old-tsv")
        else:
            root = Path(__file__).resolve().parents[2]
            src = subprocess.run(
                ["git", "-C", str(root), "show",
                 f"{args.baseline_rev}:src/svengers/cohort/metrics.py"],
                capture_output=True, text=True, check=True).stdout
            baseline = d / "baseline_metrics.py"
            baseline.write_text(src)
    results = {}
    for v in variants:
        impl, kind, *opt = v.split("-")
        out = d / f"cohort.{v}.vcf.gz"
        cmd = [sys.executable, __file__, "--out-dir", str(d), "--_run",
               "--tables", str(d / f"{kind}.list"), "--out", str(out),
               "--ped", str(d / "ped.tsv"), "--sites-vcf", str(d / "sites.vcf.gz"),
               "--jobs", str(args.jobs)]
        if impl == "old":
            cmd += ["--baseline", str(baseline)]
        cmd += [f"--{o}" for o in opt]   # mmap, reopen
        res = measure(v, cmd)
        results[v] = res
        print(f"{v:8s} wall {res['wall_s']:8.1f} s   parent maxrss {res['parent_maxrss_mb']:8.0f} MB"
              f"   largest worker {res['worker_maxrss_mb']:8.0f} MB"
              f"   process tree (sum of RSS) {res['tree_rss_peak_mb']:8.0f} MB", flush=True)
    ref = variants[0]
    ref_text = _text(d / f"cohort.{ref}.vcf.gz")
    for v in variants[1:]:
        same = _text(d / f"cohort.{v}.vcf.gz") == ref_text
        counts_same = results[v]["counts"] == results[ref]["counts"]
        print(f"{v} vs {ref}: decompressed VCF {'IDENTICAL' if same else 'DIFFERENT'}, "
              f"counts {'identical' if counts_same else 'DIFFERENT'}")
    (d / "results.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    os.environ.setdefault("PYTHONHASHSEED", "0")
    main()
