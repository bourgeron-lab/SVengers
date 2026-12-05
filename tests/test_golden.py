"""Golden-output test: the whole chain on a simulated trio, compared with the
expected outputs in ``tests/golden/``.

It protects every change from silently moving calls. A change that is meant
to move them regenerates the expected files and shows the diff in its pull
request:

    SVENGERS_UPDATE_GOLDEN=1 pytest tests/test_golden.py

The chain is the production one (Nextflow wrapper), each step a separate
`svengers` process: call on the fast path (CRAM for junctions, 1 kb depth and
VAF bedgraphs) for the three samples, filter with models/v15, mosaic, merge,
genotype (with the members table; binary .gt.npz tables), cohort-filter,
ped-annotate with the own calls, bnd, report with the family events and
export. The son is also called on the self-contained CRAM path (100 bp
bins, no bedgraph), and the genotype tables are also written as text and
assembled apart (same cohort VCF expected). No panel of
normals yet: the fixture has no normals to build one from.

Outputs are compared as text after normalisation: timestamps, paths and the
command line are dropped, and floats are rounded to 3 decimals so the same
code gives the same text on Linux and macOS.
"""

from __future__ import annotations

import difflib
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from golden_sim import SAMPLES, build_fixture

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = Path(__file__).resolve().parent / "golden"
UPDATE = os.environ.get("SVENGERS_UPDATE_GOLDEN") == "1"
MODEL = ROOT / "models" / "v15"

_FLOAT = re.compile(r"(?<![\w.])-?\d+\.\d+(?:[eE][-+]?\d+)?(?![\w.])")


def _round_floats(text: str) -> str:
    def fix(m: re.Match) -> str:
        v = round(float(m.group(0)), 3)
        return f"{v:.3f}".rstrip("0").rstrip(".") if v != 0 else "0"
    return _FLOAT.sub(fix, text)


def _svengers(*args, log: Path) -> None:
    cmd = [sys.executable, "-m", "svengers.cli", *map(str, args)]
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode:
        raise AssertionError(f"{' '.join(cmd[2:5])} failed ({r.returncode}):\n{log.read_text()[-3000:]}")


@pytest.fixture(scope="session")
def golden_fixture(tmp_path_factory) -> tuple[Path, dict]:
    base = tmp_path_factory.mktemp("golden")
    return base, build_fixture(base / "fixture")


@pytest.fixture(scope="session")
def golden_run(golden_fixture) -> Path:
    base, fx = golden_fixture
    fasta, ped = fx["fasta"], fx["pedigree"]
    run = base / "run"
    logs = base / "logs"
    logs.mkdir()
    res = base / "resources"
    for s in SAMPLES:
        f = fx["samples"][s]
        d = run / "samples" / s
        _svengers("call", "--sample", s, "--out-dir", d, "--fasta", fasta, "--resources", res,
                  "--cram", f["bam"], "--depth-bedgraph", f["depth"], "--vaf-bedgraph", f["vaf"],
                  log=logs / f"{s}.call.log")
        _svengers("filter", d / f"{s}.svengers.vcf.gz", "--store", d / f"{s}.evidence.zarr",
                  "--out", d / f"{s}.filtered.vcf.gz", "--model-dir", MODEL,
                  log=logs / f"{s}.filter.log")
        _svengers("mosaic", d / f"{s}.evidence.zarr", "--out", d / f"{s}.mosaic.tsv",
                  log=logs / f"{s}.mosaic.log")
    # the self-contained path: depth counted from the CRAM in 100 bp bins
    son = fx["samples"]["SON"]
    _svengers("call", "--sample", "SON", "--out-dir", base / "cram_path", "--fasta", fasta,
              "--resources", res, "--cram", son["bam"], log=logs / "SON.cram_path.log")

    cohort = run / "cohort"
    cohort.mkdir()
    _svengers("merge", *[run / "samples" / s / f"{s}.filtered.vcf.gz" for s in SAMPLES],
              "--out", cohort / "sites.vcf.gz", "--fasta", fasta, log=logs / "merge.log")
    gts, gts_text = [], []
    for s in SAMPLES:
        out = run / "genotypes" / f"{s}.gt.npz"
        out.parent.mkdir(exist_ok=True)
        _svengers("genotype", cohort / "sites.vcf.gz", "--store",
                  run / "samples" / s / f"{s}.evidence.zarr", "--out", out,
                  "--members", cohort / "sites.members.tsv.gz", log=logs / f"{s}.genotype.log")
        gts += ["--genotypes", out]
        # the text table (debugging, and the runs before 3.0) must give the same cohort VCF
        text = base / "genotypes_text" / f"{s}.gt.tsv"
        text.parent.mkdir(exist_ok=True)
        _svengers("genotype", cohort / "sites.vcf.gz", "--store",
                  run / "samples" / s / f"{s}.evidence.zarr", "--out", text, "--format", "tsv",
                  "--members", cohort / "sites.members.tsv.gz",
                  log=logs / f"{s}.genotype_text.log")
        gts_text += ["--genotypes", text]
    _svengers("cohort-filter", cohort / "sites.vcf.gz", *gts, "--out", cohort / "cohort.vcf.gz",
              "--pedigree", ped, log=logs / "cohort_filter.log")
    _svengers("cohort-filter", cohort / "sites.vcf.gz", *gts_text, "--out",
              base / "genotypes_text" / "cohort.vcf.gz", "--pedigree", ped,
              log=logs / "cohort_filter_text.log")
    _svengers("ped-annotate", cohort / "cohort.vcf.gz", "--pedigree", ped,
              "--out-report", cohort / "mendel_report.tsv",
              "--out-summary", cohort / "mendel_summary.tsv",
              "--calls-dir", run / "samples", log=logs / "ped.log")
    _svengers("bnd", "--run-dir", run, "--fasta", fasta, log=logs / "bnd.log")
    _svengers("report", run, "--pedigree", ped, "--family-events", "--out", run / "report.html",
              log=logs / "report.log")
    return base


# ---- normalised views of the outputs

def _vcf_records(path: Path) -> str:
    with gzip.open(path, "rt") as fh:
        lines = [ln for ln in fh if not ln.startswith("##")]
    return _round_floats("".join(lines))


def _vcf_header_keys(path: Path) -> str:
    """INFO / FORMAT / FILTER declarations: catches a renamed or dropped field."""
    with gzip.open(path, "rt") as fh:
        keep = [ln for ln in fh if re.match(r"##(INFO|FORMAT|FILTER|ALT)=", ln)]
    return "".join(sorted(keep))


def _tsv(path: Path) -> str:
    return _round_floats(path.read_text())


def _store_digest(store: Path) -> str:
    """Attributes (timestamps and paths dropped) and, per array, shape, dtype
    and a hash of its values (floats rounded to 3 decimals)."""
    import zarr

    g = zarr.open_group(str(store), mode="r")
    attrs = {k: v for k, v in dict(g.attrs).items() if k not in ("created", "pon", "command")}
    lines = [_round_floats(json.dumps(attrs, sort_keys=True, indent=1))]

    def walk(gr, prefix=""):
        for name, arr in sorted(gr.arrays(), key=lambda x: x[0]):
            a = np.asarray(arr[:])
            if a.dtype.kind == "f":
                a = np.round(a.astype(np.float64), 3)
            h = hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]
            lines.append(f"{prefix}{name}\t{arr.shape}\t{arr.dtype}\t{h}")
        for name, sub in sorted(gr.groups(), key=lambda x: x[0]):
            walk(sub, f"{prefix}{name}/")

    walk(g)
    return "\n".join(lines) + "\n"


def _outputs(base: Path) -> dict[str, str]:
    run = base / "run"
    out: dict[str, str] = {}
    for s in SAMPLES:
        d = run / "samples" / s
        out[f"{s}.calls.vcf.txt"] = _vcf_records(d / f"{s}.svengers.vcf.gz")
        out[f"{s}.filtered.vcf.txt"] = _vcf_records(d / f"{s}.filtered.vcf.gz")
        out[f"{s}.mosaic.tsv"] = _tsv(d / f"{s}.mosaic.tsv")
        out[f"{s}.bnd.tsv"] = _tsv(d / f"{s}.bnd.tsv")
        out[f"{s}.terminal.tsv"] = _tsv(d / f"{s}.terminal.tsv")
        out[f"{s}.store.txt"] = _store_digest(d / f"{s}.evidence.zarr")
    out["SON.cram_path.calls.vcf.txt"] = _vcf_records(base / "cram_path" / "SON.svengers.vcf.gz")
    out["SON.cram_path.store.txt"] = _store_digest(base / "cram_path" / "SON.evidence.zarr")
    cohort = run / "cohort"
    out["sites.vcf.txt"] = _vcf_records(cohort / "sites.vcf.gz")
    out["cohort.vcf.txt"] = _vcf_records(cohort / "cohort.vcf.gz")
    out["cohort.vcf.header.txt"] = _vcf_header_keys(cohort / "cohort.vcf.gz")
    out["filtered.vcf.header.txt"] = _vcf_header_keys(run / "samples" / "SON" / "SON.filtered.vcf.gz")
    out["mendel_report.tsv"] = _tsv(cohort / "mendel_report.tsv")
    out["mendel_summary.tsv"] = _tsv(cohort / "mendel_summary.tsv")
    fam = run / "families" / "FAM1"
    out["FAM1.export.tsv"] = _tsv(fam / "FAM1.svengers.tsv")
    out["FAM1.export.qc.tsv"] = _tsv(fam / "FAM1.svengers.qc.tsv")
    meta = json.loads((fam / "FAM1.svengers.json").read_text())
    for key in ("generated", "svengers_version", "vedette_version"):   # change every release
        meta.pop(key, None)
    out["FAM1.export.json"] = json.dumps(meta, sort_keys=True, indent=1) + "\n"
    return out


def test_golden_outputs(golden_run):
    produced = _outputs(golden_run)
    if UPDATE:
        GOLDEN.mkdir(exist_ok=True)
        for old in GOLDEN.iterdir():
            if old.name not in produced and old.suffix in (".txt", ".tsv", ".json"):
                old.unlink()
        for name, text in produced.items():
            (GOLDEN / name).write_text(text)
        pytest.skip(f"golden files written to {GOLDEN}")
    diffs = []
    missing = sorted(set(produced) - {p.name for p in GOLDEN.iterdir()}) if GOLDEN.exists() else []
    if missing:
        pytest.fail(f"no expected file for {missing}: run with SVENGERS_UPDATE_GOLDEN=1")
    for name, text in produced.items():
        expected = (GOLDEN / name).read_text()
        if text != expected:
            diffs.append("".join(difflib.unified_diff(
                expected.splitlines(True), text.splitlines(True),
                fromfile=f"golden/{name}", tofile=f"produced/{name}", n=1)))
    if diffs:
        pytest.fail(
            f"{len(diffs)} output(s) differ from tests/golden (if intended: "
            "SVENGERS_UPDATE_GOLDEN=1 pytest tests/test_golden.py, and explain the diff "
            "in the pull request):\n" + "\n".join(diffs)[:20000]
        )


def test_text_genotype_tables_give_the_same_cohort_vcf(golden_run):
    """The binary genotype tables (.gt.npz) and the text ones give the same
    cohort VCF, byte for byte once decompressed (header included), but for where
    each sample's ploidy came from: a text table carries no store ploidy, and the
    fixture has too few chrX sites to tell, so its sexes are the pedigree's."""
    def text(p: Path) -> bytes:
        with gzip.open(p, "rb") as fh:
            return fh.read()

    binary = text(golden_run / "run" / "cohort" / "cohort.vcf.gz")
    from_text = text(golden_run / "genotypes_text" / "cohort.vcf.gz")
    assert binary.count(b"Source=store") == 3 and from_text.count(b"Source=pedigree") == 3
    assert binary.replace(b"Source=store", b"") == from_text.replace(b"Source=pedigree", b"")
    assert len(binary.splitlines()) > 50


@pytest.mark.parametrize("path", ["fast", "cram"])
def test_reference_tracks_equal_the_bruteforce(golden_fixture, golden_run, path):
    """The son's ref/span, ref/gap and depth_allmq, as `call` wrote them on both paths,
    equal the brute-force reference (tests/ref_tracks_bruteforce.py) on chr2, which
    carries a tandem duplication, a 500 bp deletion and an inversion."""
    from ref_tracks_bruteforce import ref_tracks

    from svengers.config import ExtractConfig
    from svengers.extract.store import EvidenceStore, InsertModel

    _, fx = golden_fixture
    store = (golden_run / "run" / "samples" / "SON" / "SON.evidence.zarr" if path == "fast"
             else golden_run / "cram_path" / "SON.evidence.zarr")
    s = EvidenceStore(store)
    insert = InsertModel(mu=s.meta["insert_mu"], sigma=s.meta["insert_sigma"], n_pairs=0,
                         read_length=s.meta["read_length"])
    want = ref_tracks(str(fx["samples"]["SON"]["bam"]), str(fx["fasta"]), "chr2", 700_000,
                      insert, ExtractConfig(), count_depth=path == "cram")
    assert np.array_equal(s.ref_span("chr2")["count"], want["span"])
    assert np.array_equal(s.ref_gap("chr2")["count"], want["gap"])
    assert np.array_equal(s.depth_allmq("chr2"), want["depth_allmq"])
    assert 15 < np.median(want["span"]) < 30 and np.median(want["gap"]) > 5


def test_fixture_events_are_called(golden_run):
    """Sanity of the fixture itself, independent of the expected files: the
    clear-cut deletions are found in the right carriers. If this fails, the
    simulation broke, not the method."""
    calls = {}
    for s in SAMPLES:
        with gzip.open(golden_run / "run" / "samples" / s / f"{s}.svengers.vcf.gz", "rt") as fh:
            calls[s] = {
                (f[0], int(f[1])) for f in (ln.split("\t") for ln in fh if not ln.startswith("#"))
            }
    # VCF POS is the padding base: the event's first base - 1, 1-based = start (0-based)
    assert ("chr1", 200_000) in calls["DAD"] and ("chr1", 200_000) in calls["SON"]
    assert ("chr1", 400_000) in calls["SON"] and ("chr1", 400_000) not in calls["DAD"] | calls["MUM"]
    assert all(("chr1", 600_000) in calls[s] for s in SAMPLES)


def _junction_arrays(store: Path) -> dict[str, np.ndarray]:
    """Every array of the junction groups of a store (all but depth, BAF, mask)."""
    import zarr

    g = zarr.open_group(str(store), mode="r")
    out = {}
    for contig, cg in g.groups():
        for name, sub in cg.groups():
            if name in ("baf", "baf_track"):
                continue
            for arr_name, arr in sub.arrays():
                out[f"{contig}/{name}/{arr_name}"] = np.asarray(arr[:])
    return out


def test_recall_from_store_carries_the_evidence_over(golden_fixture, golden_run, tmp_path):
    """`call --evidence-store`: from the son's store, the same calls and every
    junction array copied, the schema 0.8 ones included; from the same store
    taken back to schema 0.7 (no strand, oea, cig_ins, cig end/net,
    read_length, complete), the same calls again, and no 0.8 array made up."""
    import shutil

    import zarr

    base, fx = golden_fixture
    son = fx["samples"]["SON"]
    src = golden_run / "run" / "samples" / "SON" / "SON.evidence.zarr"
    calls = _vcf_records(golden_run / "run" / "samples" / "SON" / "SON.svengers.vcf.gz")

    def recall(store: Path, out: Path, *extra) -> Path:
        _svengers("call", "--sample", "SON", "--out-dir", out, "--fasta", fx["fasta"],
                  "--resources", base / "resources", "--depth-bedgraph", son["depth"],
                  "--vaf-bedgraph", son["vaf"], "--evidence-store", store, *extra,
                  log=tmp_path / f"{out.name}.log")
        return out / "SON.evidence.zarr"

    def allmq(store: Path) -> dict[str, np.ndarray]:
        g = zarr.open_group(str(store), mode="r")
        return {c: np.asarray(cg["depth_allmq"][:]) for c, cg in g.groups()
                if "depth_allmq" in cg}

    new = recall(src, tmp_path / "recall")
    assert _vcf_records(tmp_path / "recall" / "SON.svengers.vcf.gz") == calls
    want, got = _junction_arrays(src), _junction_arrays(new)
    assert sorted(got) == sorted(want) and any("/oea/" in k for k in got)
    assert any(k.endswith("/ref/span") for k in got) and any(k.endswith("/ref/gap") for k in got)
    for k in want:
        assert got[k].dtype == want[k].dtype and np.array_equal(got[k], want[k]), k
    meta = zarr.open_group(str(new), mode="r").attrs
    src_meta = zarr.open_group(str(src), mode="r").attrs
    assert meta["complete"] is True and meta["read_length"] == 150.0
    # the reference tracks' definition and the all-MAPQ depth come along
    for key in ("ref_span_stride", "ref_span_anchor", "ref_span_min_mapq", "ref_gap_stride",
                "ref_gap_z", "ref_gap_mate_rule", "depth_allmq_source", "depth_allmq_min_mapq"):
        assert meta[key] == src_meta[key], key
    assert src_meta["depth_allmq_source"] == "scan-fallback"
    want_allmq = allmq(src)
    assert sorted(allmq(new)) == sorted(want_allmq) == ["chr1", "chr2", "chrX"]
    for c, values in allmq(new).items():
        assert values.dtype == np.float32 and np.array_equal(values, want_allmq[c]), c

    # with a mosdepth -Q 0 bedgraph (here the depth bedgraph itself), depth_allmq is it
    new = recall(src, tmp_path / "recall_q0", "--depth-allmq-bedgraph", son["depth"])
    meta = zarr.open_group(str(new), mode="r").attrs
    assert meta["depth_allmq_source"] == f"bedgraph:{Path(son['depth']).name}"
    g = zarr.open_group(str(new), mode="r")
    for c, values in allmq(new).items():
        assert np.array_equal(values, g[c]["depth_raw"][:]), c

    old = tmp_path / "old.evidence.zarr"
    shutil.copytree(src, old)
    root = zarr.open_group(str(old), mode="r+")
    for contig in ("chr1", "chr2", "chrX"):
        for path in ("oea", "cig_ins", "pe/strand", "cig/end", "cig/net", "ref", "depth_allmq"):
            if (old / contig / path).exists():
                shutil.rmtree(old / contig / path)
    del root.attrs["complete"], root.attrs["read_length"]
    for key in [k for k in root.attrs if k.startswith(("ref_", "depth_allmq_"))]:
        del root.attrs[key]
    root.attrs["schema_version"] = "0.7"
    new = recall(old, tmp_path / "recall07")
    # the same calls; without reference tracks the genotype falls back to the
    # negative binomial on the alt count, so only the sample column may differ,
    # and it has no RR / RP
    def sites(text: str) -> list[str]:
        return ["\t".join(ln.split("\t")[:8]) for ln in text.splitlines()]
    recalled = _vcf_records(tmp_path / "recall07" / "SON.svengers.vcf.gz")
    assert sites(recalled) == sites(calls)
    assert ":RR:RP" not in recalled and ":RR:RP" in calls
    got = _junction_arrays(new)
    assert not any(k.split("/")[1] in ("oea", "cig_ins", "ref")
                   or k.endswith(("/strand", "/end", "/net")) for k in got)
    assert sorted(got) == sorted(_junction_arrays(old))
    assert allmq(new) == {}
    meta = zarr.open_group(str(new), mode="r").attrs
    assert meta["complete"] is True and meta["read_length"] is None
    assert not any(k.startswith(("ref_", "depth_allmq_")) for k in meta)
