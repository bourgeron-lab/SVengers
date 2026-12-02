"""The benchmark workflow (workflows/benchmark): pure logic of the ported summary scripts on tiny synthetic
inputs, and the driver's dry run. No cluster path, no Truvari, no pandas needed."""

from __future__ import annotations

import importlib
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "workflows" / "benchmark"
sys.path.insert(0, str(BENCH))
summarize = importlib.import_module("summarize")
by_type = importlib.import_module("by_type")
by_class = importlib.import_module("by_class")
eval_dup = importlib.import_module("eval_dup")
eval_inv = importlib.import_module("eval_inv")
eval_ghfc = importlib.import_module("eval_ghfc")
resources = importlib.import_module("resources")
bench = importlib.import_module("bench")


class Info(dict):
    pass


class Rec:
    """The few attributes of a pysam VariantRecord the scripts read."""

    def __init__(self, chrom="chr1", pos=1000, ref="N", alts=("<DEL>",), info=None, stop=None, flt=(), id=None):
        self.chrom, self.pos, self.ref, self.alts, self.id = chrom, pos, ref, alts, id
        self.info = Info(info or {})
        self.stop = stop if stop is not None else pos
        self.filter = dict.fromkeys(flt)


class Fasta:
    def __init__(self, seqs):
        self.seqs = seqs

    def fetch(self, chrom, start, end):
        return self.seqs[chrom][start:end]


# ------------------------------------------------------------------------------------------------- summarize


def _summary(d: Path, p, r, f1, tp, fp, fn):
    d.mkdir(parents=True)
    (d / "summary.json").write_text(json.dumps(
        {"precision": p, "recall": r, "f1": f1, "TP-base": tp, "FP": fp, "FN": fn}))


def test_overall_rows_mean_se_and_paper(tmp_path):
    ev = tmp_path / "eval"
    _summary(ev / "manta" / "A", 0.9, 0.2, 0.3, 20, 2, 80)
    _summary(ev / "manta" / "B", 0.8, 0.4, 0.5, 40, 10, 60)
    _summary(ev / "svengers_x" / "A", None, 0.1, 0.2, 10, 0, 90)   # null precision counts as 0
    (ev / "truth").mkdir()
    (ev / "manta.log").write_text("")
    rows = {r["tool"]: r for r in summarize.overall_rows(ev, ["A", "B"])}
    assert set(rows) == {"manta", "svengers_x"}
    m = rows["manta"]
    assert m["n"] == 2 and m["f1_mean"] == 0.4 and m["precision_A"] == 0.9 and m["TP_B"] == 40
    assert m["f1_se"] == round(float(np.std([0.3, 0.5], ddof=1) / np.sqrt(2)), 3)
    assert (m["paper_recall"], m["paper_precision"], m["paper_f1"]) == (0.26, None, 0.41)
    s = rows["svengers_x"]
    assert s["n"] == 1 and s["precision_mean"] == 0.0 and np.isnan(s["f1_se"]) and "TP_B" not in s


def test_length_bins_and_svinfo():
    assert [summarize.length_bin(n) for n in (50, 99, 100, 499, 500, 999, 1000)] == \
        ["50-100", "50-100", "100-500", "100-500", "500-1000", "500-1000", ">=1000"]
    assert summarize.svinfo(Rec(info={"SVTYPE": "DEL", "SVLEN": (-120,)})) == ("DEL", 120)
    assert summarize.svinfo(Rec(ref="A", alts=("A" + "C" * 60,))) == ("INS", 60)


# ------------------------------------------------------------------------------------------------- by type / class


@pytest.mark.parametrize("info,alts,ref,want", [
    ({"SVTYPE": "DEL"}, ("<DEL>",), "N", "DEL"),
    ({"SVTYPE": "DUP:TANDEM"}, ("<DUP:TANDEM>",), "N", "DUP"),
    ({"SVTYPE": "TDUP"}, ("<DUP>",), "N", "DUP"),
    ({"SVTYPE": "CNV"}, ("<CNV>",), "N", "DUP"),
    ({"SVTYPE": "INVDUP"}, ("<INV>",), "N", "INV"),
    ({"SVTYPE": "BND"}, ("<INS:ME>",), "N", "INS"),
    ({}, ("A",), "ACGTACGT", "DEL"),
    ({"SVTYPE": "INDEL"}, ("ACGTACGT",), "A", "INS"),
    ({"SVTYPE": "BND"}, ("N]chr2:100]",), "N", "INS"),   # a breakend falls to the sequence rule
])
def test_call_types(info, alts, ref, want):
    r = Rec(info=info, alts=alts, ref=ref)
    assert by_type.typ(r) == want
    assert by_class.calltype(r) == want


def test_type_row_precision_recall_f1():
    r = by_type.type_row("t", Counter(DEL=30), Counter(DEL=70, INS=5), Counter(DEL=30, DUP=2), Counter(DEL=10))
    assert (r["recall_DEL"], r["prec_DEL"], r["n_DEL"]) == (0.3, 0.75, 40)
    assert r["f1_DEL"] == round(2 * 0.75 * 0.3 / 1.05, 3)
    assert r["recall_INS"] == 0.0 and r["recall_INV"] is None and r["prec_INV"] is None and r["prec_DUP"] == 1.0


def test_truth_insertion_classes():
    unit = "ACGTTGCAAGCTTCGATCGGATCCATGCAAGTCGTAGCTAGGCTTACGATCGATGCAAGCTAGCTTGACG"   # 70 bp, no repeat
    novel = "TTTTGGGGCCCCAAAATGTGTGTCACACAGAGAGTCTCTCGAGAGCTCTCTAGTAGTATCATCATGTACGATCG"
    fa = Fasta({"chr1": "G" * 1000 + unit + "C" * 1000})
    # an insertion right after the copy: tandem duplication
    cls, frac = by_class.ins_class(Rec(pos=1000 + len(unit), ref="A", alts=("A" + unit,)), fa)
    assert cls == "DUP" and frac == 1.0
    cls, frac = by_class.ins_class(Rec(pos=1000 + len(unit), ref="A", alts=("A" + novel,)), fa)
    assert cls == "INS" and frac < 0.8
    a0, b0, k = eval_dup.copy_interval("chr1", 1000 + len(unit), unit, fa)
    assert (a0, b0, k) == (1000, 1000 + len(unit), 21)
    assert not eval_dup.is_vntr(unit, k) and eval_dup.is_vntr("ACG" * 40, 21)


def test_class_row_dup_precision_on_dup_class():
    r = by_class.class_row("t", Counter(DUP=10, DEL=5), Counter(DUP=30, DEL=5), Counter(DUP=8, DEL=5),
                           Counter(DUP=2), Counter(DUP=6))
    assert (r["truth_DUP"], r["recall_DUP"], r["n_DUP"], r["prec_DUP"], r["prec_DUP_dup"]) == (40, 0.25, 10, 0.8, 0.6)
    assert r["f1_DUP"] == round(2 * 0.8 * 0.25 / 1.05, 3) and r["f1_DEL"] == round(2 * 1 * 0.5 / 1.5, 3)
    assert by_class.class_row("t", Counter(), Counter(), Counter(), Counter(), Counter())["f1_DEL"] == 0.0


# ------------------------------------------------------------------------------------------------- DUP-only


def test_reciprocal_overlap():
    assert eval_dup.ro(0, 100, 50, 150) and not eval_dup.ro(0, 100, 60, 200) and not eval_dup.ro(0, 100, 100, 200)


def test_dup_call_records():
    dup = Rec(info={"SVTYPE": "DUP", "SVLEN": 500}, alts=("<DUP>",), stop=1500)
    assert eval_dup.call_record(dup) == ("DUP", "chr1", 1000, 1500, 500)
    assert eval_dup.call_record(Rec(info={"SVTYPE": "DUP"}, alts=("<DUP>",), stop=1700)) == \
        ("DUP", "chr1", 1000, 1700, 700)
    assert eval_dup.call_record(Rec(info={"SVTYPE": "DUP"}, alts=("<DUP>",), stop=1500, flt=("LowSQ",))) is None
    assert eval_dup.call_record(Rec(info={"SVTYPE": "DUP"}, alts=("<DUP>",), stop=1020)) is None   # < 50 bp
    ins = Rec(ref="A", alts=("A" + "C" * 80,))
    assert eval_dup.call_record(ins) == ("INS", "chr1", 1000, 1000, 80)
    assert eval_dup.call_record(Rec(info={"SVTYPE": "DEL"}, stop=2000)) is None


def test_dup_scoring():
    hq = {"chr1": [(0, 10_000)]}
    dups = [("chr1", 1000, 1600, 600, "tandem"), ("chr1", 5000, 5100, 100, "VNTR")]
    ins = {"chr1": np.array([(1000, 600), (5000, 100), (8000, 300)])}
    calls = [("DUP", "chr1", 1010, 1590, 580),      # finds the tandem duplication
             ("INS", "chr1", 5020, 5020, 95),       # an INS near the VNTR: dup_or_ins only
             ("DUP", "chr1", 8000, 8290, 290),      # no truth DUP, a truth INS nearby: loose only
             ("DUP", "chr1", 20_000, 20_400, 400)]  # outside the HQ BED: not counted for the HQ sample
    tot, nb = defaultdict(int), defaultdict(lambda: [0, 0])
    eval_dup.score_sample(dups, ins, calls, hq, True, tot, nb)
    assert (tot["truth"], tot["rec_dup"], tot["rec_any"], tot["rec_tandem"], tot["rec_VNTR"]) == (2, 1, 2, 1, 0)
    assert (tot["calls"], tot["strict"], tot["loose"]) == (2, 1, 2)
    assert nb[("500-1000", "tandem")] == [1, 1] and nb[("100-500", "all")] == [0, 1]
    r = eval_dup.tool_row("t", tot)
    assert (r["recall_dup"], r["recall_dup_or_ins"], r["prec_strict"], r["prec_loose"]) == (0.5, 1.0, 0.5, 1.0)
    assert r["f1_strict"] == 0.5


# ------------------------------------------------------------------------------------------------- INV-only


def test_inversion_matching_and_lines():
    assert eval_inv.match("chr1", 1000, 3000, [("chr1", 1400, 3450)])           # within 500 bp
    assert not eval_inv.match("chr1", 1000, 3000, [("chr1", 1600, 3000)])
    assert eval_inv.match("chr1", 10_000, 30_000, [("chr1", 11_900, 31_900)])   # within 10 % of 20 kb
    truth = [("chr1", 1000, 3000), ("chr1", 50_000, 52_000)]
    starts = {"chr1": np.array([1000, 3010, 70_000, 71_500])}
    calls = [("chr1", 1100, 3100, True),          # strict
             ("chr1", 50_100, 52_050, False),     # non-PASS: recall "any" only
             ("chr1", 70_100, 71_400, True),      # assembly records at both ends: loose
             ("chr1", 90_000, 91_000, True)]      # nothing
    k = eval_inv.score_sample(truth, starts, calls, {}, False)
    assert k == {"truth": 2, "rec_pass": 1, "rec_any": 2, "calls": 3, "strict": 1, "loose": 2}
    assert eval_inv.sample_line("S", k) == ("S: truth INV 2, recall PASS 0.500 any 1.000 | PASS calls 3, "
                                            "precision strict 0.333 loose 0.667")
    assert eval_inv.all_line(k) == ("ALL: recall PASS 0.500 any 1.000 | precision strict 0.333 loose 0.667 "
                                    "(3 calls, 2 truth)")
    # the HQ sample: calls outside its HQ regions are out of scope
    assert eval_inv.score_sample(truth, starts, calls, {"chr1": [(0, 10_000)]}, True)["calls"] == 1


# ------------------------------------------------------------------------------------------------- GHFC


def test_ghfc_found_ro50_and_fragments():
    ev = (100_000, 200_000)
    assert eval_ghfc.found(*ev, [(95_000, 205_000, True)], True) == (True, True)
    frag = [(100_000, 140_000, True), (135_000, 160_000, True)]
    assert eval_ghfc.found(*ev, frag, True) == (False, True)           # fragments cover 60 %
    assert eval_ghfc.found(*ev, [(100_000, 160_000, False)], True) == (False, False)
    assert eval_ghfc.found(*ev, [(100_000, 160_000, False)], False) == (True, True)
    assert eval_ghfc.found(*ev, [(300_000, 400_000, True)], True) == (False, False)


def test_ghfc_types_paths_and_bed(tmp_path):
    assert eval_ghfc.norm_type("DUP:TANDEM", "") == "DUP" and eval_ghfc.norm_type(None, "<DEL>") == "DEL"
    assert eval_ghfc.norm_type("CNV", "<CNV:GAIN>") == "DUP" and eval_ghfc.norm_type("INV", "<INV>") is None
    assert str(eval_ghfc.call_path("/x/{s1}/{s2}/{sample}/c.vcf.gz", "AB12")) == "/x/2/1/AB12/c.vcf.gz"
    bed = tmp_path / "S_aberrations.bed"
    bed.write_text("chr\tstart\tend\tratio\tzscore\ttype\tsource\n1\t100\t20000\t0.5\t-9\tdel\tloss\n"
                   "chr2\t500\t90000\t0.6\t9\tdup\tgain\nchr3\t1\t2\t0\t0\tx\tnone\n")
    d = eval_ghfc.load(bed)
    assert d == {("chr1", "DEL"): [(100, 20000, True)], ("chr2", "DUP"): [(500, 90000, True)]}
    assert eval_ghfc.load(tmp_path / "absent.vcf.gz") is None


# ------------------------------------------------------------------------------------------------- resources


def test_sacct_parsing():
    lines = ["123|COMPLETED|3600|01:30:00|0", "123.batch|COMPLETED|3600|01:30:00|2000000K",
             "124.batch|COMPLETED|7200|1-02:00:00|4000000K", "125.batch|FAILED|10|00:01|1K",
             "126.batch|COMPLETED|60|00:59.500|"]
    el, cpu, rss = resources.parse_sacct(lines)
    assert el == [3600, 7200, 60] and cpu == [5400.0, 93600.0, 59.5]
    assert rss[:2] == [2.0, 4.0] and np.isnan(rss[2])
    r = resources.summary_row("t", el, cpu, rss)
    assert r == {"tool": "t", "jobs": 3, "wall_h_median": 1.0, "cpu_h_median": 1.5, "maxrss_gb_max": 4.0}
    assert resources.summary_row("t", [], [], []) is None


def test_time_v_logs(tmp_path):
    log = ("\tCommand being timed: \"svengers call\"\n\tUser time (seconds): 3000.50\n"
           "\tSystem time (seconds): 99.50\n\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03\n"
           "\tMaximum resident set size (kbytes): 6400000\n\tExit status: 0\n")
    assert resources.parse_time_v(log) == {"wall_s": 3723.0, "cpu_s": 3100.0, "maxrss_gb": 6.4, "exit": 0}
    (tmp_path / "S1").mkdir()
    (tmp_path / "S1" / "call.time").write_text(log)
    (tmp_path / "run_cram" / "HG002").mkdir(parents=True)
    (tmp_path / "run_cram" / "HG002" / "filter.time").write_text(log)
    rows = resources.time_rows("sv", tmp_path)
    assert [(r["tool"], r["sample"], r["step"]) for r in rows] == \
        [("sv", "S1", "call"), ("sv:run_cram", "HG002", "filter")]


# ------------------------------------------------------------------------------------------------- driver


def _site(tmp_path: Path, arms=("platinum", "hg002", "ghfc")) -> Path:
    d = tmp_path / "data"
    (d / "calls" / "manta").mkdir(parents=True)
    for s in ("S1", "S2"):
        (d / "calls" / "manta" / f"{s}.vcf.gz").write_text("")
        (d / f"{s}.bam").write_text("")
        (d / f"{s}.snv.vcf.gz").write_text("")
    for f in ("ref.fa", "truth.vcf.gz", "hq.bed.gz", "hg.cram", "hg.vcf.gz", "hg.bg.gz", "hg.vaf.gz", "manta.vcf.gz"):
        (d / f).write_text("")
    (d / "pon.zarr").mkdir()
    (d / "samples.tsv").write_text("sample\nS1\n")
    (d / "manifest.tsv").write_text(f"sample_id\tcram\tdepth_bedgraph\tvaf_bedgraph\nS1\t{d}/S1.cram\t\t\n")
    (d / "per_event.tsv").write_text("sample\tcontig\tstart\tend\tsvtype\tvalidation\n")
    sec = {
        "platinum": f"""[platinum]
samples = ["S1", "S2"]
hq_sample = "S1"
fasta = "{d}/ref.fa"
bam = "{d}/{{sample}}.bam"
snv_vcf = "{d}/{{sample}}.snv.vcf.gz"
svengers_config = "{d}/site.toml"
resources = "{d}/res"
truth_vcf = "{d}/truth.vcf.gz"
hq_bed = "{d}/hq.bed.gz"
truvari_sif = "{d}/truvari.sif"
frozen_calls = "{d}/calls"
frozen_tools = ["manta"]
""",
        "hg002": f"""[hg002]
fasta = "{d}/ref.fa"
cram = "{d}/hg.cram"
snv_vcf = "{d}/hg.vcf.gz"
depth_bedgraph = "{d}/hg.bg.gz"
vaf_bedgraph = "{d}/hg.vaf.gz"
pon = "{d}/pon.zarr"
svengers_config = "{d}/site.toml"
resources = "{d}/res"
model_dir = "{d}/model"
[hg002.truth.v5q]
vcf = "{d}/truth.vcf.gz"
bed = "{d}/hq.bed.gz"
[hg002.frozen]
manta = "{d}/manta.vcf.gz"
""",
        "ghfc": f"""[ghfc]
samples = "{d}/samples.tsv"
manifest = "{d}/manifest.tsv"
truth = "{d}/per_event.tsv"
fasta = "{d}/ref.fa"
svengers_config = "{d}/site.toml"
resources = "{d}/res"
pon = "{d}/pon.zarr"
[ghfc.frozen]
manta = "{d}/m/{{sample}}.vcf.gz"
"""}
    cfg = tmp_path / "site.toml"
    cfg.write_text(f'[run]\noutput_root = "{tmp_path}/out"\npython = "{sys.executable}"\n'
                   '[slurm]\npartition = "p"\nqos = "q"\n' + "".join(sec[a] for a in arms))
    return cfg


def test_driver_dry_run(tmp_path, capsys):
    cfg = _site(tmp_path)
    assert bench.main(["--config", str(cfg), "--tag", "t1", "--dry-run"]) == 0
    out = capsys.readouterr().out
    assert not (tmp_path / "out").exists()                      # a dry run writes nothing
    sb = [line for line in out.splitlines() if line.startswith("$ sbatch")]
    names = [line.split("-J svb_t1_")[1].split()[0] for line in sb]
    assert names == ["platinum_run", "platinum_truth", "platinum_eval", "platinum_summary", "hg002_run", "hg002_eval",
                     "ghfc_run", "ghfc_eval"]
    assert all("-p p --qos=q" in line for line in sb)
    assert "--array=0-1 " in sb[0] and "--array=0-3 " in sb[2]   # 2 genomes x (svengers_t1, manta: no frozen eval)
    assert "--dependency=afterok:<platinum_truth>:<platinum_run>" in sb[2]
    assert "--dependency=afterok:<platinum_eval>:<platinum_run>" in sb[3]
    assert "--dependency=afterok:<hg002_run>" in sb[5] and "--dependency=afterok:<ghfc_run>" in sb[7]
    assert "--includebed" not in out and f"{tmp_path}/out/t1/platinum/truth/S1.hq.bed" in out
    assert f"export TRUVARI_SIF={tmp_path}/data/truvari.sif" in out
    assert "SM=$(rg_sample" in out and "--entry manta=vcf=" in out and "--entry svengers_t1_cohort=vcf=" in out
    assert f"--call 'manta={tmp_path}/data/m/{{sample}}.vcf.gz'" in out and "--sets S2 S1" in out
    # the eval logs go next to the per-truth out-dirs: their parent exists before the redirection
    assert f"mkdir -p {tmp_path}/out/t1/hg002/eval\n" in out


def test_driver_eval_only_and_errors(tmp_path, capsys):
    cfg = _site(tmp_path, arms=("platinum",))
    with pytest.raises(SystemExit, match="does not exist"):
        bench.main(["--config", str(cfg), "--tag", "t1", "--eval-only", "--dry-run"])
    with pytest.raises(SystemExit, match="needs --eval-only"):
        bench.main(["--config", str(cfg), "--tag", "t1", "--import-calls", "platinum=/x", "--dry-run"])
    with pytest.raises(SystemExit, match="bad tag"):
        bench.main(["--config", str(cfg), "--tag", "a/b", "--dry-run"])
    with pytest.raises(SystemExit, match="hg002"):
        bench.main(["--config", str(cfg), "--tag", "t1", "--arms", "hg002", "--dry-run"])
    assert bench.main(["--config", str(cfg), "--tag", "t1", "--eval-only", "--dry-run",
                       "--import-calls", f"platinum={tmp_path}/data/calls/manta"]) == 0
    out = capsys.readouterr().out
    assert "jobs/platinum_run.sh" not in out and "'--dependency=afterok:<platinum_truth>' " in out
    cfg.write_text(cfg.read_text().replace('frozen_tools = ["manta"]\n', 'frozen_tools = ["manta"]\nfasta = ""\n')
                   .replace(f'fasta = "{tmp_path}/data/ref.fa"\n', ""))
    with pytest.raises(SystemExit, match=r"missing \[platinum\] fasta"):
        bench.main(["--config", str(cfg), "--tag", "t2", "--dry-run"])


def test_driver_submits_and_freezes(tmp_path, monkeypatch):
    """Without --dry-run: the tag directory (frozen source, wrapper, links to frozen calls) and the sbatch chain."""
    cfg = _site(tmp_path, arms=("platinum",))
    calls = []

    def fake_run(args, **kw):
        if args[0] != "sbatch":
            return real_run(args, **kw)
        calls.append(args)
        return type("R", (), {"returncode": 0, "stdout": f"{100 + len(calls)};cluster\n", "stderr": ""})()

    real_run = bench.subprocess.run
    monkeypatch.setattr(bench.subprocess, "run", fake_run)
    assert bench.main(["--config", str(cfg), "--tag", "t1"]) == 0
    root = tmp_path / "out" / "t1"
    assert (root / "src" / "svengers" / "cli.py").exists() and (root / "bench" / "jobs" / "lib.sh").exists()
    assert (root / "models" / "v15").is_dir()
    assert (root / "platinum" / "calls" / "manta").resolve() == (tmp_path / "data" / "calls" / "manta").resolve()
    assert "PYTHONPATH" in (root / "bin" / "svengers").read_text()
    assert [c[-1].rsplit("/", 1)[1] for c in calls] == ["platinum_run.sh", "platinum_truth.sh", "platinum_eval.sh",
                                                         "platinum_summary.sh"]
    assert calls[2][-2] == "--dependency=afterok:102:101" and calls[3][-2] == "--dependency=afterok:103:101"
    assert "--jobs svengers_t1=101" in (root / "jobs" / "platinum_summary.sh").read_text()
    assert len((root / "jobs.tsv").read_text().splitlines()) == 4
    with pytest.raises(SystemExit, match="exists"):
        bench.main(["--config", str(cfg), "--tag", "t1"])


def test_no_site_paths_in_the_workflow():
    for f in BENCH.rglob("*"):
        if f.is_file() and f.suffix in (".py", ".sh", ".toml", ".md"):
            assert "/pasteur" not in f.read_text(), f
