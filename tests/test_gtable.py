"""Binary genotype tables (.gt.npz) and the column-wise FORMAT writer of
`cohort-filter`: same cohort VCF as the text tables and as pysam."""

from __future__ import annotations

import csv
import gzip
import random

import numpy as np
import pysam
import pytest

from svengers.cohort.genotyper import GENOTYPE_COLUMNS, read_own_sites
from svengers.cohort.gtable import (
    COLUMNS,
    FLAG_GENOTYPED,
    FLAG_OWN,
    SiteList,
    TableBuilder,
    open_table,
    tsv_to_table,
)
from svengers.vcfout import add_coords_line, sv_record


def _sites(path, n=40, seed=3):
    rng = random.Random(seed)
    header = pysam.VariantHeader()
    for c, length in (("chr1", 5_000_000), ("chrX", 5_000_000), ("chrY", 5_000_000)):
        header.contigs.add(c, length=length)
    for alt in ("DEL", "DUP", "INV"):
        header.add_line(f'##ALT=<ID={alt},Description="{alt}">')
    add_coords_line(header)
    header.info.add("SVTYPE", "1", "String", "SV type")
    header.info.add("SVLEN", "1", "Integer", "Signed length")
    header.info.add("END", "1", "Integer", "End")
    header.info.add("NSAMPLES", "1", "Integer", "carriers")
    header.info.add("JUNC_FRAC", "1", "Float", "junction fraction")
    sites = []
    with pysam.VariantFile(str(path), "wz", header=header) as out:
        k = 0
        for contig, n_c in (("chr1", n), ("chrX", 15), ("chrY", 4)):
            for start in sorted(rng.sample(range(10_000, 4_000_000, 1000), n_c)):
                svtype = rng.choice(("DEL", "DEL", "DUP", "INV"))
                end = start + rng.choice((300, 2_000, 20_000))
                k += 1
                rec = sv_record(out, contig, start, end, svtype, f"site{k}")
                rec.info["NSAMPLES"] = rng.randint(0, 5)
                rec.info["JUNC_FRAC"] = rng.choice((0.0, 0.8))
                out.write(rec)
                sites.append((f"site{k}", contig, start, end, svtype))
    pysam.tabix_index(str(path), preset="vcf", force=True)
    return sites


def _row(rng, sid, contig, start, end, svtype, sample, male):
    gt = rng.choice(("0/0", "0/0", "0/0", "0/1", "1/1", "./."))
    if male and contig in ("chrX", "chrY") and gt != "./.":
        gt = rng.choice(("0/0", "0/0", "1/1"))
    ploidy = 1 if male and contig in ("chrX", "chrY") else 2
    cn = -1 if svtype == "INV" else (ploidy if gt == "0/0" else rng.choice((0, 1, 3)))
    return {
        "site_id": sid, "contig": contig, "start": start, "end": end, "svtype": svtype,
        "sample": sample, "gt": gt, "gq": rng.randint(0, 99), "cn": cn,
        "cnq": round(rng.random(), 4) if cn >= 0 else "",
        "rd": "" if svtype == "INV" or rng.random() < 0.1 else round(rng.uniform(0.2, 1.8), 4),
        "pe": rng.choice((0, 0, 3, 70_000)), "sr": rng.randint(0, 20), "cig": 0,
        "baf_n": rng.randint(0, 9), "baf_dev": round(rng.random() / 2, 4) if rng.random() < 0.5 else "",
        "own": int(rng.random() < 0.2), "rq": rng.choice((0, 7, 99, -1)),
    }


def _tables(tmp_path, sites, n_samples=14, seed=5):
    """The same genotypes as text and binary tables (no row: female chrY)."""
    rng = random.Random(seed)
    digest = SiteList(tmp_path / "sites.vcf.gz", ids=False).digest
    text, binary = [], []
    for k in range(n_samples):
        sample = f"S{k:02d}"
        male = k % 2 == 0
        tb = TableBuilder(len(sites))
        p = tmp_path / f"{sample}.gt.tsv"
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=GENOTYPE_COLUMNS, delimiter="\t")
            w.writeheader()
            for i, (sid, contig, start, end, svtype) in enumerate(sites):
                if contig == "chrY" and not male:
                    continue
                row = _row(rng, sid, contig, start, end, svtype, sample, male)
                w.writerow(row)
                tb.set_row(i, row)
        q = tmp_path / f"{sample}.gt.npz"
        tb.save(q, sample, digest)
        text.append(p)
        binary.append(q)
    return text, binary


def _ped(tmp_path):
    p = tmp_path / "ped.tsv"
    p.write_text("".join(f"F{f}\tS{3 * f:02d}\t0\t0\t1\t1\nF{f}\tS{3 * f + 1:02d}\t0\t0\t2\t1\n"
                         f"F{f}\tS{3 * f + 2:02d}\tS{3 * f:02d}\tS{3 * f + 1:02d}\t1\t2\n"
                         for f in range(4)))
    from svengers.ped import parse_ped

    return parse_ped(p)


def _text(path) -> bytes:
    with gzip.open(path, "rb") as fh:
        return fh.read()


def test_table_round_trip_and_site_list_check(tmp_path):
    sites = _sites(tmp_path / "sites.vcf.gz")
    text, binary = _tables(tmp_path, sites, n_samples=2)
    t = open_table(binary[0], mapped=True)
    assert t.sample == "S00" and t.n_sites == len(sites)
    assert {k: t[k].dtype for k in COLUMNS} == {k: dt for k, (dt, _) in COLUMNS.items()}
    assert sum(dt.itemsize for dt, _ in COLUMNS.values()) == 21   # bytes per site
    # numpy reads it too (np.savez layout)
    with np.load(binary[0]) as z:
        assert np.array_equal(z["nalt"], t["nalt"]) and str(z["sample"]) == "S00"
    rows = list(csv.DictReader(open(text[0]), delimiter="\t"))
    by_id = {r["site_id"]: r for r in rows}
    for i, (sid, *_rest) in enumerate(sites):
        r = by_id[sid]
        assert t["nalt"][i] == (-1 if r["gt"] == "./." else sum(map(int, r["gt"].split("/"))))
        assert t["pe"][i] == min(int(r["pe"]), 65535)
        assert np.isnan(t["rd"][i]) if r["rd"] == "" else t["rd"][i] == np.float32(r["rd"])
        assert bool(t["flags"][i] & FLAG_OWN) == (r["own"] == "1")
        assert t["flags"][i] & FLAG_GENOTYPED
    assert t.n_genotyped == len(rows)
    # the text table converted keeps what cohort-filter reads
    site_idx = {s[0]: i for i, s in enumerate(sites)}
    sl = SiteList(tmp_path / "sites.vcf.gz")
    assert tsv_to_table(text[0], tmp_path / "conv.gt.npz", site_idx, len(sites), sl.digest) == "S00"
    c = open_table(tmp_path / "conv.gt.npz")   # positioned reads
    for k in ("nalt", "gq", "cn", "pe", "sr", "rq"):
        called = t["nalt"] >= 0
        assert np.array_equal(c[k][called], t[k][called]), k
    assert np.array_equal(np.isnan(c["rd"]) & (t["nalt"] >= 0), np.isnan(t["rd"]) & (t["nalt"] >= 0))
    c.check(sl)
    # another sites VCF: refused
    _sites(tmp_path / "other.vcf.gz", seed=4)
    with pytest.raises(ValueError, match="another sites VCF"):
        t.check(SiteList(tmp_path / "other.vcf.gz", ids=False))


@pytest.mark.parametrize("jobs", [1, 3])
def test_binary_and_text_tables_give_the_same_cohort_vcf(tmp_path, jobs):
    from svengers.cohort import metrics
    from svengers.cohort.metrics import run_cohort_filter

    sites = _sites(tmp_path / "sites.vcf.gz")
    text, binary = _tables(tmp_path, sites)
    ped = _ped(tmp_path)
    c_text = run_cohort_filter(tmp_path / "sites.vcf.gz", text, tmp_path / "t.vcf.gz",
                               pedigree=ped, jobs=jobs)
    old = metrics.BLOCK_BYTES
    metrics.BLOCK_BYTES = 1   # blocks of 64 sites: several blocks even serially
    try:
        c_bin = run_cohort_filter(tmp_path / "sites.vcf.gz", binary, tmp_path / "b.vcf.gz",
                                  pedigree=ped, jobs=jobs)
    finally:
        metrics.BLOCK_BYTES = old
    assert c_text == c_bin and c_bin["sites"] == len(sites)
    assert _text(tmp_path / "t.vcf.gz") == _text(tmp_path / "b.vcf.gz")
    # mixed inputs; an empty text table (header only) is left out as before
    empty = tmp_path / "EMPTY.gt.tsv"
    empty.write_text("\t".join(GENOTYPE_COLUMNS) + "\n")
    run_cohort_filter(tmp_path / "sites.vcf.gz", text[:5] + binary[5:] + [empty],
                      tmp_path / "m.vcf.gz", pedigree=ped, jobs=jobs)
    assert _text(tmp_path / "m.vcf.gz") == _text(tmp_path / "b.vcf.gz")
    # memory maps, and an open-file limit below one descriptor per table
    run_cohort_filter(tmp_path / "sites.vcf.gz", binary, tmp_path / "mm.vcf.gz",
                      pedigree=ped, jobs=jobs, mmap=True)
    assert _text(tmp_path / "mm.vcf.gz") == _text(tmp_path / "b.vcf.gz")
    from svengers.cohort import gtable

    real = gtable.allow_open_files
    gtable.allow_open_files = lambda n: False
    try:
        run_cohort_filter(tmp_path / "sites.vcf.gz", binary, tmp_path / "u.vcf.gz",
                          pedigree=ped, jobs=jobs, mmap=True)
    finally:
        gtable.allow_open_files = real
    assert _text(tmp_path / "u.vcf.gz") == _text(tmp_path / "b.vcf.gz")
    vcf = pysam.VariantFile(str(tmp_path / "b.vcf.gz"))
    assert list(vcf.header.samples) == [f"S{k:02d}" for k in range(14)]
    # the men's single chrX: from the chrX rows of each table
    assert sum(r.info["NS"] > 0 for r in vcf if r.contig == "chrX") == 15


def test_two_tables_of_one_sample_and_a_run_without_sites(tmp_path):
    """A sample's second table silently replaced its first: an error now. With
    no site at all, every table has no row and all were left out ("No
    genotype tables"): the cohort VCF has the samples and no record."""
    from svengers.cohort.metrics import run_cohort_filter

    sites = _sites(tmp_path / "sites.vcf.gz")
    text, binary = _tables(tmp_path, sites, n_samples=4)
    with pytest.raises(ValueError, match="two genotype tables of sample S01"):
        run_cohort_filter(tmp_path / "sites.vcf.gz", binary + [text[1]], tmp_path / "d.vcf.gz")

    empty = tmp_path / "empty"
    empty.mkdir()
    with pysam.VariantFile(str(tmp_path / "sites.vcf.gz")) as v, \
            pysam.VariantFile(str(empty / "sites.vcf.gz"), "wz", header=v.header):
        pass
    pysam.tabix_index(str(empty / "sites.vcf.gz"), preset="vcf", force=True)
    _, binary0 = _tables(empty, [], n_samples=4)
    counts = run_cohort_filter(empty / "sites.vcf.gz", binary0, empty / "cohort.vcf.gz", jobs=2)
    assert counts["sites"] == 0
    with pysam.VariantFile(str(empty / "cohort.vcf.gz")) as vcf:
        assert list(vcf.header.samples) == ["S00", "S01", "S02", "S03"] and not list(vcf)


def _pysam_samples(nalt, gq, cn, rd, pe, sr, rq, ft, has_ft):
    """The sample columns as cohort-filter wrote them through pysam (v2.8)."""
    n_rec, n_s = nalt.shape
    h = pysam.VariantHeader()
    h.contigs.add("c", length=10)
    for line in (("GT", "1", "String", "x"), ("GQ", "1", "Integer", "x"),
                 ("RQ", "1", "Integer", "x"), ("CN", "1", "Integer", "x"),
                 ("RD", "1", "Float", "x"), ("PE", "1", "Integer", "x"),
                 ("SR", "1", "Integer", "x"), ("FT", "1", "String", "x")):
        h.formats.add(*line)
    for s in range(n_s):
        h.add_sample(f"s{s}")
    gt_of = {0: (0, 0), 1: (0, 1), 2: (1, 1)}
    lines = []
    for j in range(n_rec):
        r = h.new_record(contig="c", start=0, stop=1, alleles=("N", "<DEL>"))
        for s in range(n_s):
            f = r.samples[s]
            if has_ft[j]:
                f["FT"] = ("." if ft[j, s] == 0 else "PASS" if ft[j, s] == 1 else "WeakSupport")
            if nalt[j, s] < 0:
                f["GT"] = (None, None)
                continue
            f["GT"] = gt_of[int(nalt[j, s])]
            f["GQ"] = int(gq[j, s])
            if cn[j, s] >= 0:
                f["CN"] = int(cn[j, s])
            if not np.isnan(rd[j, s]):
                f["RD"] = float(rd[j, s])
            f["PE"] = int(pe[j, s])
            f["SR"] = int(sr[j, s])
            if rq[j, s] >= 0:
                f["RQ"] = int(rq[j, s])
        cols = str(r).rstrip("\n").split("\t")
        lines.append("\t".join(cols[8:]))
    return lines


def test_column_wise_format_matches_pysam():
    from svengers.cohort.fmtcols import BlockFormatter

    rng = np.random.default_rng(0)
    n_rec, n_s = 300, 23
    nalt = rng.choice([-1, 0, 0, 0, 1, 2], size=(n_rec, n_s)).astype(np.int8)
    nalt[:20] = -1                     # records without a call
    nalt[20:40, :5] = -1               # first samples not called
    gq = rng.integers(0, 100, (n_rec, n_s)).astype(np.int8)
    cn = rng.choice([-1, 0, 1, 2, 3, 127], size=(n_rec, n_s)).astype(np.int8)
    cn[40:60, :8] = -1                 # CN first set after RD/PE/SR
    rd = np.round(rng.uniform(0, 3, (n_rec, n_s)), 4).astype(np.float32)
    rd[rng.random((n_rec, n_s)) < 0.2] = np.nan
    rd[60:80, :10] = np.nan            # RD after the others
    rd[80:85] = np.float32(1e-5)
    rd[85:90] = np.float32(2.5e6)      # outside kputd's fast range
    rd[90:95] = np.float32(0.0)
    rd[95:97] = np.float32(-0.0)
    rd[97:99] = np.float32(0.12345)   # off the 4-decimal grid
    pe = rng.choice([0, 1, 65535], size=(n_rec, n_s)).astype(np.uint16)
    sr = rng.integers(0, 1000, (n_rec, n_s)).astype(np.uint16)
    rq = rng.choice([-1, 0, 99], size=(n_rec, n_s)).astype(np.int8)
    rq[100:120, :6] = -1               # RQ last
    has_ft = rng.random(n_rec) < 0.3
    ft = rng.integers(0, 3, (n_rec, n_s)).astype(np.int8)
    expected = _pysam_samples(nalt, gq, cn, rd, pe, sr, rq, ft, has_ft)
    f = BlockFormatter(nalt, gq, cn, rd, pe, sr, rq, ft, has_ft)
    got = []
    for r0 in range(0, n_rec, 64):
        r1 = min(r0 + 64, n_rec)
        data, ends = f.samples(r0, r1)
        prev = 0
        for j in range(r0, r1):
            got.append(f.keys(j) + bytes(data[prev:ends[j - r0]]).decode())
            prev = ends[j - r0]
    assert got == expected


def test_read_own_sites_regex_is_literal(tmp_path):
    p = tmp_path / "m.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("a\tS.1\nb\tSx1\nc\tS.1x\nd\tS.1\n")
    assert read_own_sites(p, "S.1") == {"a", "d"}
