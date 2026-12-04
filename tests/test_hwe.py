"""Per-site Hardy-Weinberg priors from the cohort (svengers.cohort.hwe, review C.2)."""

import numpy as np

from svengers.cohort.genotyper import pl_string
from svengers.cohort.hwe import site_em, site_fixed


def _pl(rows):
    return np.array(rows, dtype=np.uint8)


def test_common_site_keeps_weak_carriers_and_homozygotes():
    """At a site carried by most of the cohort, a genome whose likelihoods lean to
    0/0 over 0/1 by 2 phred only (the random-locus het prior, 40 phred, made it a
    confident 0/0) becomes 0/1, and a 1/1 against 0/1 by 10 phred stays 1/1."""
    n = 100
    pl = np.tile(_pl([[60, 0, 30]]), (n, 1))         # 100 clear hets: f ~ 0.5
    pl[0] = [0, 2, 40]                                # weak carrier
    pl[1] = [80, 10, 0]                               # mild hom
    nalt = np.ones(n, np.int8)
    nalt[0], nalt[1] = 0, 1
    out = site_em(pl, nalt, np.zeros(n, bool), np.zeros(n, bool))
    assert out is not None
    new_nalt, gq, f = out
    assert 0.45 < f < 0.55
    assert new_nalt[0] == 1 and new_nalt[1] == 2


def test_private_site_stays_rare():
    """A site carried by one genome: f ~ 1/(2n), the others stay 0/0 even when
    their likelihoods hesitate a little."""
    n = 200
    pl = np.tile(_pl([[0, 20, 50]]), (n, 1))
    pl[0] = [50, 0, 30]
    pl[1] = [0, 3, 30]                                # hesitant: 0/0 by 3 phred only
    nalt = np.zeros(n, np.int8)
    nalt[0] = 1
    new_nalt, gq, f = site_em(pl, nalt, np.zeros(n, bool), np.zeros(n, bool))
    assert f < 0.01
    assert new_nalt[0] == 1 and new_nalt[1] == 0 and (new_nalt[2:] == 0).all()


def test_haploid_own_call_and_missing():
    pl = _pl([[0, 255, 40], [40, 255, 0], [0, 30, 60], [30, 0, 40], [255, 255, 255], [0, 5, 20]])
    hap = np.array([True, True, False, False, False, False])
    nalt = np.array([0, 2, 0, 1, -1, 0], np.int8)
    own = np.array([False, False, False, False, False, True])
    new_nalt, gq, f = site_em(pl, nalt, hap, own)
    assert new_nalt[1] == 2 and new_nalt[0] == 0       # haploid: 0 or 2, never 1
    assert new_nalt[4] == -1                           # no likelihoods: untouched
    assert new_nalt[5] in (1, 2)                       # own call: best non-reference
    assert site_em(_pl([[255, 255, 255]]), np.array([0], np.int8), np.array([False]),
                   np.array([False])) is None


def test_pl_string():
    assert pl_string(()) == ""
    assert pl_string((0.0, -2.302585, -9.21034)) == "0,10,40"
    assert pl_string((-4.60517, 0.0)) == "20,255,0"      # haploid: 0/1 impossible


def test_fixed_frequency():
    """At a reference cohort's f: a common site makes a hesitant genome a carrier,
    a rare one keeps it 0/0; the own call and missing genomes as in site_em."""
    pl = _pl([[0, 2, 40], [60, 0, 40], [255, 255, 255], [0, 20, 40]])
    nalt = np.array([0, 1, -1, 0], np.int8)
    own = np.array([False, False, False, True])
    common, gq_c = site_fixed(pl, nalt, np.zeros(4, bool), own, 0.5)
    rare, gq_r = site_fixed(pl, nalt, np.zeros(4, bool), own, 0.001)
    assert common[0] == 1 and rare[0] == 0
    assert common[1] == rare[1] == 1 and common[2] == rare[2] == -1
    assert rare[3] in (1, 2)                           # own call: best non-reference
    assert gq_c[0] < 40 and gq_r[0] > 0
    assert site_fixed(_pl([[255, 255, 255]]), np.array([0], np.int8), np.array([False]),
                      np.array([False]), 0.3) is None


def _site_vcf(tmp_path):
    import pysam

    from svengers.cohort.gtable import SiteList
    from svengers.vcfout import add_coords_line, sv_record

    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=5_000_000)
    header.add_line('##ALT=<ID=DEL,Description="DEL">')
    add_coords_line(header)
    for key, num, typ in (("SVTYPE", "1", "String"), ("SVLEN", "1", "Integer"),
                          ("END", "1", "Integer"), ("NSAMPLES", "1", "Integer")):
        header.info.add(key, num, typ, key)
    sites = tmp_path / "sites.vcf.gz"
    with pysam.VariantFile(str(sites), "wz", header=header) as out:
        rec = sv_record(out, "chr1", 100_000, 102_000, "DEL", "site1")
        rec.info["NSAMPLES"] = 30
        out.write(rec)
    pysam.tabix_index(str(sites), preset="vcf", force=True)
    return sites, SiteList(sites, ids=False).digest


def _tables(tmp_path, digest, n):
    """n genomes 0/1 at site1, except S000: 0/0 by 2 phred only."""
    from svengers.cohort.gtable import TableBuilder

    paths = []
    for k in range(n):
        gt, pl = "0/1", "60,0,40"
        if k == 0:
            gt, pl = "0/0", "0,2,40"          # leans to 0/0 by 2 phred: GQ 38 by the prior
        row = {"site_id": "site1", "contig": "chr1", "start": 100_000, "end": 102_000,
               "svtype": "DEL", "sample": f"S{k:03d}", "gt": gt, "gq": 38, "cn": 2,
               "cnq": 0.9, "rd": 1.0, "pe": 0, "sr": 0, "cig": 0, "baf_n": 0,
               "baf_dev": "", "own": 0, "rq": 2, "pl": pl}
        tb = TableBuilder(1)
        tb.set_row(0, row)
        p = tmp_path / f"S{k:03d}.gt.npz"
        tb.save(p, f"S{k:03d}", digest)
        paths.append(p)
    return paths


def _first(vcf):
    import pysam

    with pysam.VariantFile(str(vcf)) as v:
        rec = next(iter(v))
        return rec.samples["S000"]["GT"], rec.info.get("EM_AF"), rec.info.get("PRIOR_AF")


def test_cohort_filter_applies_site_priors(tmp_path):
    """60 genomes at one autosomal deletion all the others carry (f ~ 0.5): a genome
    whose table says 0/0 but whose likelihoods lean to it by 2 phred only becomes
    0/1 in the cohort VCF, and EM_AF is written; under 50 genomes nothing moves."""
    from svengers.cohort.metrics import run_cohort_filter

    sites, digest = _site_vcf(tmp_path)
    run_cohort_filter(sites, _tables(tmp_path, digest, 60), tmp_path / "c.vcf.gz")
    gt, af, prior = _first(tmp_path / "c.vcf.gz")
    assert gt == (0, 1) and 0.4 < af < 0.6 and prior is None
    run_cohort_filter(sites, _tables(tmp_path, digest, 20), tmp_path / "s.vcf.gz")
    gt, af, prior = _first(tmp_path / "s.vcf.gz")
    assert gt == (0, 0) and af is None and prior is None


def test_family_run_takes_reference_frequency(tmp_path):
    """A trio-sized run with --known-sites: priors at the reference site's
    (AC + 1/2) / (AN + 1), INFO PRIOR_AF. A rare reference site keeps the hesitant
    genome 0/0, a site the reference lacks or --no-hwe-priors leaves it alone."""
    import pysam

    from svengers.cohort.metrics import run_cohort_filter
    from svengers.vcfout import add_coords_line, sv_record

    sites, digest = _site_vcf(tmp_path)
    paths = _tables(tmp_path, digest, 3)

    def reference(name, start, ac, an=2000):
        header = pysam.VariantHeader()
        header.contigs.add("chr1", length=5_000_000)
        header.add_line('##ALT=<ID=DEL,Description="DEL">')
        add_coords_line(header)
        for key, num, typ in (("SVTYPE", "1", "String"), ("SVLEN", "1", "Integer"),
                              ("END", "1", "Integer"), ("AC", "A", "Integer"),
                              ("AN", "1", "Integer"), ("AF", "A", "Float"),
                              ("NS", "1", "Integer"), ("NCARRIER", "1", "Integer")):
            header.info.add(key, num, typ, key)
        path = tmp_path / f"{name}.vcf.gz"
        with pysam.VariantFile(str(path), "wz", header=header) as out:
            rec = sv_record(out, "chr1", start, start + 2_000, "DEL", "ref1")
            rec.info["AC"], rec.info["AN"], rec.info["AF"] = (ac,), an, (ac / an,)
            rec.info["NS"], rec.info["NCARRIER"] = an // 2, ac
            out.write(rec)
        pysam.tabix_index(str(path), preset="vcf", force=True)
        return path

    common = reference("common", 100_050, 1000)
    counts = run_cohort_filter(sites, paths, tmp_path / "f.vcf.gz", known_sites=common)
    gt, af, prior = _first(tmp_path / "f.vcf.gz")
    assert gt == (0, 1) and af is None and abs(prior - 1000.5 / 2001) < 1e-5
    assert counts["ref_priors"] == 1

    run_cohort_filter(sites, paths, tmp_path / "r.vcf.gz", known_sites=reference("rare", 100_050, 1))
    assert _first(tmp_path / "r.vcf.gz")[0] == (0, 0)

    run_cohort_filter(sites, paths, tmp_path / "m.vcf.gz", known_sites=reference("elsewhere", 400_000, 800))
    gt, af, prior = _first(tmp_path / "m.vcf.gz")
    assert gt == (0, 0) and prior is None

    counts = run_cohort_filter(sites, paths, tmp_path / "o.vcf.gz", known_sites=common, hwe_priors=False)
    assert _first(tmp_path / "o.vcf.gz")[0] == (0, 0) and counts["ref_priors"] == 0
