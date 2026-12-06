"""One sex and ploidy per sample, read by every cohort stage (svengers.sexes)."""

import pytest

from svengers import sexes


@pytest.mark.parametrize("value,expected", [
    ("1", 1), ("2", 2), ("1.0", 1), ("2.0", 2), (" 2 ", 2), (1, 1),
    ("M", 1), ("f", 2), ("Male", 1), ("FEMALE", 2),
    ("0", 0), ("-9", 0), ("", 0), (None, 0), ("3", 0), ("unknown", 0),
])
def test_parse_sex(value, expected):
    assert sexes.parse_sex(value) == expected


def test_site_mode_pseudo_autosomal_regions():
    assert sexes.site_mode("chr7", 0, 10) == "auto"
    assert sexes.site_mode("X", 155_800_000, 155_801_000) == "par"      # PAR2, no 'chr'
    assert sexes.site_mode("chrY", 56_900_000, 56_901_000) == "par"
    assert sexes.site_mode("chrX", 2_781_479, 2_790_000) == "x"         # PAR1 is half-open
    assert sexes.site_mode("chrY", 2_781_000, 2_790_000) == "par"


def test_store_ploidy_and_tables_before_chry():
    assert sexes.from_store(-1) is None
    xy, xx = sexes.from_store(1), sexes.from_store(2)     # chrY unknown: XY from one X
    assert (xy.x, xy.y, xy.one_x, xy.has_y) == (1, 1, True, True)
    assert (xx.x, xx.y, xx.one_x, xx.has_y) == (2, 0, False, False)
    # sex aneuploidies keep their copies; the pedigree sex follows the chrY
    xxy = sexes.from_store(2, 1, pedigree_sex=1)
    assert not xxy.one_x and xxy.has_y and not xxy.mismatch
    x0 = sexes.from_store(1, 0, pedigree_sex=2)
    assert x0.one_x and not x0.has_y and not x0.mismatch
    assert sexes.from_store(1, 1, pedigree_sex=2).mismatch
    assert sexes.from_store(2, 0, pedigree_sex=1).mismatch
    assert not sexes.from_store(2, 0).mismatch            # unknown pedigree sex


def test_copies_at_a_site():
    modes = ("auto", "par", "x", "y")
    assert [sexes.from_store(1).at(m) for m in modes] == [2, 2, 1, 1]
    assert [sexes.from_store(2).at(m) for m in modes] == [2, 2, 2, 0]
    assert [sexes.from_store(2, 1).at(m) for m in modes] == [2, 3, 2, 1]   # XXY: three PAR copies


def test_header_round_trip():
    table = {"A": sexes.from_store(1, 1, 1), "B": sexes.from_one_x(False, "pedigree", 1),
             "C": sexes.from_one_x(True, "genotypes")}
    text = ("##fileformat=VCFv4.2\n"
            + "".join(sexes.header_line(s, p) + "\n" for s, p in table.items())
            + "##svengers_ploidy=<ID=D,chrX=two>\n"          # unreadable: skipped
            + "#CHROM\tPOS\tID\n")
    assert sexes.read_header(text) == table
    assert sexes.header_line("B", table["B"]).endswith("PedigreeSex=1,Mismatch=1>")
    assert sexes.read_header("##fileformat=VCFv4.2\n") == {}


def test_par_copies():
    assert [sexes.par_copies(x, y) for x, y in ((1, 1), (2, 0), (2, 1), (1, 0), (3, 0))] == [2, 2, 3, 1, 3]
    assert sexes.par_copies(1, -1) == 2 and sexes.par_copies(2, -1) == 2   # tables before chrY
    assert sexes.par_copies(-1, 0) == -1


def test_par_view_per_karyotype_and_panel():
    """A man normalised on the panel's male profile (level 0.5) reads 0.5 in his
    diploid PARs: scale 2. Without a panel the ratio is already in diploid units."""
    man = sexes.par_view("chrX", 1, 1, 1, pon_applied=True)
    assert (man.ploidy, man.scale, man.ranges) == (2, 2.0, sexes.PAR["chrX"])
    assert (sexes.par_view("X", 1, 1, 1, pon_applied=False).scale) == 1.0
    assert sexes.par_view("chrX", 2, 2, 0, pon_applied=True) is None     # a woman: as the rest
    xxy = sexes.par_view("chrX", 2, 2, 1, pon_applied=True)               # female profile
    assert (xxy.ploidy, xxy.scale) == (3, 1.0)
    x0 = sexes.par_view("chrX", 1, 1, 0, pon_applied=True)
    assert (x0.ploidy, x0.scale) == (1, 2.0)
    assert sexes.par_view("chr7", 2, 1, 1, True) is None
    assert sexes.par_view("chrY", 1, 1, 1, True) is None                  # masked in GRCh38
    assert sexes.par_view("chrX", 1, -1, -1, True) is None
    assert man.overlaps(2_781_000, 2_790_000) and not man.overlaps(2_781_479, 2_790_000)


def test_apply_par_scales_the_par_bins():
    import numpy as np

    ratio = np.full(40, 0.5, np.float32)                  # 100 kb bins: PAR1 is bins 0-27
    view = sexes.par_view("chrX", 1, 1, 1, pon_applied=True)
    out, base = sexes.apply_par(ratio, view, 100_000, 1)
    assert out.dtype == np.float32 and np.allclose(out[:28], 1.0) and np.allclose(out[28:], 0.5)
    assert (base[:28] == 2).all() and (base[28:] == 1).all()
    assert np.allclose(ratio, 0.5)                         # the stored ratio is left alone
    same, none = sexes.apply_par(ratio, None, 100_000, 1)
    assert same is ratio and none is None


def test_region_copies_and_written_genotypes():
    man, woman, xxy = {"chrX": 1, "chrY": 1}, {"chrX": 2, "chrY": 0}, {"chrX": 2, "chrY": 1}
    assert [sexes.region_copies(man, c, s, s + 100) for c, s in
            (("chr7", 0), ("chrX", 500_000), ("chrX", 3_000_000), ("chrY", 3_000_000))] == [2, 2, 1, 1]
    assert sexes.region_copies(woman, "chrX", 3_000_000, 3_000_100) == 2
    assert sexes.region_copies(woman, "chrY", 3_000_000, 3_000_100) == 0
    assert sexes.region_copies(xxy, "chrX", 500_000, 500_100) == 3
    assert sexes.region_copies({}, "chrX", 3_000_000, 3_000_100) == 2      # no karyotype
    assert sexes.region_copies({"X": 1, "Y": 1}, "X", 500_000, 500_100) == 2
    # one copy: haploid, any non-reference allele a carrier; elsewhere as given
    assert [sexes.written_gt(g, 1) for g in ((0, 0), (0, 1), (1, 1))] == [(0,), (1,), (1,)]
    assert sexes.written_gt((0, 1), 2) == (0, 1) and sexes.written_gt((1,), 1) == (1,)
    assert sexes.written_gt((None, None), 1) == (None, None)
    assert sexes.written_gt((-1, -1), 1) == (-1, -1)
    # the tables keep a haploid genotype as its pair (nalt 2)
    assert [sexes.table_gt(g) for g in ((0,), (1,), (0, 1), (-1, -1), ())] == \
        ["0/0", "1/1", "0/1", "./.", "./."]
    assert sexes.is_ref_gt((0,)) and sexes.is_ref_gt((0, 0))
    assert not any(sexes.is_ref_gt(g) for g in ((1,), (0, 1), (), None, (None, None)))


def test_inversion_and_insertion_records_with_one_copy():
    import pysam

    from svengers import ins, inv

    hdr = pysam.VariantHeader()
    hdr.contigs.add("chrX", length=10_000_000)
    inv.add_header(hdr)
    ins.add_header(hdr)
    hdr.add_sample("M")
    vf = pysam.VariantFile("-", "w", header=hdr)
    v = inv.Inversion(contig="chrX", start=3_000_000, end=3_010_000)
    v.gt = "1/1"
    assert inv.new_record(vf, v, "M", "i1", copies=1).samples["M"]["GT"] == (1,)
    assert inv.new_record(vf, v, "M", "i2").samples["M"]["GT"] == (1, 1)
    i = ins.Insertion(contig="chrX", pos=3_000_000)
    i.gt = "0/1"
    assert ins.new_record(vf, i, "M", "s1", copies=1).samples["M"]["GT"] == (1,)
