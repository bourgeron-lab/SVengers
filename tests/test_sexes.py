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
    assert [sexes.from_store(2, 1).at(m) for m in modes] == [2, 2, 2, 1]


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
