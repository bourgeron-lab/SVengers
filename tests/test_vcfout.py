import pysam

from svengers.reference import Contig
from svengers.variants import CNVCall
from svengers.vcfout import clamp_end, info_one, span, spec_coords, write_vcf

CHRX_LEN = 156_040_895  # GRCh38 chrX; dataset_paper had a site ending 156,041,002


def test_clamp_end():
    assert clamp_end(1_000, 5_000, 10_000) == 5_000  # inside: untouched
    assert clamp_end(9_000, 11_000, 10_000) == 10_000  # written END = 10,000
    assert clamp_end(9_999, 11_000, 10_000) == 10_000  # never empty
    assert clamp_end(1_000, 5_000, None) == 5_000  # unknown contig: untouched


def test_depth_segment_last_bin_overhanging_contig(tmp_path):
    # 40 depth bins of 1 kb: the last bin [156,040,000, 156,041,000) runs
    # 105 bp past the end of chrX
    overhang = CNVCall(
        contig="chrX", start=156_001_000, end=156_041_000, svtype="DEL",
        source="DEPTH", n_bins=40, gt=(0, 1), gq=50, cn=1,
    )
    inside = CNVCall(
        contig="chrX", start=100_000_000, end=100_020_000, svtype="DUP",
        source="DEPTH", n_bins=20, gt=(0, 1), gq=50, cn=3,
    )
    out = tmp_path / "s.vcf.gz"
    write_vcf([overhang, inside], [Contig("chrX", CHRX_LEN, "X")], "S", out)

    recs = {r.info["SVTYPE"]: r for r in pysam.VariantFile(str(out))}
    rec = recs["DEL"]
    assert rec.pos == 156_001_000  # padding base before the first deleted one
    assert rec.stop == CHRX_LEN  # END on the last base, not 156,041,001
    assert info_one(rec, "SVLEN") == -(CHRX_LEN - 156_001_000)
    assert "END=156040895;" in str(rec)
    # inside the contig: POS = start, END = end (1-based), the VCF spec
    assert (recs["DUP"].pos, recs["DUP"].stop) == (100_000_000, 100_020_000)
    assert info_one(recs["DUP"], "SVLEN") == 20_000


def test_vcf43_header_reference_bases_and_homology_interval(tmp_path):
    """VCF 4.3 as the docs said (pysam wrote 4.2), SVLEN and HOMLEN Number=.
    as the 4.3 spec declares them, REF the reference base at POS (was N; an
    IUPAC code or no reference: N), and a precise junction's micro-homology as
    CIPOS/CIEND (it slides over it; was absent, read as (0, 0))."""
    import gzip

    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "ACGTRYacgtN" * 100 + "\n")     # IUPAC R, Y; lower case
    pysam.faidx(str(fa))
    kw = dict(contig="chr1", source="JUNCTION", n_bins=1, gt=(0, 1), gq=50, cn=1)
    homology = CNVCall(start=101, end=301, svtype="DEL", precise=True, cipos=(-2, 3),
                       ciend=(-2, 3), info_extra={"HOMLEN": 5}, **kw)
    blunt = CNVCall(start=403, end=600, svtype="DUP", precise=True, **kw)
    imprecise = CNVCall(start=709, end=900, svtype="DEL", cipos=(-150, 150), ciend=(-150, 150), **kw)
    contigs = [Contig("chr1", 1100, "autosome")]
    out = tmp_path / "s.vcf.gz"
    write_vcf([homology, blunt, imprecise], contigs, "S", out, fasta=fa)
    lines = gzip.open(out, "rt").read().splitlines()
    assert lines[0] == "##fileformat=VCFv4.3"
    assert sum(ln.startswith("##fileformat") for ln in lines) == 1
    with pysam.VariantFile(str(out)) as vf:
        assert vf.header.version == "VCFv4.3"
        assert vf.header.info["SVLEN"].number == "." and vf.header.info["HOMLEN"].number == "."
        h, b, i = list(vf)
    # POS 101 is ref[100] = "C"; POS 403, ref[402] = "a"; POS 709, ref[708] = "R"
    assert (h.ref, b.ref, i.ref) == ("C", "A", "N")
    assert h.info["CIPOS"] == (-2, 3) and h.info["CIEND"] == (-2, 3)
    assert info_one(h, "HOMLEN") == 5 and "IMPRECISE" not in h.info
    assert "CIPOS" not in b.info and "CIEND" not in b.info
    assert i.info["IMPRECISE"] and i.info["CIPOS"] == (-150, 150)
    write_vcf([blunt], contigs, "S", tmp_path / "n.vcf.gz")    # no reference: N
    assert next(iter(pysam.VariantFile(str(tmp_path / "n.vcf.gz")))).ref == "N"


def test_info_one_reads_the_old_and_new_numbers():
    """SVLEN/HOMLEN: Number=1 before 3.0 (a value), Number=. since (a tuple)."""
    for number in ("1", "."):
        h = pysam.VariantHeader()
        h.contigs.add("c", length=100)
        h.info.add("SVLEN", number, "Integer", "l")
        r = h.new_record(contig="c", start=1, stop=2, alleles=("A", "<DEL>"))
        assert info_one(r, "SVLEN", 0) == 0                  # absent
        r.info["SVLEN"] = -5
        assert info_one(r, "SVLEN") == -5
        assert info_one(r, "HOMLEN", -1) == -1               # undeclared


def test_coordinates_round_trip(tmp_path):
    """POS is the padding base, END the last affected base, and span() gives
    back the internal half-open interval (genetics-viz issue: a junction
    deletion's POS sat one base past the breakpoint read from the clips)."""
    call = CNVCall(
        contig="chr1", start=39_537_353, end=39_543_232, svtype="DEL",
        source="JUNCTION", n_bins=6, gt=(0, 1), gq=50, cn=1,
    )
    out = tmp_path / "s.vcf.gz"
    write_vcf([call], [Contig("chr1", 248_956_422, "autosome")], "S", out)
    with pysam.VariantFile(str(out)) as vf:
        assert spec_coords(vf.header)
        (rec,) = vf
        assert (rec.pos, rec.stop, info_one(rec, "SVLEN")) == (39_537_353, 39_543_232, -5_879)
        assert span(rec, spec_coords(vf.header)) == (39_537_353, 39_543_232)


def test_legacy_vedette_coordinates(tmp_path):
    """A Vedette VCF written before v1.4.0 (POS = start + 1, END = end + 1)
    is read back to the same interval; foreign VCFs follow the spec."""
    header = pysam.VariantHeader()
    header.add_line("##source=vedette-1.3.3")
    header.contigs.add("chr1", length=1_000_000)
    header.add_line('##ALT=<ID=DEL,Description="Deletion">')
    header.info.add("SVTYPE", "1", "String", "x")
    header.info.add("SVLEN", "1", "Integer", "x")
    path = tmp_path / "old.vcf"
    with pysam.VariantFile(str(path), "w", header=header) as o:
        rec = o.new_record(contig="chr1", start=1_000, stop=1_100, alleles=("N", "<DEL>"))
        rec.info["SVTYPE"] = "DEL"
        rec.info["SVLEN"] = -100  # htslib: END = POS + 100 = 1,101
        o.write(rec)
    with pysam.VariantFile(str(path)) as vf:
        assert not spec_coords(vf.header)
        (rec,) = vf
        assert (rec.pos, rec.stop) == (1_001, 1_101)
        assert span(rec, False) == (1_000, 1_100)
    foreign = pysam.VariantHeader()
    foreign.add_line("##source=Manta")
    assert spec_coords(foreign)
