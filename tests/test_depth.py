"""Depth bedgraph reading (svengers.extract.depth)."""

import pysam
import pytest

from svengers.extract.depth import read_depth_bedgraph


def test_a_contig_missing_from_the_bedgraph_is_an_error(tmp_path):
    """It was read as zero depth with a warning: a whole-chromosome loss, and a
    missing chrX read as a male karyotype. mosdepth writes every contig of the
    alignment header (zeros included), so a missing one is another reference or
    a truncated file."""
    bg = tmp_path / "s.by1000.bedgraph"
    bg.write_text("chr1\t0\t2000\t30.5\nchr1\t2000\t3000\t0\n")
    pysam.tabix_compress(str(bg), str(bg) + ".gz", force=True)
    pysam.tabix_index(str(bg) + ".gz", preset="bed", force=True)
    depth = read_depth_bedgraph(str(bg) + ".gz", "chr1", 4, 1000)
    assert depth.tolist() == [30.5, 30.5, 0.0, 0.0]   # a contig's missing bins stay 0
    with pytest.raises(ValueError, match="no row for contig chrX"):
        read_depth_bedgraph(str(bg) + ".gz", "chrX", 4, 1000)
