"""A0: junction support expected per size class and genotype (GenotypeConfig)."""

import numpy as np
import pytest

from svengers.config import GenotypeConfig, load_config
from svengers.genotype.likelihood import ContigData, Genotyper
from svengers.variants import CNVCall

LEGACY = dict(junction_size_edges=(), junction_rate_het=(0.12,), junction_rate_hom=(0.24,),
              junction_overdispersion=0.75, junction_rate_ref=())


def test_params_by_size_class_and_dosage():
    c = GenotypeConfig()
    assert c.junction_params(100, 1) == (0.48, 2.77)
    assert c.junction_params(100, 2) == (0.64, 2.77)
    assert c.junction_params(150, 1) == (0.44, 1.08)     # edges are lower bounds of the next class
    assert c.junction_params(2_000, 2) == (2.86, 0.79)
    assert c.junction_params(50_000, 1) == (1.09, 4.64)
    legacy = GenotypeConfig(**LEGACY)
    assert legacy.junction_params(100, 1) == (0.12, 0.75)
    assert legacy.junction_params(10**6, 2) == (0.24, 0.75)


def test_config_validation_and_toml(tmp_path):
    with pytest.raises(ValueError, match="one per size class"):
        GenotypeConfig(junction_size_edges=(100,), junction_rate_het=(1.0,), junction_rate_hom=(1.0, 2.0),
                       junction_overdispersion=0.5)
    with pytest.raises(ValueError, match="increasing"):
        GenotypeConfig(junction_size_edges=(300, 100), junction_rate_het=(1, 1, 1),
                       junction_rate_hom=(1, 1, 1), junction_overdispersion=0.5)
    cfg = tmp_path / "c.toml"
    cfg.write_text("[genotype]\njunction_size_edges = []\njunction_rate_het = [0.12]\n"
                   "junction_rate_hom = [0.24]\njunction_overdispersion = 0.75\njunction_rate_ref = []\n")
    g = load_config(cfg).genotype
    assert g.junction_size_edges == () and g.junction_rate_het == (0.12,)
    assert g.junction_params(500, 2) == (0.24, 0.75)


def _data(depth=40.0, n_bins=60):
    """No depth term (every bin masked) and no BAF: the junction term alone."""
    return ContigData(ratio=np.ones(n_bins, dtype=np.float32), mask=np.ones(n_bins, bool),
                      bin_size=1000, sigma0=0.1, mean_depth=depth, ploidy=2,
                      baf_pos=np.empty(0, np.int64), baf_vaf=np.empty(0, np.float32))


FLAT = dict(het_prior=1 / 3, hom_prior=1 / 3)


def _gt(size, support, **cfg):
    c = CNVCall(contig="chr1", start=20_100, end=20_100 + size, svtype="DEL", source="JUNCTION",
                sr_support=support)
    Genotyper(GenotypeConfig(**FLAT, **cfg)).genotype(c, _data())
    return c.gt


def test_small_het_no_longer_pushed_to_hom():
    """400 bp, 14 reads at 40x (0/1 expects 0.69 x 20 = 14, 1/1 27): 2.8 expected
    2.4 and 4.8 reads and called it 1/1."""
    assert _gt(400, 14, **LEGACY) == (1, 1)
    assert _gt(400, 14) == (0, 1)
    assert _gt(400, 27) == (1, 1)


def test_large_event_separates_het_and_hom():
    """3 kb at 40x: 0/1 expects ~21 reads, 1/1 ~57."""
    assert _gt(3_000, 21) == (0, 1)
    assert _gt(3_000, 57) == (1, 1)
    assert _gt(3_000, 21, **LEGACY) == (1, 1)      # 2.8: 2.4 / 4.8 expected, both far below
    assert _gt(3_000, 0) == (0, 0)


def test_no_read_is_weak_evidence_at_small_sites():
    """P(0 reads | 0/1) stays ~0.3 at 120 bp (heavy tail): a parent without a read
    at a small site keeps a low reference quality (de novo stays low-confidence)."""
    c = CNVCall(contig="chr1", start=20_100, end=20_220, svtype="DEL", source="JUNCTION")
    Genotyper(GenotypeConfig()).genotype(c, _data())
    assert c.gt == (0, 0) and c.rq < 20
