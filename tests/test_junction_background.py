"""Junction support of non-carriers at a site: the fitted 0/0 background
(GenotypeConfig.junction_rate_ref) of the likelihoods the cohort genotyper writes."""

import numpy as np
import pytest

from svengers.config import GenotypeConfig
from svengers.genotype.likelihood import ContigData, Genotyper
from svengers.variants import CNVCall


def test_background_params_and_validation():
    legacy = GenotypeConfig(junction_rate_ref=(), mismap_overdispersion=0.7)
    assert legacy.background_params(100) == (None, 0.7)
    c = GenotypeConfig(junction_rate_ref=(0.1, 0.2, 0.3, 0.4, 0.5),
                       junction_overdispersion_ref=(1.0, 2.0, 3.0, 4.0, 5.0))
    assert c.background_params(100) == (0.1, 1.0)
    assert c.background_params(150) == (0.2, 2.0)     # edges are lower bounds of the next class
    assert c.background_params(10**6) == (0.5, 5.0)
    with pytest.raises(ValueError, match="junction_rate_ref"):
        GenotypeConfig(junction_rate_ref=(0.1, 0.2))
    with pytest.raises(ValueError, match="junction_overdispersion_ref"):
        GenotypeConfig(junction_overdispersion_ref=(1.0, 2.0))


def _data(depth=40.0, n_bins=60):
    """No depth term (every bin masked) and no BAF: the junction term alone."""
    return ContigData(ratio=np.ones(n_bins, dtype=np.float32), mask=np.ones(n_bins, bool),
                      bin_size=1000, sigma0=0.1, mean_depth=depth, ploidy=2,
                      baf_pos=np.empty(0, np.int64), baf_vaf=np.empty(0, np.float32))


def _gl(size, support, **cfg):
    """Flat-prior log-likelihoods (0/0, 0/1, 1/1) of a deletion with `support` reads,
    genotyped at a site (cohort genotyper)."""
    c = CNVCall(contig="chr1", start=20_100, end=20_100 + size, svtype="DEL", source="JUNCTION",
                sr_support=support)
    Genotyper(GenotypeConfig(het_prior=1 / 3, hom_prior=1 / 3, **cfg),
              site_background=True).genotype(c, _data())
    return c.gl


def test_stray_reads_no_longer_argue_for_a_carrier():
    """At a 120 bp site at 40x, against the 2.8 background (0.005 x depth = 0.2 reads
    at 0/0) two and three stray reads favour a carrier (+1.1, +2.8 nats); against the
    fitted one (~1.4 reads) they lean 0/0. A carrier's dozen reads still lead."""
    def lead(n, **cfg):
        gl = _gl(120, n, **cfg)
        return max(gl[1], gl[2]) - gl[0]
    assert lead(2, junction_rate_ref=()) > 1.0 and lead(3, junction_rate_ref=()) > 2.5
    assert lead(2) < 0 and lead(3) < 0
    assert lead(12) > 4.0


def test_background_reaches_the_likelihoods_only():
    """At a site, the fitted background changes the likelihoods written for the per-site
    priors (gl) but not GT/GQ/RQ: under the random-locus priors it would turn a 500 bp
    het with 12 reads at 40x into 0/0 (4.4 nats of evidence against the 9.2 of the het
    prior)."""
    def run(site):
        c = CNVCall(contig="chr1", start=20_000, end=20_500, svtype="DEL", source="JUNCTION",
                    sr_support=12)
        Genotyper(GenotypeConfig(), site_background=site).genotype(c, _data())
        return c
    own, site = run(False), run(True)
    assert own.gt == site.gt == (0, 1)
    assert (own.gq, own.rq) == (site.gq, site.rq)
    lead = lambda c: max(c.gl[1], c.gl[2]) - c.gl[0]   # noqa: E731
    assert lead(own) > 15 and 3 < lead(site) < 6
