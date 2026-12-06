"""Unified genotype likelihood: read depth + junction support + BAF.

For a candidate DEL/DUP with genotypes g in {0/0, 0/1, 1/1} (diploid contig)
or {0, 1} (haploid), the posterior combines:

- RD:   Gaussian likelihood of the per-bin copy ratio around the expected
        ratio of g, variance scaling with the mean (as in the HMM), total
        depth weight capped so megabase events don't saturate;
- PE/SR: Poisson likelihood of the junction-supporting read count with rate
        proportional to the (haploid) dosage of the variant allele;
- BAF:  beta(-mixture) likelihood of clear-het VAFs inside the event under
        the copy state implied by g.

This is deliberately a *generative, interpretable* model: each term is also
exported as a feature to the downstream calibrated filter.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
from scipy.special import betaln, gammaln, xlog1py, xlogy
from scipy.stats import poisson

from ..config import GenotypeConfig
from ..sexes import ParView
from ..variants import CNVCall

logger = logging.getLogger(__name__)

_MIN_RATIO_VAR = 0.05
_MAX_DEPTH_BINS = 200      # cap on effective depth-informative bins
_MAX_BAF_SITES = 50        # cap on effective BAF sites
_FLANK_BINS = 5            # bins each side giving an edge bin's copy ratio outside the event
_HET_OVERDISPERSION = 2.0   # local het density varies ~2x around the contig rate


def expected_ratio(alt_dosage: int, svtype: str, ploidy: int) -> float:
    """Expected copy ratio (diploid-normalized) given alt allele dosage."""
    cn = ploidy + alt_dosage * (1 if svtype == "DUP" else -1)
    return max(cn, 0) / 2.0


def _ratio_loglik(ratio: np.ndarray, expected: float, sigma0: float,
                  extra_sd: np.ndarray | None = None) -> float:
    var = sigma0**2 * max(expected, _MIN_RATIO_VAR)
    if extra_sd is not None:
        var = var + (extra_sd * expected) ** 2
    ll = -0.5 * np.log(2 * np.pi * var) - 0.5 * (ratio - expected) ** 2 / var
    if len(ll) > _MAX_DEPTH_BINS:
        ll = ll * (_MAX_DEPTH_BINS / len(ll))
    return float(np.sum(ll))


def _poisson_loglik(count: int, rate: float) -> float:
    rate = max(rate, 1e-6)
    return float(count * np.log(rate) - rate - gammaln(count + 1))


def _nb_loglik(count: int, mean: float, alpha: float) -> float:
    """Negative-binomial log-likelihood, variance = mean + alpha*mean^2.

    alpha -> 0 recovers Poisson; alpha > 0 flattens the het-vs-hom contrast a
    raw read count can support, which is what junction-read counts warrant.
    """
    if alpha <= 0:
        return _poisson_loglik(count, mean)
    mean = max(mean, 1e-6)
    r = 1.0 / alpha
    p = r / (r + mean)
    return float(
        gammaln(count + r) - gammaln(r) - gammaln(count + 1)
        + r * np.log(p) + count * np.log1p(-p)
    )


def _bb_loglik(alt: int, total: int, p: float, kappa: float) -> float:
    """Beta-binomial log-likelihood of `alt` alt observations among `total`
    (alt + reference), mean alt fraction p, concentration kappa."""
    if total <= 0:
        return 0.0
    p = min(max(p, 1e-6), 1 - 1e-6)
    a, b = kappa * p, kappa * (1 - p)
    return float(
        gammaln(total + 1) - gammaln(alt + 1) - gammaln(total - alt + 1)
        + betaln(alt + a, total - alt + b) - betaln(a, b)
    )


def alt_fraction(dosage: int, ploidy: int, svtype: str, rho: float,
                 eps0: float, eps2: float) -> float:
    """Expected alt / (alt + ref) of a genome with `dosage` alt copies of `ploidy`."""
    if dosage <= 0:
        return eps0
    if svtype == "DUP":     # tandem: the duplicated haplotype keeps its reference junctions
        return dosage * rho / (dosage * rho + ploidy)
    if dosage >= ploidy:
        return 1.0 - eps2
    return dosage * rho / (dosage * rho + (ploidy - dosage))


def _baf_loglik(
    vaf: np.ndarray, alt_dosage: int, svtype: str, ploidy: int, mismap: float = 0.01,
    concentration: float = 30.0,
) -> float:
    """Log-likelihood of clear-het VAFs (0.15-0.85) under the implied CN."""
    if len(vaf) == 0:
        return 0.0
    weight = min(1.0, _MAX_BAF_SITES / len(vaf))
    cn = ploidy + alt_dosage * (1 if svtype == "DUP" else -1)
    if cn <= 1:
        return float(np.log(mismap) * len(vaf) * weight)
    means = [i / cn for i in range(1, cn)] or [0.5]
    v = np.clip(vaf, 1e-3, 1 - 1e-3)
    parts = np.stack(
        [_beta_logpdf(v, m * concentration, (1 - m) * concentration) for m in means]
    )
    m = parts.max(axis=0)
    site_ll = m + np.log(np.exp(parts - m).mean(axis=0))
    return float(site_ll.sum() * weight)


def _beta_logpdf(x: np.ndarray, a: float, b: float) -> np.ndarray:
    """scipy.stats.beta.logpdf(x, a, b) for x inside (0, 1) and a, b > 0,
    without the generic distribution machinery: the same expression scipy
    evaluates (x promoted to float64 as it does), so the same bits."""
    x = np.asarray(x, dtype=np.promote_types(np.asarray(x).dtype, np.float64))
    lp = xlog1py(b - 1.0, -x) + xlogy(a - 1.0, x)
    lp -= betaln(a, b)
    return lp


def _baf_window(data: ContigData, start: int, end: int) -> np.ndarray:
    """VAFs of the BAF sites in [start, end): two binary searches on the
    positions (sorted, as read from the store or a tabix file) instead of a
    mask over the contig's sites per call; the mask if they are not sorted."""
    pos = data.baf_pos
    cached = getattr(data, "_baf_sorted", None)
    if cached is None or cached[0] is not pos:
        cached = (pos, bool(len(pos) < 2 or (pos[1:] >= pos[:-1]).all()))
        data._baf_sorted = cached
    if not cached[1]:
        return data.baf_vaf[(pos >= start) & (pos < end)]
    lo = int(np.searchsorted(pos, np.int64(start), "left"))
    hi = int(np.searchsorted(pos, np.int64(end), "left"))
    return data.baf_vaf[lo:max(lo, hi)]


def _flank_ratio(data: "ContigData", b0: int, b1: int, ploidy: int) -> float:
    """Median copy ratio of the unmasked bins beside [b0, b1) (the baseline of
    ``ploidy`` copies when none)."""
    lo, hi = max(b0 - _FLANK_BINS, 0), min(b1 + _FLANK_BINS, len(data.ratio))
    side = np.r_[lo:b0, b1:hi]
    side = side[~data.mask[side]]
    return float(np.median(data.ratio[side])) if len(side) else ploidy / 2.0


@dataclass
class ContigData:
    """Per-contig evidence arrays the genotyper slices from."""

    ratio: np.ndarray        # corrected copy ratio per bin (diploid units: PAR bins scaled, sexes.apply_par)
    mask: np.ndarray         # excluded bins
    baf_pos: np.ndarray
    baf_vaf: np.ndarray
    bin_size: int
    ploidy: int
    mean_depth: float        # diploid-normalized units of the ratio denominator
    sigma0: float
    het_rate: float | None = None  # clear hets per bp on the contig; None: no paralog check
    pair_min_size: int = 2**62   # smallest event the reference pair channel informs (5 insert sigmas)
    extra_sd: np.ndarray | None = None  # per-bin relative population spread (PoN variance mode)
    par: ParView | None = None   # the PARs where they have their own copies (a man's chrX)

    def ploidy_at(self, start: int, end: int) -> int:
        """Copies at [start, end): the PARs' for an event overlapping one (as
        sexes.site_mode, which the cohort VCF's genotype ploidy follows)."""
        if self.par is not None and self.par.overlaps(start, end):
            return self.par.ploidy
        return self.ploidy


class Genotyper:
    def __init__(self, config: GenotypeConfig, max_cn: int = 5, site_background: bool = False):
        """`site_background`: support is counted around a site for any genome (cohort
        genotyper): the genotype likelihoods written for the cohort's per-site
        priors (``call.gl``) use the fitted 0/0 background of such counts
        (junction_rate_ref). GT, GQ and RQ keep the mismap term in every case: under
        the random-locus priors the fitted background would call most carriers at a
        site 0/0 (see GenotypeConfig)."""
        self.config = config
        self.max_cn = max_cn
        self.site_background = site_background

    def _genotypes(self, ploidy: int) -> list[tuple[tuple[int, ...], int]]:
        """(GT tuple, alt dosage) per genotype, with priors aligned. One copy: the
        haploid genotypes 0 and 1 (written so in the sample's VCF; before 3.0 as
        0/0 and 1/1, which read as two alleles; the genotype tables keep that pair,
        sexes.table_gt)."""
        if ploidy == 1:
            return [((0,), 0), ((1,), 1)]
        return [((0, 0), 0), ((0, 1), 1), ((1, 1), 2)]

    def _priors(self, ploidy: int) -> np.ndarray:
        c = self.config
        if ploidy == 1:
            p = np.array([1 - c.het_prior, c.het_prior])
        else:
            p = np.array([1 - c.het_prior - c.hom_prior, c.het_prior, c.hom_prior])
        return np.log(p)

    def genotype(self, call: CNVCall, data: ContigData) -> None:
        """Assign GT/GQ and integer CN/CNQ to the call (in place)."""
        b0 = call.start // data.bin_size
        b1 = max(-(-call.end // data.bin_size), b0 + 1)
        sel_mask = data.mask[b0:b1]
        ratio = data.ratio[b0:b1][~sel_mask]
        xsd = data.extra_sd[b0:b1][~sel_mask] if data.extra_sd is not None else None

        vaf_all = _baf_window(data, call.start, call.end)
        hets = vaf_all[(vaf_all > 0.15) & (vaf_all < 0.85)]
        call.baf_n = int(len(hets))
        if len(hets):
            call.baf_dev = float(np.mean(np.abs(hets - 0.5)))
        if self._paralog_dense(len(hets), call.end - call.start, data.het_rate):
            hets = hets[:0]

        support = call.pe_support + call.sr_support + call.cig_support
        haploid_cov = data.mean_depth / 2.0

        use_ref = self.config.ref_channel and not np.isnan(call.ref_reads)
        ploidy = data.ploidy_at(call.start, call.end)
        genotypes = self._genotypes(ploidy)
        logp = self._priors(ploidy).copy()
        # reference channel: the beta-binomial on alt / (alt + reference) tells
        # the carrier genotypes apart (het against hom), entered relative to the
        # best of them so that it never moves a site towards 0/0 by itself
        ref_terms = None
        if use_ref:
            carriers = [d for _gt, d in genotypes if d > 0]
            bb = {d: self._ref_loglik(call, d, data, ploidy) for d in carriers}
            top = max(bb.values()) if bb else 0.0
            ref_terms = {d: bb[d] - top for d in carriers}
        # sub-bin dilution: a 100 bp event only shifts its 1 kb bin's depth by
        # ~10%, so the expected ratio must be pulled toward 1 accordingly —
        # otherwise the depth term vetoes every junction-supported small event
        span = (b1 - b0) * data.bin_size
        dilution = min(1.0, call.size / span) if span else 1.0
        bg_shift = 0.0   # site background minus mismap term, 0/0 only, for call.gl
        for i, (_gt, dosage) in enumerate(genotypes):
            if len(ratio):
                expected = expected_ratio(dosage, call.svtype, ploidy)
                baseline = ploidy / 2.0
                diluted = baseline + (expected - baseline) * dilution
                logp[i] += _ratio_loglik(ratio, diluted, data.sigma0, xsd)
            if call.source != "DEPTH" or support > 0 or use_ref:
                # negative binomial on the alt count: expected support by size
                # class and genotype; a haploid carrier (dosage 1 of 1) uses the
                # 0/1 rate. It decides carrier against non-carrier: the absolute
                # count is the evidence there (a dozen junction reads at a
                # reference site are unlikely whatever the reference count)
                if dosage == 0:
                    rate = self.config.mismap_rate * data.mean_depth
                    alpha = self.config.mismap_overdispersion
                    if self.site_background:
                        per_unit, alpha0 = self.config.background_params(call.size)
                        if per_unit is not None:
                            bg_shift = (_nb_loglik(support, per_unit * haploid_cov, alpha0)
                                        - _nb_loglik(support, rate, alpha))
                else:
                    per_unit, alpha = self.config.junction_params(call.size, dosage)
                    rate = per_unit * haploid_cov
                logp[i] += _nb_loglik(support, rate, alpha)
            if ref_terms is not None and dosage > 0:
                logp[i] += ref_terms[dosage]
            logp[i] += self._baf_loglik_safe(hets, dosage, call.svtype, ploidy)

        # how firmly the data alone (flat prior) rule out the event: a parent
        # with no junction read at a small deletion is 0/0 GQ ~45 by the
        # het prior only, which made inherited polymorphisms missed in both
        # parents look like confirmed de novo
        lik = logp - self._priors(ploidy)
        lik -= lik.max()
        gl = lik.copy()
        gl[0] += bg_shift
        gl -= gl.max()
        call.gl = tuple(float(x) for x in gl)
        p_flat = np.exp(lik)
        p_flat /= p_flat.sum()
        call.rq = int(min(99, -10 * np.log10(max(1 - p_flat[0], 1e-10))))

        logp -= logp.max()
        post = np.exp(logp)
        post /= post.sum()
        best = int(np.argmax(post))
        call.gt = genotypes[best][0]
        call.gq = int(min(99, -10 * np.log10(max(1 - post[best], 1e-10))))
        # conditional on the call being real: the genotype prior (het 1e-4)
        # outweighs the few junction reads of a small event on a 1 kb-depth
        # genome, so a call the filter passes can come out 0/0 here (~1,200
        # per genome); its GT must then be the best non-reference genotype
        nr = logp[1:] - logp[1:].max()
        p_nr = np.exp(nr)
        p_nr /= p_nr.sum()
        k = int(np.argmax(p_nr))
        call.gt_alt = genotypes[1 + k][0]
        call.gq_alt = int(min(99, -10 * np.log10(max(1 - p_nr[k], 1e-10))))

        # integer CN from depth alone on the final coordinates. An edge bin
        # holds the flanks' copy number outside the event: a 1.7 kb CN0 inside
        # a het deletion, read on whole bins, came out CN1 (and a het
        # deletion that size CN2). Below a bin the depth cannot tell the
        # states apart, and such events keep whole-bin reading
        if len(ratio):
            states = np.arange(self.max_cn + 1)
            if call.size >= data.bin_size:
                idx = np.arange(b0, b1)[~sel_mask]
                cover = (np.minimum((idx + 1) * data.bin_size, call.end)
                         - np.maximum(idx * data.bin_size, call.start))
                frac = np.clip(cover / data.bin_size, 0.0, 1.0)[:, None]
                base = _flank_ratio(data, b0, b1, ploidy)
            else:
                frac, base = np.ones((len(ratio), 1)), 0.0
            expected = base * (1 - frac) + (states / 2.0)[None, :] * frac
            var = data.sigma0**2 * np.maximum(expected, _MIN_RATIO_VAR)
            if xsd is not None:
                var = var + (xsd[:, None] * expected) ** 2
            ll = -0.5 * np.log(2 * np.pi * var) - 0.5 * (ratio[:, None] - expected) ** 2 / var
            if len(ratio) > _MAX_DEPTH_BINS:
                ll = ll * (_MAX_DEPTH_BINS / len(ratio))
            tot = ll.sum(axis=0)
            tot -= tot.max()
            cn_post = np.exp(tot)
            cn_post /= cn_post.sum()
            call.cn = int(np.argmax(cn_post))
            call.cn_posterior = float(cn_post[call.cn])
            call.mean_ratio = float(ratio.mean())
            call.n_bins = int(b1 - b0)
            call.masked_frac = float(sel_mask.mean())

    def _ref_loglik(self, call: CNVCall, dosage: int, data: ContigData, ploidy: int) -> float:
        """Beta-binomial junction term on alt / (alt + reference), reads and
        (for events of at least `pair_min_size`) pairs."""
        c = self.config
        ll = 0.0
        channels = [("reads", call.sr_support + call.cig_support, call.ref_reads)]
        if call.size >= data.pair_min_size:
            channels.append(("pairs", call.pe_support, call.ref_pairs))
        for name, alt, ref in channels:
            total = int(round(alt + ref))
            if total <= 0:
                continue
            rho, kappa, eps2 = c.ref_params(call.size, name)
            eps0 = c.ref_eps0_reads if name == "reads" else c.ref_eps0_pairs
            p = alt_fraction(dosage, ploidy, call.svtype, rho, eps0, eps2)
            ll += _bb_loglik(int(alt), max(total, int(alt)), p,
                             c.ref_kappa0 if dosage == 0 else kappa)
        return ll

    def _paralog_dense(self, n_het: int, length: int, het_rate: float | None) -> bool:
        """More hets than a diploid stretch of this length yields: they come
        from reads of a paralog mapped here, present whatever the copy number,
        so they say nothing about the genotype (a common deletion's carriers
        would otherwise each pay log(mismap) per het and fall to 0/0)."""
        p = self.config.baf_paralog_p
        if not het_rate or p <= 0 or n_het == 0:
            return False
        expected = _HET_OVERDISPERSION * het_rate * max(length, 1)
        return float(poisson.sf(n_het - 1, expected)) < p

    def _baf_loglik_safe(
        self, hets: np.ndarray, dosage: int, svtype: str, ploidy: int
    ) -> float:
        try:
            return _baf_loglik(hets, dosage, svtype, ploidy)
        except Exception:  # pragma: no cover - defensive: BAF must never kill a call
            logger.exception("BAF likelihood failed; ignoring BAF term")
            return 0.0
