"""Per-site genotype priors from the cohort (C.2): Hardy-Weinberg at the site's
own allele frequency, estimated by EM over every genome's genotype likelihoods.

The per-sample genotyper scores a site with the priors of a random locus (0/1
1e-4, 1/1 1e-6): right for calling a new event, wrong at a merged site, which
is known to be polymorphic. On HG002 force-genotyped at its GIAB v5.0q
deletions, 35 % of the true carriers came out 0/0 and most of the remaining
errors were 1/1 called 0/1 (review C.2, 2026-12-02). Here, per site:

- the genotype likelihoods (flat prior, phred, from the genotype tables) of
  every genome with a row;
- f, the alt-allele frequency: EM from the current genotypes, prior
  Hardy-Weinberg at f (0/0, 0/1, 1/1 = (1-f)^2, 2f(1-f), f^2; on a haploid
  contig 0, 1 = 1-f, f), f = (sum of expected alt copies + 1/2) / (alleles + 1);
- GT and GQ from the posterior at the final f. A genome whose own call
  nominated the site keeps its best non-reference genotype, as before.

RQ (reference quality, flat prior) is untouched: the de novo tests read it.
The EM runs only in runs of at least 50 genomes (cohort-filter
``hwe_min_samples``): in a trio it follows its three genomes (one carrier is
f = 1/3) and turned correct genotypes wrong in the golden family. A smaller
run takes f from the matching site of a reference cohort (``--known-sites``:
(AC + 1/2) / (AN + 1) there, ``site_fixed``); a site the reference lacks keeps
its per-sample genotypes. Genomes without likelihoods (tables written before
3.0) keep their genotype and do not enter the estimate.
"""

from __future__ import annotations

import numpy as np

UNKNOWN = 255   # phred value of an unknown or impossible genotype


def site_em(pl: np.ndarray, nalt: np.ndarray, haploid: np.ndarray, own: np.ndarray,
            iterations: int = 10) -> tuple[np.ndarray, np.ndarray, float] | None:
    """Re-genotype one site.

    ``pl``: (n, 3) uint8 phred likelihoods of 0/0, 0/1, 1/1 (255 unknown);
    ``nalt``: (n,) current alt copies (-1 no call); ``haploid``: (n,) bool;
    ``own``: (n,) bool. Returns (nalt, gq, f) for all n genomes (unchanged
    where there are no likelihoods), or None when no genome has any.
    """
    usable = (nalt >= 0) & (pl[:, 0] < UNKNOWN)
    if not usable.any():
        return None
    lik, hap = _likelihoods(pl[usable], haploid[usable])
    ploidy = np.where(hap, 1, 2)
    dose0 = np.where(hap, (nalt[usable] > 0).astype(float), nalt[usable].astype(float))
    alleles = float(ploidy.sum())
    f = (dose0.sum() + 0.5) / (alleles + 1.0)
    for _ in range(iterations):
        post = _posterior(lik, hap, f)
        expected = np.where(hap, post[:, 2], post[:, 1] + 2.0 * post[:, 2])
        f_new = (expected.sum() + 0.5) / (alleles + 1.0)
        if abs(f_new - f) < 1e-6:
            f = f_new
            break
        f = f_new
    out_nalt, out_gq = _call(nalt, usable, own, _posterior(lik, hap, f))
    return out_nalt, out_gq, float(f)


def site_fixed(pl: np.ndarray, nalt: np.ndarray, haploid: np.ndarray, own: np.ndarray,
               f: float) -> tuple[np.ndarray, np.ndarray] | None:
    """Re-genotype one site at Hardy-Weinberg priors of a given alt-allele
    frequency ``f`` (0 < f < 1; a reference cohort's): arguments and result as
    ``site_em``, without the frequency."""
    usable = (nalt >= 0) & (pl[:, 0] < UNKNOWN)
    if not usable.any():
        return None
    lik, hap = _likelihoods(pl[usable], haploid[usable])
    return _call(nalt, usable, own, _posterior(lik, hap, f))


def _likelihoods(pl: np.ndarray, hap: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    lik = np.where(pl >= UNKNOWN, 0.0, 10.0 ** (-pl.astype(np.float64) / 10.0))
    lik[hap, 1] = 0.0                              # no 0/1 on a haploid contig
    return lik, hap


def _call(nalt: np.ndarray, usable: np.ndarray, own: np.ndarray,
          post: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """GT and GQ from the posteriors of the usable genomes; a genome whose own
    call nominated the site keeps its best non-reference genotype."""
    best = post.argmax(axis=1)
    p_best = post[np.arange(len(post)), best]
    own_u = own[usable]
    forced = own_u & (best == 0)
    if forced.any():
        nr = post[forced][:, 1:]
        k = nr.argmax(axis=1)
        tot = nr.sum(axis=1)
        p_nr = np.where(tot > 0, nr[np.arange(len(nr)), k] / np.where(tot > 0, tot, 1), 1.0)
        best[forced] = 1 + k
        p_best[forced] = p_nr
    gq = np.minimum(99, np.floor(-10.0 * np.log10(np.maximum(1.0 - p_best, 1e-10)))).astype(np.int8)
    out_nalt, out_gq = nalt.copy(), np.zeros(len(nalt), dtype=np.int8)
    out_nalt[usable] = best.astype(np.int8)
    out_gq[usable] = gq
    return out_nalt, out_gq


def _posterior(lik: np.ndarray, hap: np.ndarray, f: float) -> np.ndarray:
    prior = np.where(hap[:, None], np.array([1 - f, 0.0, f]),
                     np.array([(1 - f) ** 2, 2 * f * (1 - f), f * f]))
    w = lik * prior
    tot = w.sum(axis=1, keepdims=True)
    return np.where(tot > 0, w / np.where(tot > 0, tot, 1), np.array([1.0, 0.0, 0.0]))
