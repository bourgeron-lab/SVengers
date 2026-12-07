"""`svengers cohort-filter`: assemble per-sample genotype tables into a
multi-sample VCF with cohort metrics (AC/AF/NS, carrier-vs-caller discordance,
founder HWE, artifact flag).

Post-processing flags added on IGV feedback (family FAM-04, 2026-09-24:
10/13 PASS sites false, all carried by 8-9 members out of 9 and all
CohortArtifact at 46-100 % carriers in the 2670-sample cohort):

- ``HighCarrierFrac``: carried by >= ``carrier_frac_max`` of the genotyped
  samples — reference/mappability artifacts that HWE cannot see (everyone 1/1
  is in equilibrium) and that small family runs have no frequency to catch;
- ``CNDiscordant``: the re-genotyped copy number of most carriers contradicts
  the SV type (DUP with CN <= 1, DEL with CN >= 3);
- ``CommonRef``: with ``--known-sites`` (a reference cohort VCF, e.g. the
  2670-sample run), the matching site (same type, RO >= 0.5) is carried by
  >= ``known_common_frac`` of that cohort. REF_AF / REF_CARRIER_FRAC /
  REF_FILTER are annotated whenever a match exists.
- ``CohortArtifact`` from the reference (``known_artifacts``, INFO
  REF_ARTIFACT): a site common here (AF > ``artifact_af``) whose matching
  reference site is CohortArtifact. A small cohort has neither the power nor
  the stability of the founders' HWE test: PMS (206 founders) flags 0.46 % of
  its HWE failures differently whenever one founder is left out, against
  0.04 % on dataset_paper (1,688), and of PMS's 54,492 common sites matched
  in dataset_paper, dataset_paper flags 10,767 that PMS does not (76 the
  other way). Rare sites keep their own verdict.

On chrX / chrY outside the pseudo-autosomal regions a man carries one copy:
his genotype is written haploid (0 or 1), AN adds one allele for him and AC
one for a carrier, and a woman is not genotyped on chrY (GT '.', out of NS
and AN). Each sample's chrX / chrY copies come from its store (the genotype
table's ploidy, svengers.sexes; the copy number of its reference genotypes
on chrX for tables without it) and are written to the header, one
``##svengers_ploidy`` line per sample, for ped-annotate and the report; a
pedigree sex the store contradicts is flagged there (Mismatch=1). In the
PARs of chrX a sample carries its chrX and chrY copies together (two for a
man and a woman; sexes.par_copies), and its genotype there is called at
those copies (the table's ``ploidy_par``; tables before 3.0 called it at the
chrX ploidy, a man's 0/0 or 1/1). HWE takes the founders genotyped with two
copies, CNDiscordant compares a carrier's CN with the ploidy its genotype
was called at, and AN counts the alleles of the written GT (two at most: an
XXX or an XXY is written diploid). HWE is not tested on chrY. HighCarrierFrac takes
each sex's carrier fraction on chrX / chrY: pooled, the two sexes hid chrX
artifacts (a junction artifact carried by 96 % of the women and half of the
men sat at 0.6-0.75 of the cohort, below ``carrier_frac_max``).

- ``ChrYNoDepth``: on chrY outside the PARs, the copy number of fewer than
  half of the carriers supports the SV type (DUP above, DEL below the
  carrier's ploidy). dataset_paper: 453 of 525 chrY PASS sites were small
  junction-only calls in the Y repeats, carried by up to two thirds of the
  men at their baseline copy number, and a son disagreed with his father in
  40-54 % of the father/son pairs carrying them (20 % on the 70 deletions
  the copy number supports). Sites shorter than one depth bin
  (``CHRY_MIN_SIZE``) are flagged too, their carriers' CN being set by the
  junctions: on the 72 sites left, father/son discordance 34 % (DEL) and
  86 % (DUP) below 1 kb, 10 % and 24 % above.

Two trio flags (with a pedigree, autosomes only; a trio counts at a site when
the three are genotyped with GQ >= ``trio_min_gq``; RQ, the quality of the
carrier status, at insertion sites, see ``ins.genotype``):

- ``LowTransmission``: among the trios with one heterozygous parent and the
  other 0/0 (INFO TR_OPP), the child carries in < ``low_transmission`` of
  them (INFO TR_RATE), with >= ``trio_min_opp`` such trios. A true variant
  is transmitted half of the time; parents 'carrying' a noise genotype
  transmit nothing.
- ``DeNovoExcess``: >= ``denovo_excess_n`` carrier children have both
  parents 0/0 and a copy ratio that does not support the SV type (DEL with
  RD > ``denovo_rd_del``, DUP with RD < ``denovo_rd_dup``; INFO DN_NODEPTH),
  and they are >= ``denovo_excess_frac`` of the carrier children (DN_FRAC
  counts every de novo child). A site where children keep carrying what
  neither parent has, without the depth of the SV, is a genotyping
  artifact of the children's genomes: on dataset_paper, the de novo
  children of such DEL sites had a median RD of 0.91, 74 % of them in wavy
  genomes, their parents 0.97. The depth condition keeps the true recurrent
  de novo: the 22q13.3 terminal deletion (3 unrelated children, RD 0.48-0.50)
  and a 74 kb deletion at 11q13.3 (3 children, RD 0.50-0.51) were flagged
  without it, and in a Phelan-McDermid cohort most probands carry a de novo
  SHANK3 deletion.

dataset_paper (665 trios), model v14b, PASS sites >= 1 kb: the DUP >= 1 kb
the v12b model did not have were transmitted 35 % of the time at 1-10 kb and
41 % at >= 10 kb, vs 46 % for the DEL and 44-45 % for the shared DUP; 27 %
of the new 1-10 kb DUP sites had a site rate < 0.2 (8-10 % of the DEL), and
their carrier children had both parents 0/0 twice as often as the DEL's.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pysam

from .. import __version__
from ..ped import Pedigree
from ..sexes import from_one_x, from_store, header_line, site_mode
from ..vcfout import span, spec_coords

logger = logging.getLogger(__name__)


def hwe_exact(het: int, hom_alt: int, hom_ref: int) -> float:
    """Wigginton exact Hardy-Weinberg p-value (SNP-HWE)."""
    n = het + hom_alt + hom_ref
    if n == 0:
        return 1.0
    rare = 2 * min(hom_alt, hom_ref) + het
    probs = [0.0] * (rare + 1)
    mid = rare * (2 * n - rare) // (2 * n)
    if (mid % 2) != (rare % 2):
        mid += 1
    probs[mid] = 1.0
    total = 1.0
    curr_het, curr_hom_r = mid, (rare - mid) // 2
    curr_hom_c = n - curr_het - curr_hom_r
    h, hr, hc = curr_het, curr_hom_r, curr_hom_c
    while h > 1:
        probs[h - 2] = probs[h] * h * (h - 1) / (4.0 * (hr + 1) * (hc + 1))
        total += probs[h - 2]
        h, hr, hc = h - 2, hr + 1, hc + 1
    h, hr, hc = curr_het, curr_hom_r, curr_hom_c
    while h <= rare - 2:
        probs[h + 2] = probs[h] * 4.0 * hr * hc / ((h + 2) * (h + 1))
        total += probs[h + 2]
        h, hr, hc = h + 2, hr - 1, hc - 1
    obs = probs[het] if het <= rare else 0.0
    p = sum(pr for pr in probs if pr <= obs * 1.0000001) / total
    return min(p, 1.0)


class _KnownSites:
    """Reference-cohort lookup: best reciprocal-overlap match of the same type."""

    def __init__(self, path: str | Path, min_ro: float = 0.5):
        # INFO and FILTER only: decoding thousands of samples per record made
        # each lookup cost seconds on a 2670-sample reference
        self.vcf = pysam.VariantFile(str(path), drop_samples=True)
        self.min_ro = min_ro
        self._contigs = set(self.vcf.header.contigs)
        self._spec = spec_coords(self.vcf.header)
        # undeclared INFO keys raise in pysam: a reference without AC/AN gives no priors
        self._has_count = {"AC", "AN"} <= set(self.vcf.header.info.keys())

    def lookup(self, contig: str, start: int, stop: int, svtype: str):
        if contig not in self._contigs:
            return None
        size = max(stop - start, 1)
        best, best_ro = None, 0.0
        try:
            it = self.vcf.fetch(contig, max(0, start - size), stop + size)
        except ValueError:
            return None
        for rec in it:
            if rec.info.get("SVTYPE") != svtype:
                continue
            r_start, r_end = span(rec, self._spec)
            ov = min(r_end, stop) - max(r_start, start)
            if ov <= 0:
                continue
            ro = ov / max(r_end - r_start, size)
            if ro >= self.min_ro and ro > best_ro:
                best, best_ro = rec, ro
        if best is None:
            return None
        af = best.info.get("AF", (0.0,))
        af = af[0] if isinstance(af, tuple) else af
        ns = int(best.info.get("NS", 0))
        ncar = int(best.info.get("NCARRIER", 0))
        ac = best.info.get("AC", (0,)) if self._has_count else 0
        return {
            "af": float(af),
            "ac": int(ac[0] if isinstance(ac, tuple) else ac),
            "an": int(best.info.get("AN", 0)) if self._has_count else 0,
            "carrier_frac": ncar / ns if ns else 0.0,
            # ';' separates INFO fields: joining on it would truncate REF_FILTER
            # to its first value and leak the others as undeclared INFO keys
            "filter": "|".join(best.filter.keys()) or "PASS",
        }


# set by run_cohort_filter before its pool forks: shared copy-on-write
_SHARED: dict = {}


CHRY_MIN_SIZE = 1000   # one bin of the depth tracks (fast_bin_size)


TRIO_DEFAULTS = {
    "trio_min_gq": 20, "trio_min_opp": 10, "low_transmission": 0.2,
    "denovo_excess_n": 3, "denovo_excess_frac": 0.5,
    "denovo_rd_del": 0.75, "denovo_rd_dup": 1.25,
    # FORMAT/FT=WeakSupport (weak_genotype): no discordant pair and a copy
    # ratio that barely moves; the trio tools read such a genotype as missing
    "weak_min_size": 1000, "weak_large_size": 10_000,
    "weak_del_rd": 0.75, "weak_del_rd_large": 0.62, "weak_dup_rd": 1.25,
    # a DUP site of 1-100 kb nominated mostly by junction-supported calls: a
    # carrier with no discordant pair is weak whatever its copy ratio (see
    # weak_genotype)
    "weak_dup_junction_frac": 0.5, "weak_dup_junction_max_size": 100_000,
    "weak_dup_junction_min_pe": 2,
    # UnverifiedJunction (svengers.genotype.clipverify): a DEL site < verify_max_size
    # whose carriers' clips, pooled, continue across the deletion in <= verify_max_frac
    # of cases (>= verify_min_clips clips over >= verify_min_carriers carriers measured);
    # verify_max_frac 0 turns it off. Not where the site's own breakpoints are uncertain
    # (the check places clips at the site's size, +-15 bp): breakpoint spread among its
    # calls > verify_max_spread, fewer than verify_min_precise of them precise, a
    # rescued site (RESCUE), or no clip verified at all. On dataset_paper such sites
    # were real (HG002 carrier rate over cohort carrier fraction 0.22, against 0.026 for
    # the sites still flagged); their clips agree on a deletion size of their own, a
    # median 63 bp off the site's at the sites HG002 carries
    "verify_max_frac": 0.05, "verify_max_size": 1000, "verify_min_clips": 10,
    "verify_min_carriers": 3, "verify_max_spread": 50, "verify_min_precise": 0.5,
    # ForcedOnly: every call that nominated the site (sites INFO FORCED_FRAC = 1) was
    # 0/0 by its genotype prior and non-reference only through filter's PASS forcing
    # (INFO/NONREF_GT). On dataset_paper (M3 run, 2,670 genomes) 22,434 of the 69,588
    # PASS DEL sites, where a carrier child violates Mendelian inheritance in 58 % of
    # trios (50 bp-1 kb; 25-55 % at sites nominated by calls with their own non-reference
    # genotype). Letting the Hardy-Weinberg posterior decide instead left the
    # UnverifiedJunction check too few carriers' clips: twice the PASS DEL sites
    "forced_only": True,
}


def weak_genotype(svtype: str, length: int, pe, rd, t: dict | None = None,
                  junc_frac: float | None = None):
    """True where a non-reference genotype has no support of its own: no
    discordant pair, and a copy ratio that does not show the SV type (DEL
    above weak_del_rd, weak_del_rd_large from weak_large_size; DUP below
    weak_dup_rd), from weak_min_size (below one depth bin the ratio says
    nothing). Vectorised over samples (pe, rd arrays; NaN rd is not weak).

    Calibrated on dataset_paper (665 trios, PASS sites, GQ >= 20): de novo
    genotypes of children are split-read-only calls on a copy ratio near 1
    (DEL 1-10 kb: PE 0, RD 0.74-0.78, GQ ~48; inherited ones PE ~10, RD 0.6,
    GQ 99), concentrated on some flowcells (three children of one flowcell
    carry 1,600-3,200 each). The rule removes 36-72 % of the de novo DEL
    1-10 kb (35 % in wave >= 0.20) for 2-8 % of the inherited genotypes, and
    halves the de novo DEL >= 10 kb for 4-6 %; DUP >= 1 kb de novo -49 to -80 %.

    At a DUP site of weak_min_size to weak_dup_junction_max_size whose member
    calls have junction evidence in at least weak_dup_junction_frac of cases
    (``junc_frac``, INFO/JUNC_FRAC), a non-reference genotype with fewer than
    weak_dup_junction_min_pe discordant pairs is weak whatever its copy ratio: a real tandem duplication
    shows everted pairs (91 % of the transmitted carriers with a call of their
    own at 1-10 kb do), while a coverage wave raises the ratio without them.
    When duplications of this size were kept PASS from both depth and junction
    evidence, their new cohort sites gave the children 1.7 (wave < 0.20) and
    13 (wave >= 0.20) de novo genotypes each at 1-10 kb, and 0.5 and 8.3 at
    10-100 kb; requiring a pair leaves 0.85, 2.9, 0.28 and 0.52, for 59-73 %
    of the transmitted carriers kept."""
    import numpy as np

    t = {**TRIO_DEFAULTS, **(t or {})}
    pe = np.asarray(pe)
    rd = np.asarray(rd, dtype=float)
    if length < t["weak_min_size"] or svtype not in ("DEL", "DUP"):
        return np.zeros(pe.shape, dtype=bool)
    if svtype == "DEL":
        thr = t["weak_del_rd_large"] if length >= t["weak_large_size"] else t["weak_del_rd"]
        off = rd > thr
    else:
        off = rd < t["weak_dup_rd"]
        if (junc_frac is not None and junc_frac >= t["weak_dup_junction_frac"]
                and length < t["weak_dup_junction_max_size"]):
            return pe < t["weak_dup_junction_min_pe"]
    return (pe == 0) & off & ~np.isnan(rd)


def _cohort_header(sites_vcf, samples, carrier_frac_max, cn_discordant_frac,
                   known_common_frac, trio: dict | None = None,
                   sexes: dict | None = None) -> pysam.VariantHeader:
    t = {**TRIO_DEFAULTS, **(trio or {})}
    with pysam.VariantFile(str(sites_vcf)) as sites:
        header = sites.header.copy()
    header.add_line(f"##source=svengers-cohort-{__version__}")
    for s in samples if sexes else ():
        header.add_line(header_line(s, sexes[s]))
    for line in (
        ("AC", "A", "Integer", "Alternate allele count"),
        ("AN", "1", "Integer", "Total genotyped alleles (one for a man on chrX/chrY outside the PARs)"),
        ("AF", "A", "Float", "Alternate allele frequency"),
        ("NS", "1", "Integer", "Samples with a genotype (no woman on chrY)"),
        ("NCARRIER", "1", "Integer", "Samples carrying the variant after re-genotyping"),
        ("GTR_DISC", "1", "Float",
         "Absolute discordance between nominating-sample count and re-genotyped carriers "
         "(only the 'fewer carriers than nominations' direction is flagged)"),
        ("HWE_P", "1", "Float", "Founder Hardy-Weinberg exact p-value"),
        ("EM_AF", "1", "Float",
         "Alt-allele frequency the per-site genotype priors used (EM over the genotype "
         "likelihoods of every sample; GT/GQ are posteriors at Hardy-Weinberg priors)"),
        ("PRIOR_AF", "1", "Float",
         "Alt-allele frequency of the genotype priors, from the matching --known-sites site "
         "((AC + 1/2) / (AN + 1); runs too small for EM_AF; GT/GQ are posteriors at "
         "Hardy-Weinberg priors)"),
        ("CARRIER_FRAC", "1", "Float", "Fraction of genotyped samples carrying the variant"),
        ("CN_DISC", "1", "Float",
         "Fraction of carriers whose copy number contradicts SVTYPE (DUP with CN<=1, DEL with CN>=3)"),
        ("REF_AF", "1", "Float", "Allele frequency of the matching site in the reference cohort (--known-sites)"),
        ("REF_CARRIER_FRAC", "1", "Float", "Carrier fraction of the matching site in the reference cohort"),
        ("REF_FILTER", "1", "String", "FILTER of the matching site in the reference cohort, '|'-separated"),
        ("REF_ARTIFACT", "0", "Flag", "CohortArtifact taken from the matching reference site (common site, --known-sites)"),
        ("TR_OPP", "1", "Integer",
         f"Trios (GQ >= {t['trio_min_gq']}) with one heterozygous parent and the other 0/0 (autosomes)"),
        ("TR_RATE", "1", "Float", "Fraction of the TR_OPP trios whose child carries the variant"),
        ("DN_TRIO", "1", "Integer",
         f"Carrier children (trio GQ >= {t['trio_min_gq']}) whose parents are both 0/0 (autosomes)"),
        ("DN_FRAC", "1", "Float", "DN_TRIO over the carrier children of the trios"),
        ("JUNC_VCLIPS", "1", "Integer",
         f"DEL < {t['verify_max_size']} bp: split reads of the carriers whose clips were checked "
         "against the reference across the deletion"),
        ("JUNC_VERIFIED", "1", "Float",
         "Fraction of the JUNC_VCLIPS clips continuing on the reference across the deletion"),
        ("JUNC_VCARRIERS", "1", "Integer", "Carriers with at least one verified clip"),
        ("DN_NODEPTH", "1", "Integer",
         f"DN_TRIO children whose RD does not support the SV type (DEL RD > {t['denovo_rd_del']:g}, "
         f"DUP RD < {t['denovo_rd_dup']:g})"),
    ):
        if line[0] not in header.info:
            header.info.add(*line)
    for name, desc in (
        ("CohortArtifact", "High-frequency or genotype-discordant recurrent locus"),
        ("HighCarrierFrac",
         f"Carried by >= {carrier_frac_max:g} of the genotyped samples (reference/mappability artifact)"),
        ("CNDiscordant",
         f"Copy number of >= {cn_discordant_frac:g} of the carriers contradicts the SV type"),
        ("CommonRef",
         f"Matching site carried by >= {known_common_frac:g} of the reference cohort (--known-sites)"),
        ("ChrYNoDepth",
         "chrY outside the PARs: shorter than one depth bin, or the copy number of fewer "
         "than half of the carriers supports the SV type (junction-only call in the Y repeats)"),
        ("LowTransmission",
         f"Transmitted to < {t['low_transmission']:g} of the children of a heterozygous x 0/0 "
         f"couple, over >= {t['trio_min_opp']} such trios (TR_OPP, TR_RATE)"),
        ("UnverifiedJunction",
         f"DEL < {t['verify_max_size']} bp whose carriers' clips continue across the deletion in "
         f"<= {t['verify_max_frac']:g} of cases (JUNC_VERIFIED; >= {t['verify_min_clips']} clips "
         f"over >= {t['verify_min_carriers']} carriers; not where no clip verified, nor at sites "
         f"with breakpoint SPREAD > {t['verify_max_spread']}, PRECISE_FRAC < "
         f"{t['verify_min_precise']:g} or RESCUE)"),
        ("ForcedOnly",
         "Every call that nominated the site was non-reference only through filter's PASS "
         "forcing (FORCED_FRAC = 1: 0/0 by the genotype prior alone, INFO/NONREF_GT)"),
        ("DeNovoExcess",
         f">= {t['denovo_excess_n']} carrier children with both parents 0/0 and no depth support, >= "
         f"{t['denovo_excess_frac']:g} of the carrier children (DN_NODEPTH)"),
    ):
        if name not in header.filters:
            header.filters.add(name, None, None, desc)
    for line in (
        ("GT", "1", "String", "Genotype"),
        ("GQ", "1", "Integer", "Genotype quality"),
        ("RQ", "1", "Integer", "Reference quality: phred of the event being present, from the likelihood "
         "alone (flat genotype prior); the de novo check reads a parent's 0/0 at min(GQ, RQ). "
         "Insertions: at a carrier, phred of 0/0 (the carrier status's quality, read by the trio checks)"),
        ("CN", "1", "Integer", "Integer copy number"),
        ("RD", "1", "Float", "Mean copy ratio"),
        ("PE", "1", "Integer", "Discordant pairs"),
        ("SR", "1", "Integer", "Split reads"),
        ("FT", "1", "String",
         f"WeakSupport: non-reference genotype >= {t['weak_min_size']} bp with no discordant "
         f"pair and a copy ratio that does not show the SV type (DEL RD > {t['weak_del_rd']:g}, "
         f"> {t['weak_del_rd_large']:g} from {t['weak_large_size']} bp; DUP RD < "
         f"{t['weak_dup_rd']:g}; at a DUP site < {t['weak_dup_junction_max_size']} bp with "
         f"JUNC_FRAC >= {t['weak_dup_junction_frac']:g}: fewer than "
         f"{t['weak_dup_junction_min_pe']} discordant pairs, any copy ratio); read as missing by "
         f"the trio tools"),
    ):
        if line[0] not in header.formats:
            header.formats.add(*line)
    for s in samples:
        header.add_sample(s)
    return header


_COUNT_KEYS = ("sites", "artifact", "ref_artifact", "high_carrier", "cn_discordant",
               "common_ref", "chry_no_depth", "low_transmission", "denovo_excess",
               "unverified", "forced_only", "ref_priors", "pass")
# FORMAT text is rendered this many records at a time (a bounded buffer)
_RENDER_ROWS = 64
# genotype arrays per block and worker: ~13 bytes a sample and site with
# the FORMAT buffers
BLOCK_BYTES = 96_000_000


def block_rows(n_samples: int, n_sites: int, jobs: int) -> int:
    """Sites per block: ~BLOCK_BYTES of arrays, and at least 4 blocks per
    worker for an even load."""
    rows = max(64, min(50_000, BLOCK_BYTES // max(1, 13 * n_samples)))
    if jobs > 1:
        rows = min(rows, -(-n_sites // (4 * jobs)))
    return max(1, rows)


def _block_columns(tables: list, i0: int, i1: int) -> dict:
    """Rows [i0, i1) of every sample's table as (sites x samples) arrays."""
    import numpy as np

    from .gtable import ALL_COLUMNS

    names = ("nalt", "gq", "cn", "rd", "pe", "sr", "rq", "flags", "pl0", "pl1", "pl2", "srv")
    out = {k: np.empty((i1 - i0, len(tables)), dtype=ALL_COLUMNS[k][0]) for k in names}
    for k, t in enumerate(tables):
        for name, col in t.block(names, i0, i1).items():
            out[name][:, k] = col
    return out


def _site_records(sites, offset: int | None, i0: int, n: int):
    """The ``n`` records of the sites VCF from record ``i0`` on, seeking to
    its virtual offset when there is one."""
    if offset is not None:
        sites.seek(offset)
        it = iter(sites)
    else:
        it = iter(sites)
        for _ in range(i0):
            next(it)
    for _ in range(n):
        yield next(it)


def _write_chunk(task: tuple[int, int, str]) -> dict[str, int]:
    """Sites [i0, i1) of the sites VCF as cohort records, to ``part`` (BGZF
    or plain text, no header); returns the FILTER counts.

    The genotype rows of the block are read from the tables in place (the
    parent holds no samples x sites array). The site columns (CHROM to
    INFO) are written by pysam from a header without samples, the sample
    columns by fmtcols for the whole block: the same text as setting each
    sample's FORMAT fields on a pysam record, which cost ~6 ms a record at
    2,670 samples."""
    import numpy as np
    from pysam.libcbgzf import BGZFile

    from .fmtcols import FT_MISSING, FT_PASS, FT_WEAK, BlockFormatter
    from .gtable import FLAG_OWN
    from .hwe import site_em, site_fixed

    i0, i1, part = task
    sh = _SHARED
    samples, is_founder = sh["samples"], sh["is_founder"]
    px, py = sh["px"], sh["py"]       # chrX / chrY copies of each sample (svengers.sexes)
    pcop, ppar = sh["pcop"], sh["ppar"]  # copies in the PARs of chrX, ploidy of their genotypes
    one_x = px == 1
    two = np.full(len(samples), 2, dtype=np.int8)
    gtp = np.full((i1 - i0, len(samples)), 2, dtype=np.int8)   # ploidy of each written GT
    artifact_af = sh["artifact_af"]
    artifact_gtr_discordance = sh["artifact_gtr_discordance"]
    carrier_frac_max = sh["carrier_frac_max"]
    cn_discordant_frac = sh["cn_discordant_frac"]
    known_common_frac = sh["known_common_frac"]
    known_artifacts = sh.get("known_artifacts", True)
    trio = {**TRIO_DEFAULTS, **sh.get("trio", {})}
    tc, tf, tm = sh.get("trio_idx", (np.zeros(0, int),) * 3)
    header = _cohort_header(   # no samples: CHROM..INFO only
        sh["sites_vcf"], [], carrier_frac_max, cn_discordant_frac,
        known_common_frac, trio,
    )
    known = _KnownSites(sh["known_sites"]) if sh["known_sites"] else None
    # per-site priors need a cohort to estimate f from: in a family run the EM
    # follows its few genomes (one carrier in a trio is f = 1/3), so f is the
    # reference cohort's where --known-sites has the site
    hwe_priors = sh.get("hwe_priors", True) and len(samples) >= sh.get("hwe_min_samples", 50)
    ref_priors = sh.get("hwe_priors", True) and not hwe_priors and known is not None
    counts = dict.fromkeys(_COUNT_KEYS, 0)
    n_rec = i1 - i0
    blk = _block_columns(sh["tables"], i0, i1)
    b_nalt, b_cn, b_gq, b_rd, b_pe = blk["nalt"], blk["cn"], blk["gq"], blk["rd"], blk["pe"]
    ft = np.full(b_nalt.shape, FT_MISSING, dtype=np.int8)
    has_ft = np.zeros(n_rec, dtype=bool)
    site_text: list[str] = []
    offsets = sh.get("offsets")
    with pysam.VariantFile(str(sh["sites_vcf"])) as sites:
        spec = spec_coords(sites.header)
        has_junc_frac = "JUNC_FRAC" in sites.header.info   # sites merged before v2.2: absent
        site_keys = {k for k in ("SPREAD", "PRECISE_FRAC", "RESCUE", "FORCED_FRAC") if k in sites.header.info}
        offset = int(offsets[i0]) if offsets is not None and n_rec else None
        for j, rec in enumerate(_site_records(sites, offset, i0, n_rec)):
            counts["sites"] += 1
            start, end = span(rec, spec)
            new = header.new_record(
                contig=rec.contig, start=rec.start, stop=rec.stop,
                alleles=rec.alleles, id=rec.id,
            )
            for k, v in rec.info.items():
                new.info[k] = v

            svtype = rec.info.get("SVTYPE", "")
            mode = site_mode(rec.contig, start, end)
            sex_contig = mode != "auto"
            # copies: what the sample carries here (the written GT, haploid at one);
            # model: the ploidy its genotype was called at (tables before 3.0: the
            # chrX ploidy in the PARs too); chrY's PARs are masked in GRCh38
            if mode == "auto":
                copies = model = two
            elif mode == "par" and rec.contig in ("chrX", "X"):
                copies, model = pcop, ppar
            elif mode == "par":
                copies, model = two, py
            else:
                copies = model = px if mode == "x" else py
            alleles = np.minimum(copies, 2)    # of the written GT: AN, AC
            gtp[j] = copies
            b_nalt[j][copies == 0] = -1     # a woman on chrY: no genotype
            hit = known.lookup(rec.contig, start, end, svtype) if known is not None else None
            if ref_priors and hit is not None and hit["an"] > 0:
                # Hardy-Weinberg priors at the reference cohort's frequency,
                # estimated as site_em does: never 0 or 1
                prior_af = (hit["ac"] + 0.5) / (hit["an"] + 1.0)
                pl = np.stack([blk["pl0"][j], blk["pl1"][j], blk["pl2"][j]], axis=1)
                fx = site_fixed(pl, b_nalt[j], model == 1,
                                (blk["flags"][j] & FLAG_OWN).astype(bool), prior_af)
                if fx is not None:
                    b_nalt[j], b_gq[j] = fx
                    new.info["PRIOR_AF"] = round(prior_af, 6)
                    counts["ref_priors"] += 1
            if hwe_priors:
                # per-site priors: Hardy-Weinberg at the site's EM allele frequency
                pl = np.stack([blk["pl0"][j], blk["pl1"][j], blk["pl2"][j]], axis=1)
                em = site_em(pl, b_nalt[j], model == 1,
                             (blk["flags"][j] & FLAG_OWN).astype(bool))
                if em is not None:
                    b_nalt[j], b_gq[j], em_af = em
                    new.info["EM_AF"] = round(em_af, 6)
            col_nalt = b_nalt[j]
            col_cn = b_cn[j]
            col_gq = b_gq[j]
            col_rd = b_rd[j]
            called = col_nalt >= 0
            col_pe = b_pe[j]
            weak = (col_nalt > 0) & weak_genotype(svtype, end - start, col_pe, col_rd, trio,
                                                  junc_frac=rec.info.get("JUNC_FRAC") if has_junc_frac else None)
            # FT on every sample of a record that has one (a string FORMAT left
            # unset next to set ones reads back as padding bytes)
            if weak.any():
                has_ft[j] = True
                ft[j] = np.where(weak, FT_WEAK, np.where(called, FT_PASS, FT_MISSING))

            ns = int(called.sum())
            an = int(alleles[called].sum())
            ac = int(np.minimum(col_nalt, alleles)[called].sum())   # a man's 1/1 is one allele
            ncar = int((col_nalt > 0).sum())
            f = is_founder & called
            if sex_contig:
                f &= (model == 2) & (copies == 2)   # genotyped with two copies
            het = int((col_nalt[f] == 1).sum())
            hom_alt = int((col_nalt[f] == 2).sum())
            hom_ref = int((col_nalt[f] == 0).sum())

            new.info["AC"] = (ac,)
            new.info["AN"] = an
            new.info["AF"] = (round(ac / an, 6) if an else 0.0,)
            new.info["NS"] = ns
            new.info["NCARRIER"] = ncar
            nominators = int(rec.info.get("NSAMPLES", 0))
            disc = (
                abs(nominators - ncar) / max(nominators, 1) if nominators else 0.0
            )
            # Directional: only "re-genotyping reproduces FEWER carriers
            # than the callers nominated" is suspicious. The other
            # direction is re-genotyping being more sensitive than
            # per-sample calling, which is the whole point of genotyping
            # from the stores — on the PMS cohort it filtered the causal
            # SHANK3 deletion (6 nominators, 64 carriers) and 36328 sites
            # in that direction vs 425 in the other. The artifact case it
            # used to cover ("the genotyper calls everyone") is now
            # HighCarrierFrac's job.
            disc_down = (nominators - ncar) / nominators if nominators else 0.0
            new.info["GTR_DISC"] = round(disc, 4)
            hwe_p = 1.0 if rec.contig in ("chrY", "Y") else hwe_exact(het, hom_alt, hom_ref)
            new.info["HWE_P"] = round(hwe_p, 6)

            af = ac / an if an else 0.0
            tags = []
            if (af > artifact_af and hwe_p < 1e-6) or (
                nominators >= 3 and disc_down > artifact_gtr_discordance
            ):
                tags.append("CohortArtifact")

            carrier_frac = ncar / ns if ns else 0.0
            new.info["CARRIER_FRAC"] = round(carrier_frac, 4)
            fracs = [carrier_frac] if ns >= 4 else []
            if sex_contig:   # each sex on its own
                fracs = []
                for grp in (one_x, ~one_x):
                    n_grp = int((called & grp).sum())
                    if n_grp >= 4:
                        fracs.append(int(((col_nalt > 0) & grp).sum()) / n_grp)
            if fracs and max(fracs) >= carrier_frac_max:
                tags.append("HighCarrierFrac")

            sel = (col_nalt > 0) & (col_cn >= 0)
            carrier_cn, carrier_pl = col_cn[sel], model[sel]
            if len(carrier_cn) >= 2:
                contra = (
                    (carrier_cn < carrier_pl) if svtype == "DUP" else (carrier_cn > carrier_pl)
                )
                cn_disc = float(contra.mean())
                new.info["CN_DISC"] = round(cn_disc, 4)
                if cn_disc >= cn_discordant_frac:
                    tags.append("CNDiscordant")
            if len(carrier_cn) and site_mode(rec.contig, start, end) == "y":
                support = (
                    (carrier_cn > carrier_pl) if svtype == "DUP" else (carrier_cn < carrier_pl)
                )
                # below one depth bin the carrier CN comes from the junctions
                if support.mean() < 0.5 or end - start < CHRY_MIN_SIZE:
                    tags.append("ChrYNoDepth")

            if hit is not None:
                new.info["REF_AF"] = round(hit["af"], 6)
                new.info["REF_CARRIER_FRAC"] = round(hit["carrier_frac"], 4)
                new.info["REF_FILTER"] = hit["filter"]
                if hit["carrier_frac"] >= known_common_frac:
                    tags.append("CommonRef")
                if (known_artifacts and af > artifact_af and "CohortArtifact" not in tags
                        and "CohortArtifact" in hit["filter"].split("|")):
                    tags.append("CohortArtifact")
                    new.info["REF_ARTIFACT"] = True
                    counts["ref_artifact"] += 1

            if len(tc) and not sex_contig:
                gc, gf, gm = col_nalt[tc], col_nalt[tf], col_nalt[tm]
                # insertions: the carrier status's quality (RQ), their GQ also
                # weighs 0/1 against 1/1, which their reads barely separate
                q = blk["rq"][j] if svtype == "INS" else col_gq
                ok = ((gc >= 0) & (gf >= 0) & (gm >= 0)
                      & (np.minimum(np.minimum(q[tc], q[tf]), q[tm])
                         >= trio["trio_min_gq"]))
                opp = ok & (((gf == 1) & (gm == 0)) | ((gf == 0) & (gm == 1)))
                n_opp, n_tr = int(opp.sum()), int((opp & (gc > 0)).sum())
                car = ok & (gc > 0)
                dn = car & (gf == 0) & (gm == 0)
                n_car, n_dn = int(car.sum()), int(dn.sum())
                rd_c = col_rd[tc]   # NaN: no depth, no support
                depth = (rd_c <= trio["denovo_rd_del"]) if svtype == "DEL" else (
                    rd_c >= trio["denovo_rd_dup"])
                n_nodepth = int((dn & ~depth).sum())
                new.info["TR_OPP"] = n_opp
                new.info["DN_TRIO"] = n_dn
                new.info["DN_NODEPTH"] = n_nodepth
                if n_opp:
                    new.info["TR_RATE"] = round(n_tr / n_opp, 4)
                    if (n_opp >= trio["trio_min_opp"]
                            and n_tr / n_opp < trio["low_transmission"]):
                        tags.append("LowTransmission")
                if n_car:
                    new.info["DN_FRAC"] = round(n_dn / n_car, 4)
                    if (n_nodepth >= trio["denovo_excess_n"]
                            and n_nodepth / n_car >= trio["denovo_excess_frac"]):
                        tags.append("DeNovoExcess")

            if svtype == "DEL" and end - start < trio["verify_max_size"]:
                car_srv = blk["srv"][j][col_nalt > 0]
                measured = car_srv != 65535
                n_meas = int(measured.sum())
                if n_meas:
                    clips = int(blk["sr"][j][col_nalt > 0][measured].astype(np.int64).sum())
                    verified = int(car_srv[measured].astype(np.int64).sum())
                    new.info["JUNC_VCLIPS"] = clips
                    new.info["JUNC_VCARRIERS"] = int((car_srv[measured] > 0).sum())
                    if clips:
                        new.info["JUNC_VERIFIED"] = round(verified / clips, 4)
                    uncertain = (
                        verified == 0
                        or ("SPREAD" in site_keys
                            and int(rec.info.get("SPREAD", 0)) > trio["verify_max_spread"])
                        or ("PRECISE_FRAC" in site_keys
                            and float(rec.info.get("PRECISE_FRAC", 1.0)) < trio["verify_min_precise"])
                        or ("RESCUE" in site_keys and rec.info.get("RESCUE")))
                    if (trio["verify_max_frac"] > 0 and not uncertain
                            and n_meas >= trio["verify_min_carriers"]
                            and clips >= trio["verify_min_clips"]
                            and verified <= trio["verify_max_frac"] * clips):
                        tags.append("UnverifiedJunction")

            if (trio["forced_only"] and "FORCED_FRAC" in site_keys
                    and float(rec.info.get("FORCED_FRAC", 0.0)) >= 1.0):
                tags.append("ForcedOnly")

            for tag in tags or ["PASS"]:
                new.filter.add(tag)
            counts["forced_only"] += "ForcedOnly" in tags
            counts["artifact"] += "CohortArtifact" in tags
            counts["unverified"] += "UnverifiedJunction" in tags
            counts["high_carrier"] += "HighCarrierFrac" in tags
            counts["cn_discordant"] += "CNDiscordant" in tags
            counts["common_ref"] += "CommonRef" in tags
            counts["chry_no_depth"] += "ChrYNoDepth" in tags
            counts["low_transmission"] += "LowTransmission" in tags
            counts["denovo_excess"] += "DeNovoExcess" in tags
            counts["pass"] += not tags
            # CHROM..INFO as VariantFile.write would emit them
            site_text.append(str(new).rstrip("\n"))
    if known is not None:
        known.vcf.close()

    fmt = BlockFormatter(b_nalt, b_gq, b_cn, b_rd, b_pe, blk["sr"], blk["rq"], ft, has_ft, gtp)
    fo = BGZFile(part, "wb") if part.endswith(".gz") else open(part, "wb")
    with fo:
        for r0 in range(0, n_rec, _RENDER_ROWS):
            r1 = min(r0 + _RENDER_ROWS, n_rec)
            data, ends = fmt.samples(r0, r1)
            mv = memoryview(data)
            out = bytearray()
            prev = 0
            for j in range(r0, r1):
                end = int(ends[j - r0])
                out += site_text[j].encode()
                out += b"\t"
                out += fmt.keys(j).encode()
                out += mv[prev:end]
                out += b"\n"
                prev = end
            fo.write(bytes(out))
    return counts


def _convert_one(task: tuple[str, str]) -> str:
    from .gtable import tsv_to_table

    src, dst = task
    return tsv_to_table(src, dst, _SHARED["site_idx"], _SHARED["n_sites"],
                        _SHARED["sites_digest"])


def _sample_sexes(samples: list[str], tables: list, x_sites, pedigree, jobs: int) -> dict:
    """chrX / chrY copies of each sample (svengers.sexes): its table's store ploidy;
    for a table without one (text tables, tables before 2.x), the copy number of its
    reference genotypes on chrX outside the PARs (:func:`_hemizygous_one`), else the
    pedigree sex."""
    from ..parallel import pmap

    sex_of = pedigree.sex_of if pedigree else (lambda _s: 0)
    out = {}
    for s, t in zip(samples, tables, strict=True):
        p = from_store(t.ploidy_x, t.ploidy_y, sex_of(s))
        if p is not None:
            out[s] = p
    need = [k for k, s in enumerate(samples) if s not in out]
    if need:
        _SHARED.update(tables=tables, x_sites=x_sites)
        one = list(pmap(_hemizygous_one, need, jobs)) if len(x_sites) else [None] * len(need)
        for k, v in zip(need, one, strict=True):
            s = samples[k]
            out[s] = (from_one_x(v, "genotypes", sex_of(s)) if v is not None
                      else from_one_x(sex_of(s) == 1, "pedigree", sex_of(s)))
    n_store = len(samples) - len(need)
    bad = sorted(s for s, p in out.items() if p.mismatch)
    logger.info("cohort-filter: %d samples with one chrX, %d with a chrY (%d from the stores, "
                "%d from their genotypes or pedigree)", sum(p.one_x for p in out.values()),
                sum(p.has_y for p in out.values()), n_store, len(need))
    if bad:
        logger.warning("cohort-filter: %d samples whose pedigree sex the chrY contradicts (Mismatch=1 "
                       "in the header): %s%s", len(bad), ", ".join(bad[:10]), " ..." if len(bad) > 10 else "")
    return out


def _hemizygous_one(k: int) -> bool | None:
    """One chrX copy: the median copy number of the sample's 0/0 genotypes on chrX
    outside the PARs below 1.5; None under 10 such genotypes (too few to tell)."""
    import numpy as np

    rows = _SHARED["tables"][k].take(("cn", "nalt"), _SHARED["x_sites"])
    cn = rows["cn"]
    ref = cn[(rows["nalt"] == 0) & (cn >= 0)]
    return float(np.median(ref)) < 1.5 if len(ref) >= 10 else None


def run_cohort_filter(
    sites_vcf: str | Path,
    genotype_tsvs: list[str | Path],
    out_vcf: str | Path,
    pedigree: Pedigree | None = None,
    artifact_af: float = 0.02,
    artifact_gtr_discordance: float = 0.5,
    carrier_frac_max: float = 0.85,
    cn_discordant_frac: float = 0.5,
    known_sites: str | Path | None = None,
    known_common_frac: float = 0.5,
    known_artifacts: bool = True,
    trio: dict | None = None,
    jobs: int = 1,
    mmap: bool = False,
    hwe_priors: bool = True,
    hwe_min_samples: int = 50,
) -> dict[str, int]:
    """Assemble the per-sample genotype tables (``genotype_tsvs``: binary
    ``.gt.npz`` tables, or text tables of earlier runs, converted to binary
    in a temporary directory first) into the cohort VCF.

    The tables are never loaded whole: the sites are cut into
    blocks of ``block_rows`` sites, each worker reads rows [i0, i1) of
    every table and writes its block's records, and the blocks are joined
    in site order, so the records are identical whatever ``jobs``. ``trio``
    overrides ``TRIO_DEFAULTS`` (LowTransmission / DeNovoExcess
    thresholds); the trio flags need a ``pedigree``. ``mmap``: read the
    tables through memory maps instead of positioned reads (gtable).
    ``hwe_priors``: GT/GQ re-weighed with per-site Hardy-Weinberg priors at
    the site's EM allele frequency (svengers.cohort.hwe; tables with genotype
    likelihoods only) when the run has at least ``hwe_min_samples`` samples
    (in a family run the estimate follows its few genomes: in the golden trio
    it turned the father's and the mother's correct genotypes wrong). A
    smaller run takes the frequency of the matching ``known_sites`` site
    instead (INFO PRIOR_AF). Off, at a site the reference lacks, or in a
    small run without ``known_sites``: the per-sample genotypes as they are."""
    import shutil
    import tempfile

    import numpy as np

    from ..parallel import concat_bgzf, concat_text, pmap
    from .fmtcols import warm_up
    from .gtable import SiteList, allow_open_files, is_binary, open_table

    paths = [str(p) for p in genotype_tsvs]
    text = [p for p in paths if not is_binary(p)]
    # site order defines the row index; a seek point for every record
    sites = SiteList(sites_vcf, ids=bool(text), stride=1)
    n_sites = sites.n
    out_path = str(out_vcf)
    gz = out_path.endswith(".gz")
    mode = "wz" if gz else "w"
    tmp = tempfile.mkdtemp(prefix=".cohort_parts_", dir=Path(out_path).parent)
    _SHARED.clear()
    tables: dict = {}
    table_path: dict = {}
    try:
        # text tables of earlier runs: binary copies in the temporary directory
        converted: dict[str, tuple[str, str]] = {}
        if text:
            _SHARED.update(site_idx={sid: i for i, sid in enumerate(sites.ids)},
                           n_sites=n_sites, sites_digest=sites.digest)
            sites.ids = []
            todo = [(p, f"{tmp}/table{k:06d}.gt.npz") for k, p in enumerate(text)]
            for (src, dst), sample in zip(todo, pmap(_convert_one, todo, jobs), strict=True):
                converted[src] = (dst, sample)
            _SHARED.clear()
        # a map or a held descriptor per table, in every worker
        held = allow_open_files(len(paths) + 256)
        if not held:
            logger.warning("cohort-filter: open-file limit below %d tables: each read opens "
                           "its table%s", len(paths), " (no memory map)" if mmap else "")
        mapped, keep_fd = mmap and held, held
        for path in paths:
            if path in converted:
                dst, sample = converted[path]
                if not sample:
                    logger.warning("Empty genotype table: %s", path)
                    continue
                t = open_table(dst, mapped=mapped, keep_fd=keep_fd)
            else:
                t = open_table(path, mapped=mapped, keep_fd=keep_fd)
                t.check(sites)
                # the text table had no row (with no site, no table has one)
                if t.n_genotyped == 0 and n_sites:
                    logger.warning("Empty genotype table: %s", path)
                    continue
            if t.sample in tables:   # the second would silently replace the first
                raise ValueError(f"two genotype tables of sample {t.sample}: "
                                 f"{table_path[t.sample]} and {path}")
            tables[t.sample] = t
            table_path[t.sample] = path
        samples = sorted(tables)
        if not samples:
            raise ValueError("No genotype tables to assemble")
        logger.info(
            "cohort-filter: %d samples x %d sites (%.1f GB of tables, read in place)",
            len(samples), n_sites, len(samples) * n_sites * 21 / 1e9,
        )
        founders = (
            {ind.sample_id for ind in pedigree.founders()} if pedigree else set(samples)
        )
        ordered = [tables[s] for s in samples]
        sexes = _sample_sexes(samples, ordered, sites.x_sites, pedigree, jobs)
        px = np.array([sexes[s].x for s in samples], dtype=np.int8)
        py = np.array([sexes[s].y for s in samples], dtype=np.int8)
        pcop = np.array([sexes[s].at("par") for s in samples], dtype=np.int8)
        ppar = np.array([t.ploidy_par if t.ploidy_par >= 0 else sexes[s].x
                         for s, t in zip(samples, ordered, strict=True)], dtype=np.int8)
        n_old = sum(t.ploidy_par < 0 for t in ordered)
        if n_old:
            logger.info("cohort-filter: %d tables genotyped the PARs of chrX at the chrX ploidy "
                        "(text tables, or written before 3.0)", n_old)
        pos = {s: k for k, s in enumerate(samples)}
        trios = [
            (pos[c.sample_id], pos[f.sample_id], pos[m.sample_id])
            for c, f, m in (pedigree.trios() if pedigree else [])
            if all(x.sample_id in pos for x in (c, f, m))
        ]
        trio_idx = tuple(np.array(col, dtype=np.int64) for col in zip(*trios, strict=True)) \
            if trios else (np.zeros(0, dtype=np.int64),) * 3
        logger.info("cohort-filter: %d complete trios (LowTransmission, DeNovoExcess)",
                    len(trios))
        _SHARED.update(
            tables=ordered, samples=samples, px=px, py=py, pcop=pcop, ppar=ppar,
            is_founder=np.array([s in founders for s in samples]),
            sites_vcf=str(sites_vcf),
            offsets=np.array(sites.offsets, dtype=np.int64) if sites.offsets else None,
            known_sites=str(known_sites) if known_sites else None,
            artifact_af=artifact_af,
            artifact_gtr_discordance=artifact_gtr_discordance,
            carrier_frac_max=carrier_frac_max,
            cn_discordant_frac=cn_discordant_frac,
            known_common_frac=known_common_frac,
            known_artifacts=known_artifacts,
            trio={**TRIO_DEFAULTS, **(trio or {})}, trio_idx=trio_idx,
            hwe_priors=hwe_priors, hwe_min_samples=hwe_min_samples,
        )
        warm_up()   # numba kernels compiled (or loaded) once, before the fork

        rows = block_rows(len(samples), n_sites, jobs)
        bounds = list(range(0, n_sites, rows)) + [n_sites] if n_sites else [0, 0]
        ext = ".vcf.gz" if gz else ".vcf"
        tasks = [
            (bounds[k], bounds[k + 1], f"{tmp}/part{k:06d}{ext}")
            for k in range(len(bounds) - 1)
        ]
        logger.info("cohort-filter: %d blocks of up to %d sites", len(tasks), rows)
        counts = dict.fromkeys(_COUNT_KEYS, 0)
        for c in pmap(_write_chunk, tasks, jobs):
            for k, v in c.items():
                counts[k] += v
        head = f"{tmp}/header{ext}"
        header = _cohort_header(
            sites_vcf, samples, carrier_frac_max, cn_discordant_frac,
            known_common_frac, trio, sexes,
        )
        with pysam.VariantFile(head, mode, header=header):
            pass
        parts = [head] + [t[2] for t in tasks]
        (concat_bgzf if gz else concat_text)(parts, out_path)
    finally:
        _SHARED.clear()
        for t in tables.values():
            t.close()
        shutil.rmtree(tmp, ignore_errors=True)
    if gz:
        pysam.tabix_index(out_path, preset="vcf", force=True)
    logger.info(
        "cohort-filter: %d sites, %d PASS, %d CohortArtifact (%d from the reference), "
        "%d HighCarrierFrac, %d CNDiscordant, %d CommonRef, %d ChrYNoDepth, "
        "%d LowTransmission, %d DeNovoExcess, %d UnverifiedJunction, %d ForcedOnly, %d samples, "
        "%d sites genotyped at reference-cohort priors",
        counts["sites"], counts["pass"], counts["artifact"], counts["ref_artifact"],
        counts["high_carrier"],
        counts["cn_discordant"], counts["common_ref"], counts["chry_no_depth"],
        counts["low_transmission"], counts["denovo_excess"], counts["unverified"],
        counts["forced_only"], len(samples), counts["ref_priors"],
    )
    return counts
