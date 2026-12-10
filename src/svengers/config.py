"""Configuration for SVengers.

All tunable parameters live in one frozen dataclass tree, overridable from a TOML
file (``svengers --config svengers.toml``) and/or CLI options. Defaults are chosen
for 30-40x Illumina PCR-free WGS on GRCh38.
"""

from __future__ import annotations

import bisect
import dataclasses
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

# the per-read loops of the CRAM scan (ExtractConfig.scan_engine)
SCAN_ENGINES = ("cython", "python")
# how ref/gap tells a pair whose mate carries a junction feature (ExtractConfig.ref_gap_mate_rule)
REF_GAP_MATE_RULES = ("span", "mc")


@dataclass(frozen=True)
class ExtractConfig:
    """Evidence extraction from the CRAM."""

    bin_size: int = 100              # self-contained depth bin size (bp)
    fast_bin_size: int = 1000        # bin size of precomputed depth bedgraphs
    min_mapq_depth: int = 1          # MAPQ threshold for the raw depth counter
    min_mapq_evidence: int = 10      # MAPQ threshold for PE/SR evidence
    min_clip_len: int = 15           # minimum soft-clip length to record
    min_clip_baseq: float = 10.0     # minimum mean base quality of the clip
    min_cigar_sv: int = 30           # CIGAR deletion (D) ops >= this are junction evidence
    cigar_merge_gap: int = 30        # D ops closer than this within one read are summed
    min_cigar_ins: int = 20          # CIGAR insertion (I) ops >= this are recorded (cig_ins/)
    # decode the CRAM aux tags for the mates' MAPQ (MQ -> pe/mate_mapq) and the
    # supplementary alignments of clipped reads (SA -> sa/): +20% CRAM decoding,
    # +10% scan time on a bwa-mem2 + samblaster CRAM; off, the store lacks both
    aux_evidence: bool = False
    # the per-read loop of the CRAM scan: "cython" (compiled, svengers.extract._cscan)
    # or "python" (the reference implementation, slower); same evidence bit for bit
    scan_engine: str = "cython"
    insert_bin_size: int = 100       # bin size of the local insert-size track
    insert_fit_pairs: int = 1_000_000  # proper pairs used to fit the insert-size model
    insert_fit_windows: int = 200   # ... sampled in this many windows spread over the genome
    # |insert - mu| > z*sigma => discordant: what the scan stores (deletion-like pairs on
    # |TLEN|); the caller and the cohort genotyper count deletion-like pairs from a stricter,
    # per-library bound (breakpoint.pe_del_min_z, pe_del_stray_per_gap)
    insert_z_discordant: float = 4.0
    max_discordant_insert: int = 10_000_000  # ignore pairs beyond this span (chromosome arms)
    baf_min_dp: int = 8              # minimum depth at a SNV site to use its BAF
    # reference-allele tracks (store schema 0.8, <contig>/ref/;
    # docs/design/store-0.8-reference-reads-and-depth.md). Both count reads at MAPQ >=
    # min_mapq_evidence that carry no recorded clip, CIGAR deletion or insertion, and
    # saturate at 255. ref/span: at every ref_span_stride bp, the reads whose aligned
    # block covers the ref_span_anchor bp on each side of the grid point
    ref_span_stride: int = 25
    ref_span_anchor: int = 20
    # ref/gap: at every ref_gap_stride bp, the concordant FR pairs (|TLEN - mu| <=
    # ref_gap_z sigma of the insert model), counted at the leftmost read, whose
    # unsequenced gap covers the grid point, without a junction feature on either mate.
    # The mate's: "span" (no read tags) its aligned span pos + TLEN - mate_pos is at most
    # the read length minus min_clip_len; "mc" (needs aux_evidence) its MC tag (CIGAR)
    # and MQ tag (MAPQ), the span rule without an MC tag
    ref_gap_stride: int = 100
    ref_gap_z: float = 3.0
    ref_gap_mate_rule: str = "span"

    def __post_init__(self) -> None:
        if self.scan_engine not in SCAN_ENGINES:
            raise ValueError(
                f"[extract] scan_engine must be one of {SCAN_ENGINES}, not {self.scan_engine!r}"
            )
        if self.ref_gap_mate_rule not in REF_GAP_MATE_RULES:
            raise ValueError(
                f"[extract] ref_gap_mate_rule must be one of {REF_GAP_MATE_RULES}, "
                f"not {self.ref_gap_mate_rule!r}"
            )
        if self.ref_gap_mate_rule == "mc" and not self.aux_evidence:
            raise ValueError(
                '[extract] ref_gap_mate_rule = "mc" reads the MC and MQ tags: it needs '
                "aux_evidence = true"
            )
        for name in ("ref_span_stride", "ref_gap_stride"):
            value = getattr(self, name)
            if not isinstance(value, int) or isinstance(value, bool) or value < 1:
                raise ValueError(f"[extract] {name} must be a positive integer, not {value!r}")
        if (not isinstance(self.ref_span_anchor, int) or isinstance(self.ref_span_anchor, bool)
                or self.ref_span_anchor < 0):
            raise ValueError(
                f"[extract] ref_span_anchor must be an integer >= 0, not {self.ref_span_anchor!r}"
            )
        if not isinstance(self.ref_gap_z, (int, float)) or not self.ref_gap_z >= 0:
            raise ValueError(f"[extract] ref_gap_z must be a number >= 0, not {self.ref_gap_z!r}")


@dataclass(frozen=True)
class SegmentConfig:
    """CN-state HMM segmentation."""

    max_cn: int = 5                  # states are CN 0..max_cn (last = ">=max_cn")
    transition: float = 1e-8         # per-bin probability of leaving the current CN state
    min_bins: int = 3                # minimum bins for a depth-only segment to be reported
    min_cn_posterior: float = 0.90   # posterior required for a depth-only (no junction) call
    max_masked_frac: float = 0.7     # segments with more masked bins than this are dropped
    dispersion_prior: float = 0.15   # initial NB overdispersion (refit per sample)
    baf_weight: float = 1.0          # weight of the BAF emission channel (0 disables)
    # bridging of a large segment broken by a short interruption: the Gaussian
    # depth emission has light tails, so one 1 kb bin at ratio ~1.3 inside a
    # het deletion (or the 2 kb CN0 of a common deletion on the other allele)
    # costs more under CN1 than two state switches and splits the event. Two
    # same-CN segments are joined when the interruption is at most
    # bridge_max_gap_bins long AND at most bridge_max_gap_frac of the shorter
    # side, and their mean ratios differ by at most bridge_max_ratio_diff.
    # The interrupting segments are kept as their own (nested) calls.
    # Panel-of-normals mode. "mask" (until v2.1): bins whose population MAD
    # exceeds 30 % of the median are masked; those are the bins of polymorphic
    # CNVs, so 44 % of the HG002 truth deletions of 1-10 kb lost >70 % of their
    # bins and the depth channel with them. "variance": the panel's centre and
    # spread are taken over the founders at the expected copy number of each
    # bin (PoN schema 0.2), only bins without a reference group are masked, and the
    # spread enters the depth likelihood (HMM and genotyper) as extra variance.
    pon_mode: str = "mask"
    pon_min_modal_frac: float = 0.2  # variance mode: mask bins whose reference group is smaller
    pon_min_consistent: float = 0.8  # ... or whose founders sit at integer copy numbers less often
    # variance mode: bins where GRCh38 carries the minor allele are read against the reference
    # (a deletion most people carry is reported, INFO/REFMINOR), not absorbed by the panel
    pon_refminor: bool = True
    # variance mode: only the founders' spread in excess of the contig's typical
    # spread (their own sampling noise, already in sigma0) enters the likelihood;
    # False adds the whole spread (more damping of coverage waves)
    pon_spread_excess: bool = True
    # mask mode with an SVD panel (`pon build --denoise-k`): fit the sample's
    # coefficients by Huber IRLS instead of plain least squares (both on the
    # sample's unmasked, non-zero bins, centred on the panel mean)
    pon_svd_robust: bool = False
    # coverage waves: components of the panel's wave basis (`pon wave`) fitted and
    # divided out before the panel's per-bin normalisation, in either mode. No
    # effect with a panel without a basis; 0 disables
    pon_wave_k: int = 10
    bridge_max_gap_bins: int = 3     # 0 disables bridging
    bridge_max_gap_frac: float = 0.05
    bridge_max_ratio_diff: float = 0.15


@dataclass(frozen=True)
class BreakpointConfig:
    """PE/SR clustering and junction resolution."""

    min_pe: int = 3                  # discordant pairs to seed a PE cluster
    # Deletion-like pairs counted by the caller and the cohort genotyper: those whose fragment
    # (start-to-start span + read length) exceeds a per-library bound, computed by `call` and
    # kept in the store (attribute pe_del_bound). The scan stores them from mu +
    # extract.insert_z_discordant sigma; the bound starts at mu + pe_del_min_z sigma and is
    # raised until the genome's tail pairs (fragments up to mu + 8 sigma, autosomes) leave
    # at most pe_del_stray_per_gap of them per PE cluster gap (mu + 3 sigma) on average.
    # Random strays of the insert distribution's tail falling within one gap make pair-only
    # deletions: HG002's library (sigma 168, a gap of 880 bp) holds 0.40 strays per gap at
    # 4 sigma and gained 870 false deletions there, the dataset_paper and Platinum libraries
    # (sigma 70-90) 0.05-0.10. 0: the bound is mu + pe_del_min_z sigma.
    pe_del_min_z: float = 4.0
    pe_del_stray_per_gap: float = 0.04
    min_sr: int = 2                  # clipped reads at the same position to seed an SR breakpoint
    min_cigar_support: int = 3       # reads sharing a CIGAR deletion to form a junction
    # everted-pair clusters with zero split-read/realignment support are ~99.8%
    # false (HG002: 37689 FP / 74 TP): junction-only DUPs require SR evidence
    dup_junction_requires_sr: bool = True
    # insert-size-shift detector (SurVIndel2-style) for sub-insert deletions
    insert_shift_z: float = 3.5      # per-bin z-score threshold on the local mean insert
    insert_shift_min_bins: int = 3   # consecutive shifted bins required
    insert_shift_min_pairs: int = 10 # spanning pairs required across the run
    sr_pos_tolerance: int = 5        # bp tolerance when piling up clip positions
    max_junction_size: int = 20_000_000   # ignore candidate junctions larger than this
    min_size: int = 50               # minimum SV size reported
    junction_only_max_size: int = 10_000  # junction without depth support kept below this size
    # hidden-split-read recovery (clip realignment)
    hidden_splits: bool = True
    resolve_window: int = 2_000      # realignment window around each clip pileup (bp)
    resolve_min_clip: int = 20       # clips shorter than this are unmappable
    resolve_min_identity: float = 0.85
    resolve_max_clips: int = 3       # longest clips realigned per pileup
    resolve_min_support: int = 2     # concordant realigned clips to call a junction
    # per-contig budget of fit alignments: wavy samples fragment the HMM and
    # flood the recovery with pileups (5x median runtime); healthy 40x genomes
    # stay far below this, pathological ones keep their strongest pileups
    resolve_max_alignments: int = 150_000


@dataclass(frozen=True)
class GenotypeConfig:
    """Unified genotype likelihood."""

    # 0/0 junction term of the genotype: mismap_rate x mean depth expected, NB
    # overdispersion mismap_overdispersion (2.8). The likelihoods written for the
    # cohort's per-site priors use junction_rate_ref below instead.
    mismap_rate: float = 0.005       # P(supporting read | no variant)
    mismap_overdispersion: float = 0.75
    # Expected junction support (PE + SR + CG) of a carrier, per unit of haploid
    # coverage, by event size class and genotype (3.0, design A0, decision D-A7).
    # Size classes are bounded by `junction_size_edges` (bp): < 150, 150-300,
    # 300-1k, 1-5k, >= 5k. Fitted on HG002: support counted from the store, as
    # the cohort genotyper counts it, at every GIAB v5.0q deletion inside the
    # benchmark regions (11,094, called or not, so carriers without a junction
    # read are included), 10 % trimmed means; the CRAM and the cohort fast path
    # agree within 0.01 (41x, 2026-12-02). A 0/1 carrier yields 0.44-0.69 reads
    # per unit below 1 kb and ~1.1 above; a 1/1 carrier 1.3-2.7 times as many.
    # Until 2.8 the model used 0.12 x dosage at every size (3-12x too low), so a
    # well-supported het was pushed to 1/1: on the junction term alone (flat
    # prior) 0/1 vs 1/1 accuracy was 0.37-0.43, now 0.57-0.77. A haploid carrier
    # (male chrX/chrY) uses the 0/1 rate. The 2.8 model is junction_size_edges =
    # [], junction_rate_het = [0.12], junction_rate_hom = [0.24],
    # junction_overdispersion = 0.75 (junction_overdispersion_ref as is).
    junction_size_edges: tuple[int, ...] = (150, 300, 1000, 5000)
    junction_rate_het: tuple[float, ...] = (0.48, 0.44, 0.69, 1.07, 1.09)
    junction_rate_hom: tuple[float, ...] = (0.64, 0.76, 1.36, 2.86, 2.67)
    # junction-read counts are overdispersed (mapping efficiency varies per
    # locus): negative-binomial variance = mu + alpha*mu^2, one alpha per size
    # class (or one number for all). Maximum likelihood on the same HG002 sites
    # (0/1 and 1/1 together, rates fixed as above): heavy tails below 150 bp and
    # above 5 kb (junctions in repeats). It also sets how much a carrier without
    # any junction read is allowed: P(0 | 0/1) ~ 0.3 at 120 bp and 40x, about
    # the share of HG002 carriers with none (6-17 % per class, more at small
    # sizes once the call itself is required), so a parent with no read at a
    # small site keeps a low RQ.
    junction_overdispersion: float | tuple[float, ...] = (2.77, 1.08, 0.77, 0.79, 4.64)
    # Junction support of a non-carrier at a site, per unit of haploid coverage
    # by size class, and its overdispersion (one alpha per class, or one
    # number): the 0/0 term of the genotype likelihoods the cohort genotyper
    # writes (PL, for cohort-filter's per-site Hardy-Weinberg priors, runs of >=
    # 50 genomes). Empty: the mismap term (2.8). Not for GT/GQ/RQ: under the
    # random-locus het prior (1e-4, 9.2 nats) a 500 bp het with 12 reads at 40x
    # leads by 4.4 nats only (14 reads: 5.8) and would come out 0/0. On HG002 at
    # real cohort sites every setting tried lies on one trade-off curve (carriers
    # found / PASS-site non-carriers called carrier: mismap term 7,001 / 482,
    # this background with het prior 0.1 6,198 / 170): the background does not
    # separate better, it makes the likelihoods honest, which the per-site EM
    # needs (with the mismap term non-carriers' stray reads lean carrier and the
    # frequency runs away).
    # Fitted 2026-12-03 on HG002 (41x) at the 35,144 dataset_paper PASS deletion
    # sites inside the GIAB benchmark regions with no HG002 event within 1 kb,
    # support counted as the cohort genotyper counts it, NB maximum likelihood
    # per class: 4+ reads at 8-19 % of them. 2.8's mismap_rate x depth expected
    # 0.01 per unit, 6-10x too few: on dataset_paper half of the non-carriers
    # with 2+ stray reads leaned carrier on their own likelihoods, and only the
    # 1e-4 het prior kept them 0/0 (trios and per-site priors, review C.2,
    # 2026-12-03). The 24,496 sites failing the cohort filters are another
    # population (0.22-0.49 per unit, 4+ reads at 23-75 %: clip clusters
    # everyone has) and are left out: fitted together, their tail made a
    # well-supported carrier look like noise. Counting only clips that stack
    # within a few bp was tried and rejected: it halves the background but also
    # a carrier's count (its clips scatter too: microhomology, repeats), does
    # not separate carriers better at PASS sites (AUC 0.81 vs 0.82 at 150-300
    # bp), and lost carriers when forced on HG002 (accuracy 0.49 -> 0.36).
    junction_rate_ref: tuple[float, ...] = (0.068, 0.085, 0.100, 0.067, 0.061)
    junction_overdispersion_ref: float | tuple[float, ...] = (0.58, 0.42, 0.36, 1.56, 1.79)
    # Reference-allele channel (store schema 0.8, design A1, 2.3): where the
    # store has ref/span and ref/gap and a breakpoint can be placed, a
    # beta-binomial on alt / (alt + ref), per channel (reads: SR + CG against
    # ref/span; pairs: PE against ref/gap, for events of at least
    # ref_pair_min_sigma insert sigmas and ref_pair_min_bp), tells 0/1 from 1/1;
    # the negative binomial above still decides carrier against non-carrier
    # (see below). The alt fraction of a
    # carrier with d of p copies is d rho / (d rho + p - d) for a deletion
    # (1 - eps2 when d = p) and d rho / (d rho + p) for a tandem duplication (its
    # reference junctions stay); ref_eps0_* at 0/0. rho (alt per ref efficiency),
    # kappa (concentration) and eps2 by size class of ref_size_edges.
    # Not where the event slides more than ref_max_slide bp along a tandem
    # repeat (svengers.genotype.refcounts): a read of the alt allele covering a
    # breakpoint without spanning the repeat matches the reference there. That
    # needs reference.fasta; without it the channel is off.
    # Fitted on HG002 (decision D-A7): reads and pairs counted from the
    # production-path store at the 10,732 autosomal GIAB v5.0q deletions of the
    # benchmark regions and 264 null sites, breakpoints refined to the genome's
    # pileup (61 % both, 20 % one), maximum likelihood per class, reads on the
    # sites sliding <= 20 bp (2026-12-02). 0/1 against 1/1 on the reads channel
    # alone: 0.72 / 0.81 / 0.92 / 0.95 / 0.94 per size class there, 0.48-0.57 on
    # the sites sliding further (hence the cut). A 1/1 carrier still keeps 29 %
    # (< 150 bp) and 18 % (150-300 bp) "reference" reads at its breakpoints, and
    # kappa stays low (1.8-5): real reads are far noisier than the simulation's
    # (kappa 40). Pairs: 0.88 (1-5 kb), 0.79 (>= 5 kb), useless below 1 kb (a
    # short deletion's alt pairs look concordant), hence ref_pair_min_bp.
    ref_channel: bool = True
    ref_size_edges: tuple[int, ...] = (150, 300, 1000, 5000)
    ref_max_slide: int = 20
    ref_rho_reads: tuple[float, ...] = (0.76, 0.66, 0.69, 0.51, 0.59)
    ref_kappa_reads: tuple[float, ...] = (1.8, 2.5, 3.6, 5.0, 3.4)
    ref_eps2_reads: tuple[float, ...] = (0.291, 0.177, 0.053, 0.048, 0.047)
    ref_rho_pairs: tuple[float, ...] = (0.77, 0.77, 0.77, 0.77, 0.58)
    ref_kappa_pairs: tuple[float, ...] = (4.7, 4.7, 4.7, 4.7, 1.8)
    ref_eps2_pairs: tuple[float, ...] = (0.019, 0.019, 0.019, 0.019, 0.042)
    # The beta-binomial separates 0/1 from 1/1 only: on the alt fraction alone a
    # carrier is too weakly told from a non-carrier (12 alt of 32 reads: 7.3 nats,
    # under the 9.2 of the het prior; on HG002 95 % of the true carriers came out
    # 0/0), so carrier against non-carrier stays with the negative binomial on
    # the alt count. ref_eps0_* and ref_kappa0 (0/0: the 264 null sites of the
    # fit, tight around a small alt fraction, kappa 14-58 for reads, no alt pair)
    # serve alt_fraction and the tests; the genotyper does not use the 0/0
    # beta-binomial yet.
    ref_eps0_reads: float = 0.02
    ref_eps0_pairs: float = 0.005
    ref_kappa0: float = 30.0
    ref_pair_min_sigma: float = 5.0
    ref_pair_min_bp: int = 1000
    # `genotype` counts the clips at a DEL site shorter than this that continue
    # across the deletion (svengers.genotype.clipverify; table column srv), for
    # cohort-filter's UnverifiedJunction. Needs reference.fasta; 0 turns it off.
    clip_verify_max_size: int = 1000
    baf_overdispersion: float = 50.0  # beta-binomial concentration for BAF terms
    het_prior: float = 1e-4          # prior P(0/1) at a random locus
    hom_prior: float = 1e-6          # prior P(1/1)
    min_gq_report: int = 0           # report all, filtering happens downstream
    # genotype on the BAF rewritten by `svengers baf` (no QUAL threshold)
    # instead of the store's original one (GHFC track, QUAL >= 30). Off: the
    # likelihood counts every het inside a deletion as a mismap, and in
    # paralogous loci the rewritten BAF has ~20 per kb, so a common deletion
    # genotyped 0/1 in 98 % of dataset_paper fell to 0/0 in half of them,
    # passed the cohort artifact filters, and made de novo calls (chr12:
    # 3,025 -> 3,653 with the rewritten BAF, 2,840 with the original one).
    rewritten_baf: bool = False
    # an event's hets are ignored when a diploid stretch of its length would
    # yield that many with probability below this (Poisson at twice the
    # sample's contig het rate): paralogous loci, where the rewritten BAF
    # has a median 10 hets per kb at the genotypes it flipped to 0/0. On
    # dataset_paper chr12 with the rewritten BAF: 3,653 de novo without the
    # check, 3,201 at 1e-3, 3,053 at 1e-2, 2,921 at 0.05 (original BAF:
    # 2,840, 2,862 with the check at 0.05). 0 turns the check off.
    baf_paralog_p: float = 0.05

    def __post_init__(self) -> None:
        n = len(self.junction_size_edges) + 1
        alpha = self.junction_overdispersion
        sizes = {len(self.junction_rate_het), len(self.junction_rate_hom)}
        if not isinstance(alpha, (int, float)):
            sizes.add(len(alpha))
        if sizes != {n}:
            raise ValueError(
                f"[genotype] junction_rate_het, junction_rate_hom and junction_overdispersion "
                f"need {n} values (one per size class of junction_size_edges)"
            )
        if list(self.junction_size_edges) != sorted(self.junction_size_edges):
            raise ValueError("[genotype] junction_size_edges must be increasing")
        alpha0 = self.junction_overdispersion_ref
        if self.junction_rate_ref and len(self.junction_rate_ref) != n:
            raise ValueError(f"[genotype] junction_rate_ref needs {n} values (one per size class "
                             "of junction_size_edges), or none for mismap_rate x depth")
        if self.junction_rate_ref and not isinstance(alpha0, (int, float)) and len(alpha0) != n:
            raise ValueError(f"[genotype] junction_overdispersion_ref needs {n} values or one")
        m = len(self.ref_size_edges) + 1
        for name in ("ref_rho_reads", "ref_kappa_reads", "ref_eps2_reads", "ref_rho_pairs",
                     "ref_kappa_pairs", "ref_eps2_pairs"):
            if len(getattr(self, name)) != m:
                raise ValueError(f"[genotype] {name} needs {m} values (one per size class "
                                 "of ref_size_edges)")
        if list(self.ref_size_edges) != sorted(self.ref_size_edges):
            raise ValueError("[genotype] ref_size_edges must be increasing")

    def junction_params(self, size: int, dosage: int) -> tuple[float, float]:
        """(expected support per unit of haploid coverage, NB overdispersion) of a
        carrier with `dosage` alt copies (1 or 2) of an event of `size` bp."""
        k = bisect.bisect_right(self.junction_size_edges, size)
        rate = (self.junction_rate_hom if dosage >= 2 else self.junction_rate_het)[k]
        alpha = self.junction_overdispersion
        return float(rate), float(alpha if isinstance(alpha, (int, float)) else alpha[k])

    def background_params(self, size: int) -> tuple[float | None, float]:
        """(expected support of a non-carrier at a site per unit of haploid coverage,
        or None for mismap_rate x mean depth; NB overdispersion) for `size` bp."""
        k = bisect.bisect_right(self.junction_size_edges, size)
        if not self.junction_rate_ref:
            return None, float(self.mismap_overdispersion)
        alpha = self.junction_overdispersion_ref
        return (float(self.junction_rate_ref[k]),
                float(alpha if isinstance(alpha, (int, float)) else alpha[k]))

    def ref_params(self, size: int, channel: str) -> tuple[float, float, float]:
        """(rho, kappa, eps2) of the beta-binomial for `channel` ("reads" or "pairs")."""
        k = bisect.bisect_right(self.ref_size_edges, size)
        if channel == "reads":
            return (float(self.ref_rho_reads[k]), float(self.ref_kappa_reads[k]),
                    float(self.ref_eps2_reads[k]))
        return (float(self.ref_rho_pairs[k]), float(self.ref_kappa_pairs[k]),
                float(self.ref_eps2_pairs[k]))


@dataclass(frozen=True)
class FilterConfig:
    """Tier-1 hard filters (Tier-2 ML model has its own versioned manifest)."""

    min_size: int = 50
    max_excluded_overlap: float = 0.30   # fraction of call overlapping N-gaps/exclude mask
    max_maskfrac: float = 0.70           # fraction of masked depth bins (MaxN)
    # The depth mask also holds the bins the PoN masks as population-variable,
    # which is where polymorphic CNVs lie: with the PoN, 44 % of the true HG002
    # deletions of 1-10 kb (GIAB v5.0q) have more than 70 % of their bins masked
    # (none without the PoN), so their calls were tagged MaxN despite
    # split/discordant reads; the exemption raises the recall of the cohort fast
    # path at 1-10 kb from 0.306 to 0.398 (precision 0.966 -> 0.974). Below this size a
    # deletion with junction evidence is exempt from the maskfrac clause (the
    # N-gap/exclude clause still applies). On 244 held-out GHFC trios: +100
    # PASS DEL 1-10 kb per child, 99.2 % found in a parent. Not above 10 kb:
    # there the masked bins are mostly N runs, and the exemption passed
    # megabase pericentromeric artefacts. Not for duplications: on the 665
    # trios of dataset_paper it added 8,268 cohort DUP sites (+62 %), nearly
    # all junction-only DUPs < 1 kb, and ~1 de novo DUP < 1 kb per child.
    maxn_junction_exempt_max_size: int = 10_000
    lowmap_segdup_frac: float = 0.70     # segdup overlap above which SR support is required
    # A deletion with this many unmasked (PoN-consistent) depth bins is not a
    # mapping artefact whatever its segmental-duplication share: the 1q21.1,
    # 15q11.2 and 16p11.2 deletions run between duplication blocks, and a
    # 5.9 Mb 1q21.1 deletion (2 Mb of unmasked bins at ratio 0.49, mask 0.67,
    # SEGDUP_OVL 0.80) was LowMap. Exempts it from LowMap and from the
    # LARGE_DEL_DEPTH mask ceiling.
    informative_core_bins: int = 500
    min_informative_bins: int = 3
    low_sq_threshold: float = 5.0        # phred: operating point of models/v15 (and v12b, v5n)
    # Large deletions sit outside the model's training range: only 131 of
    # 132555 labelled DEL examples exceed 1 Mb (0.1%), and those all have
    # degenerate features (dhffc=0, fc_chrom=0, no CN) because they are
    # total-dropout regions. A real multi-megabase heterozygous deletion looks
    # nothing like them, and worse, once the HMM splits it into adjacent
    # segments each segment's flanks fall inside the neighbouring segment, so
    # dhffc ~ 1 and the model sees no event. On PMS that rejected half of all
    # 1-10 Mb deletions, including the causal terminal 22q13 ones. fc_chrom
    # (ratio to the chromosome median) stays informative there, so a call this
    # large whose chromosome-level depth agrees with a copy loss keeps its
    # PASS regardless of SQ. Retains 131/131 true and 0 false on every
    # labelled call we have.
    # 200 kb, not 1 Mb: on the labelled calls this rescues 5 rejected
    # deletions, all 5 true; at 100 kb it starts taking false ones (13 true /
    # 10 false), and at 1 Mb it misses the 229 kb first segment of the PMS
    # terminal deletions.
    large_del_rescue_size: int = 200_000
    large_del_rescue_fc_chrom: float = 0.75
    large_del_rescue_max_mask: float = 0.5
    # Large duplications fare worse: GIAB's depth-only DUPs are artefacts, so
    # the model scores every depth-only gain near 0 — a trisomy 21, a 15q11-q13
    # duplication, a 7q11.23 duplication and a trisomy 13 were all LowSQ with
    # SQ 0.01-0.09 (2026-10-15). Coverage waves mimic gains, so depth cannot
    # vouch for them; the allelic balance can: at CN 3 the heterozygous sites
    # sit at 1/3 and 2/3. DUP pieces inside the scan-confirmed constitutional
    # gains had mean |VAF - 0.5| 0.116-0.153 (91 % >= 0.12) against 0.053-0.09
    # elsewhere; segmental duplications fake that imbalance (paralogous
    # variants), so they are excluded. Rescues one DUP per genome in median
    # (p90 2), the extremes being the real gains.
    large_dup_rescue_size: int = 100_000
    large_dup_rescue_min_baf_n: int = 30
    large_dup_rescue_min_baf_dev: float = 0.12
    large_dup_rescue_max_segdup: float = 0.5
    large_dup_rescue_max_mask: float = 0.5
    # A terminal deletion has a single breakpoint, often in subtelomeric
    # repeats, so it has little junction evidence by nature, and the model
    # gives that evidence nearly all its weight: a clean depth-only deletion
    # scores SQ ~1 whatever its depth (v5n did the same). The terminal 22q13.3
    # deletion of 11 PMS children (134 kb to qter, copy ratio 0.48, CN 1, GQ
    # 99) was LowSQ, so its de novo was not confirmed and `bnd` never saw it.
    # A deletion this large reaching a contig end (bnd.TERMINAL_BP, with at
    # most bnd.TERMINAL_TAIL_BP of callable sequence past it) whose depth
    # shows a clean copy loss keeps its PASS. In trios, the parents' clean
    # depth-only terminal deletions >= 100 kb are as heritable at SQ < 5 as
    # at SQ >= 5 (transmitted minus found in an unrelated child: +0.36 vs
    # +0.49 in dataset_paper), and none of the labelled training calls
    # meets the rule. About one per genome, mostly common subtelomeric
    # deletions (20q13.33, 6q27, 3q29, 16q24.3).
    terminal_del_rescue_size: int = 100_000
    terminal_del_rescue_max_ratio: float = 0.65
    terminal_del_rescue_min_consistent: float = 0.9
    terminal_del_rescue_max_mask: float = 0.5
    # Unique-sequence depth-only deletions. The same model blind spot outside
    # repeats: a clean copy loss >= 10 kb with no junction evidence (depth-only
    # call, CN <= 1, copy ratio <= 0.65, >= 90 % consistent bins) away from
    # segmental duplications and low-complexity sequence scores like a wave dip.
    # In dataset_paper trios where parent and child sit on different flowcells
    # (no shared batch artifact), the parents' calls of this class at SQ < 5
    # are transmitted at 0.45 against 0.07 in unrelated genomes of other
    # flowcells, i.e. ~85 % real, no worse than at SQ >= 5; ~3.4 per genome.
    # In children at wave < 0.20, 12-19 % of them are absent from both parents
    # (25 % for the class at SQ >= 5, already PASS); at wave >= 0.20, 82 % are,
    # wave dips, hence the wave ceiling. In repeats the class is ~60 % real at
    # any SQ, which no SQ threshold can sort: left to the model.
    unique_del_rescue_size: int = 10_000
    unique_del_rescue_max_ratio: float = 0.65
    unique_del_rescue_min_consistent: float = 0.9
    unique_del_rescue_max_repeat: float = 0.2     # segdup_ovl and lcr_ovl
    unique_del_rescue_max_mask: float = 0.5
    unique_del_rescue_max_wave: float = 0.20
    # A genome-wide noise the wave score misses (GC/batch: hundreds of such
    # losses, chr4-heavy) shows as a burst of candidates: 2,989 genomes give a
    # continuous 1-11 per genome, then 15, 32, 57 ... 894. Beyond this count
    # the rule is off for the genome.
    unique_del_rescue_max_per_genome: int = 20
    # Duplications of 1-100 kb seen by both depth and junction reads. The model
    # was trained on GIAB labels that hold almost none of them true and scores
    # real ones like artefacts: in 649 dataset_paper trios, 10.8 (1-10 kb) and
    # 4.6 (10-100 kb) such calls per child are rejected on SQ alone although
    # 94 % and 97 % are in the child's own parents (20 % and 14 % in another
    # family's), with inheritance flat across SQ; of the duplications of
    # 10-100 kb curated by eye in IGV, SVengers called 170 of 173 and passed
    # none (147 of the 166 called as one call rejected by SQ alone, 125 with
    # junction evidence). Kept PASS when CN >= 3 in a genome without strong
    # waves; their cohort sites need junction-supported carriers (see
    # cohort.metrics.weak_genotype).
    # From 300 bp (v2.8): below junction_dup_rescue_small_size the depth of a
    # few bins says little, so these need junction_dup_rescue_small_min_pe
    # everted pairs and little segmental duplication / low-complexity sequence.
    # On the Platinum Pedigree, tandem duplications of 500 bp - 1 kb with a
    # short-read copy gain: 1 of 18 passed (v2.7.0), 7 with the rule; the PASS
    # duplications it adds below 1 kb match a truth event like the others
    # (0.68-0.90 within 500 bp, PASS duplications overall 0.76).
    junction_dup_rescue_min_size: int = 300
    junction_dup_rescue_small_size: int = 1_000
    junction_dup_rescue_small_min_pe: int = 6
    junction_dup_rescue_small_max_repeat: float = 0.2   # segdup_ovl and lcr_ovl
    junction_dup_rescue_max_size: int = 100_000
    junction_dup_rescue_min_cn: int = 3
    junction_dup_rescue_max_wave: float = 0.20
    # Unique-sequence duplications >= 10 kb with a clean copy gain, whatever
    # their junction evidence: the gain counterpart of UNIQUE_DEL_DEPTH, for
    # the gains the two rules above leave out (10-100 kb without junction
    # reads, >= 100 kb with too few heterozygous sites for the allelic test,
    # and chrX of males, where a gain is CN 2 and has no heterozygous site).
    # Depth over flanks >= 1.35 (1.5 at a heterozygous autosomal gain, 2.0 on
    # a male chrX), >= 90 % consistent bins, outside segmental duplications
    # and low-complexity sequence. Of the duplications >= 10 kb curated by eye
    # in IGV in genomes of wave score < 0.128, 235 of 300 autosomal and 25 of
    # 59 chrX ones passed (v2.3.0), 270 and 49 with the rule. On dataset_paper
    # (v2.3.0), ~3.4 such calls per genome below wave score 0.20, and 92-93 %
    # of the children's are carried by a parent (98 % for PASS duplications
    # >= 10 kb); at wave >= 0.20, 54 %: hence the wave ceiling. Off in a
    # genome where it would fire more than unique_dup_rescue_max_per_genome
    # times.
    unique_dup_rescue_size: int = 10_000
    unique_dup_rescue_min_ratio: float = 1.35
    unique_dup_rescue_min_consistent: float = 0.9
    unique_dup_rescue_max_repeat: float = 0.2     # segdup_ovl and lcr_ovl
    unique_dup_rescue_max_mask: float = 0.5
    unique_dup_rescue_max_wave: float = 0.20
    unique_dup_rescue_max_per_genome: int = 20
    # a PASS call whose genotype came out 0/0 (the het prior outweighing the
    # few junction reads of a small event) reports its best non-reference
    # genotype instead (INFO/NONREF_GT); the gq feature keeps the call-time value
    pass_nonref_gt: bool = True
    # inversions called from the store (clip sequences + same-strand pairs, svengers.inv) and written to the
    # filtered VCF among the DEL/DUP records, which are left unchanged; hard filters only (no model)
    call_inversions: bool = True
    # insertions called from the store (clip pileups whose clips agree, svengers.ins) and written likewise;
    # hard filters only
    call_insertions: bool = True


@dataclass(frozen=True)
class ReferenceConfig:
    """Reference genome and companion tracks."""

    fasta: str = ""
    exclude_bed: str = ""            # e.g. exclude.cnvnator_100bp.GRCh38.20170403.bed
    segdup_bed: str = ""
    lcr_bed: str = ""
    pop_cov_stdev_bw: str = ""       # population coverage stdev bigWig (optional)
    # GenMap bedGraph (k 100, E 2) of this FASTA (workflows/build_grch38_resources.sh);
    # `call` caches per-bin mappability (mean, unique fraction) in --resources. Not yet
    # read by any calling step (mappability-aware calling is later work).
    mappability_bedgraph: str = ""
    # replication timing per 100 kb (workflows/make_replication_timing.py), read by the
    # wave QC to tell a replication-timing wave from a GC one; optional
    replication_timing: str = ""
    # contigs used for calling; everything else only feeds normalization
    call_contigs: tuple[str, ...] = tuple(
        [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    )


@dataclass(frozen=True)
class Config:
    reference: ReferenceConfig = field(default_factory=ReferenceConfig)
    extract: ExtractConfig = field(default_factory=ExtractConfig)
    segment: SegmentConfig = field(default_factory=SegmentConfig)
    breakpoint: BreakpointConfig = field(default_factory=BreakpointConfig)
    genotype: GenotypeConfig = field(default_factory=GenotypeConfig)
    filter: FilterConfig = field(default_factory=FilterConfig)


_SECTIONS = {
    "reference": ReferenceConfig,
    "extract": ExtractConfig,
    "segment": SegmentConfig,
    "breakpoint": BreakpointConfig,
    "genotype": GenotypeConfig,
    "filter": FilterConfig,
}


def load_config(path: str | Path | None = None, **overrides: dict) -> Config:
    """Build a Config from defaults, an optional TOML file, then keyword overrides.

    ``overrides`` maps section name -> {field: value}.
    """
    data: dict = {}
    if path is not None:
        with open(path, "rb") as fh:
            data = tomllib.load(fh)
    for section, values in overrides.items():
        if values:
            data.setdefault(section, {}).update(values)

    kwargs = {}
    for section, cls in _SECTIONS.items():
        section_data = data.get(section, {})
        valid = {f.name for f in dataclasses.fields(cls)}
        unknown = set(section_data) - valid
        if unknown:
            raise ValueError(f"Unknown option(s) in [{section}]: {sorted(unknown)}")
        # TOML arrays come as lists: tuples, as the (frozen) defaults are
        section_data = {k: tuple(v) if isinstance(v, list) else v for k, v in section_data.items()}
        kwargs[section] = cls(**section_data)
    return Config(**kwargs)
