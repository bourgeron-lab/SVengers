"""`svengers merge`: cross-sample clustering of filtered calls into cohort sites.

Anti-AF-inflation design (the SURVIVOR lesson): no unbounded transitive
chaining. A call joins a cluster only if it is compatible with the cluster's
running CENTROID (median start/end of its members), so cluster diameter
stays bounded and distinct nearby events are not fused. A site is written at
the median of its precise members (of all of them when none is precise). DEL and DUP cluster
independently; precise (split-read-resolved) and imprecise calls use
different tolerances. Inversions cluster on their own, and insertions (a point
and a length) by position: within INS_TOL bp of the cluster's median.

Calls are swept in (start, end, sample) order, so the sites do not depend on
the order of the input VCFs.

Output: a sites-only VCF (no genotypes) consumed by `svengers genotype`.
"""

from __future__ import annotations

import bisect
import gzip
import heapq
import logging
from contextlib import nullcontext
from dataclasses import dataclass, field
from functools import partial
from pathlib import Path

import pysam

from .. import __version__
from ..parallel import pmap
from ..reference import Contig
from ..vcfout import add_coords_line, clamp_end, info_one, new_header, span, spec_coords, sv_record

logger = logging.getLogger(__name__)

SV_TYPES = ("DEL", "DUP", "INV", "INS")
INS_TOL = 50   # insertions of one site: positions this close to the cluster's median


def _median(values: list[int]) -> int:
    """int(np.median(values)) of a sorted list, bit for bit."""
    n = len(values)
    mid = values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2
    return int(mid)


@dataclass(slots=True)
class MemberCall:
    sample: str
    start: int
    end: int
    precise: bool
    gq: int
    passing: bool = True   # PASS (or kept-filter) in the single-sample VCF
    sq: float = 0.0
    junction: bool = False  # SOURCE BOTH or JUNCTION: discordant pairs / split reads
    svlen: int = 0          # insertions: the inserted length
    forced: bool = False    # INFO/NONREF_GT: non-reference only through filter's PASS forcing


@dataclass(slots=True)
class SiteCluster:
    """A cohort site being built. Calls join on its centroid, the median start
    and end of all its members; the site is written at `site_span`, the median
    of its precise members (of all of them when none is precise): an imprecise
    call's breakpoints are off by up to an insert size (pairs) or a depth bin,
    and the median over all members moved inversion sites past the 30 bp
    within which `inv.measure` verifies a carrier's clips. Clustering on the
    precise members' median as well changed the members of ~15,000 dataset_paper
    sites (more trio violations at those) for no more gain."""
    svtype: str
    members: list[MemberCall] = field(default_factory=list)
    # cached centroid: recomputing the median on EVERY start/end access made
    # cluster_calls quadratic-ish (py-spy'd at 6h+ on the 2670-sample cohort —
    # each sweep step probes every active cluster's centroid)
    _centroid: tuple[int, int] | None = None
    # member starts and ends kept sorted, so the median after an add costs an
    # insertion instead of a full recomputation (common sites hold ~2,000 members)
    _starts: list[int] = field(default_factory=list)
    _ends: list[int] = field(default_factory=list)

    def __post_init__(self) -> None:
        self._starts = sorted(m.start for m in self.members)
        self._ends = sorted(m.end for m in self.members)

    def add(self, member: MemberCall) -> None:
        self.members.append(member)
        bisect.insort(self._starts, member.start)
        bisect.insort(self._ends, member.end)
        self._centroid = None

    def _compute(self) -> tuple[int, int]:
        if self._centroid is None:
            self._centroid = (_median(self._starts), _median(self._ends))
        return self._centroid

    def site_span(self) -> tuple[int, int]:
        """The written site: median start and end of the precise members, the
        centroid when none is precise."""
        precise = [m for m in self.members if m.precise]
        if not precise or len(precise) == len(self.members):
            return self._compute()
        return _median(sorted(m.start for m in precise)), _median(sorted(m.end for m in precise))

    @property
    def start(self) -> int:
        return self._compute()[0]

    @property
    def end(self) -> int:
        return self._compute()[1]

    @property
    def spread(self) -> int:
        starts = [m.start for m in self.members]
        ends = [m.end for m in self.members]
        return int((max(starts) - min(starts)) + (max(ends) - min(ends)))


def _compatible(call: MemberCall, cluster: SiteCluster) -> bool:
    c_start, c_end = cluster.start, cluster.end
    if cluster.svtype == "INS":
        return abs(call.start - c_start) <= INS_TOL
    size = max(call.end - call.start, c_end - c_start, 1)
    inter = min(call.end, c_end) - max(call.start, c_start)
    if inter <= 0:
        return False
    ro = inter / size  # reciprocal overlap vs the larger event
    if call.precise:
        bp_tol = max(150, min(int(0.1 * size), 1000))
        return (
            ro >= 0.8
            and abs(call.start - c_start) <= bp_tol
            and abs(call.end - c_end) <= bp_tol
        )
    bp_tol = max(2000, int(0.2 * size))
    return (
        ro >= 0.7
        and abs(call.start - c_start) <= bp_tol
        and abs(call.end - c_end) <= bp_tol
    )


def cluster_calls(
    calls: list[tuple[MemberCall, str]],  # (call, svtype), sorted by (start, end, sample)
) -> list[SiteCluster]:
    """Greedy sweep clustering with centroid-compatibility (per contig).

    A call joins the compatible open cluster of highest reciprocal overlap
    (the earliest created on a tie). Compatibility needs an overlap, so once
    a cluster's centroid ends at or before the sweep line it can never take
    a member again: it leaves the scanned set at once and waits in a heap
    until it closes. Clusters are returned in the order the original
    sweep closed them: those ending `horizon` before the sweep line, in
    creation order, then the still-open ones, DEL before DUP.
    """
    horizon = 1_000_000  # clusters ending this far before the sweep line are closed
    live: dict[str, list[tuple[int, SiteCluster]]] = {t: [] for t in SV_TYPES}
    dead: dict[str, list[tuple[int, int, SiteCluster]]] = {t: [] for t in SV_TYPES}
    done: list[SiteCluster] = []
    created = 0

    for call, svtype in calls:
        heap = dead[svtype]
        reach = INS_TOL if svtype == "INS" else 0   # a point: compatible until INS_TOL past it
        active = []
        for idx, cl in live[svtype]:
            if cl.end + reach <= call.start:
                heapq.heappush(heap, (cl.end, idx, cl))
            else:
                active.append((idx, cl))
        live[svtype] = active
        closing = []
        while heap and heap[0][0] + horizon < call.start:
            _, idx, cl = heapq.heappop(heap)
            closing.append((idx, cl))
        done.extend(cl for _, cl in sorted(closing, key=lambda t: t[0]))

        best, best_ro = None, 0.0
        for _, cl in active:
            if _compatible(call, cl):
                if svtype == "INS":   # the nearest
                    ro = 1.0 / (1 + abs(call.start - cl.start))
                else:
                    inter = min(call.end, cl.end) - max(call.start, cl.start)
                    ro = inter / max(call.end - call.start, cl.end - cl.start)
                if ro > best_ro:
                    best, best_ro = cl, ro
        if best is not None:
            best.add(call)
        else:
            active.append((created, SiteCluster(svtype=svtype, members=[call])))
            created += 1

    for svtype in SV_TYPES:
        rest = live[svtype] + [(idx, cl) for _, idx, cl in dead[svtype]]
        done.extend(cl for _, cl in sorted(rest, key=lambda t: t[0]))
    return done


def read_sample_calls(
    vcf_path: str | Path,
    min_gq: int = 0,
    pass_only: bool = True,
    keep_filters: tuple[str, ...] = ("LowPosterior",),
    rescue_min_sq: float | None = 1.0,
) -> dict[tuple[str, str], list[MemberCall]]:
    """{(contig, svtype): calls} from one filtered single-sample VCF.

    A LowSQ-only call with SQ >= rescue_min_sq is loaded as a NON-passing
    member: it cannot nominate a site alone, but recurrent sub-threshold
    calls across samples can (see run_merge) — a familial CNV in a hard
    region scores SQ ~2 in every carrier and would otherwise vanish from
    the cohort (real case: 30 kb DEL over the SHANK3 start, 5 carriers).
    """
    out: dict[tuple[str, str], list[MemberCall]] = {}
    with pysam.VariantFile(str(vcf_path)) as vcf:
        sample = list(vcf.header.samples)[0]
        spec = spec_coords(vcf.header)
        has_source = "SOURCE" in vcf.header.info
        has_forced = "NONREF_GT" in vcf.header.info
        for rec in vcf:
            svtype = rec.info.get("SVTYPE")
            if svtype not in SV_TYPES:
                continue
            fmt = rec.samples[sample]
            sq = fmt.get("SQ")
            sq = float(sq) if sq is not None else 0.0
            extra = set(rec.filter.keys()) - {"PASS"} - set(keep_filters)
            passing = not extra
            if pass_only and not passing:
                # only the calibrated-score filter is rescuable; hard-filter
                # failures (NoEvidence, MaxN, ...) stay out
                if (
                    rescue_min_sq is None
                    or extra != {"LowSQ"}
                    or sq < rescue_min_sq
                ):
                    continue
            fmt = rec.samples[sample]
            gt = fmt.get("GT")
            if gt is None or not any(a == 1 for a in gt if a is not None):
                continue  # non-carrier records don't nominate sites
            gq = int(fmt.get("GQ") or 0)
            if gq < min_gq:
                continue
            start, end = span(rec, spec)
            out.setdefault((rec.contig, svtype), []).append(
                MemberCall(
                    sample=sample,
                    start=start,
                    end=end,
                    precise="IMPRECISE" not in rec.info,
                    gq=gq,
                    passing=passing or not pass_only,
                    sq=sq,
                    junction=has_source and rec.info.get("SOURCE") in ("BOTH", "JUNCTION"),
                    svlen=abs(int(info_one(rec, "SVLEN", 0))) if svtype == "INS" else 0,
                    forced=has_forced and bool(rec.info.get("NONREF_GT")),
                )
            )
    return out


_BY_KEY: dict[tuple[str, str], list[MemberCall]] | None = None


def _contig_sites(work: tuple) -> list[tuple[int, int, str, list[tuple], list[str]]]:
    """Cluster one contig's calls: (start, end, svtype, INFO items, samples of
    the passing members) per site, in output order."""
    contig, length, rescue_min_samples, rescue_total_sq = work
    by_key = _BY_KEY
    merged: list[tuple[int, SiteCluster]] = []
    for svtype in SV_TYPES:
        calls = by_key.get((contig, svtype), [])
        if not calls:
            continue
        # start alone left ties in input-file order, and the greedy sweep
        # then built other clusters from another manifest order
        calls.sort(key=lambda m: (m.start, m.end, m.sample))
        for cl in cluster_calls([(m, svtype) for m in calls]):
            merged.append((cl.site_span(), cl))
    merged.sort(key=lambda t: t[0][0])
    sites = []
    for (start, end), cl in merged:
        rescued = not any(m.passing for m in cl.members)
        # best SQ per carrier: rescue criterion, and SQMAX/SQMEAN
        # carried to the cohort VCF (the per-sample SQ is otherwise
        # lost past the merge)
        best_sq: dict[str, float] = {}
        for m in cl.members:
            best_sq[m.sample] = max(best_sq.get(m.sample, 0.0), m.sq)
        if rescued and (
            len(best_sq) < rescue_min_samples
            or sum(best_sq.values()) < rescue_total_sq
        ):
            continue
        # member calls from VCFs written before vcfout clamped END
        # overhang the contig end by up to one depth bin
        end = clamp_end(start, end, length)
        info = [
            ("NMEMBERS", len(cl.members)),
            ("NSAMPLES", len({m.sample for m in cl.members})),
            ("SPREAD", cl.spread),
            ("PRECISE_FRAC", round(
                sum(1 for m in cl.members if m.precise) / len(cl.members), 3
            )),
            ("JUNC_FRAC", round(
                sum(1 for m in cl.members if m.junction) / len(cl.members), 3
            )),
            ("FORCED_FRAC", round(
                sum(1 for m in cl.members if m.forced) / len(cl.members), 3
            )),
            ("SQMAX", round(max(best_sq.values()), 2)),
            ("SQMEAN", round(sum(best_sq.values()) / len(best_sq), 2)),
        ]
        if rescued:
            info.append(("RESCUE", "RECURRENT"))
        if cl.svtype == "INS":
            end = start + 1
            info.append(("SVLEN", _median(sorted(m.svlen for m in cl.members))))   # the members' median length
        own = sorted({m.sample for m in cl.members if m.passing})
        sites.append((start, end, cl.svtype, info, own))
    return sites


def members_path(sites_vcf: str | Path) -> str:
    """``<sites>.members.tsv.gz``: one ``site_id<TAB>sample`` line per sample
    whose passing call nominated the site (`svengers genotype --members`)."""
    s = str(sites_vcf)
    for ext in (".vcf.gz", ".vcf"):
        if s.endswith(ext):
            return s[: -len(ext)] + ".members.tsv.gz"
    return s + ".members.tsv.gz"


def run_merge(
    vcf_paths: list[str | Path],
    contigs: list[Contig],
    out_vcf: str | Path,
    min_gq: int = 0,
    pass_only: bool = True,
    rescue_min_sq: float | None = 1.0,
    rescue_min_samples: int = 2,
    rescue_total_sq: float = 8.0,
    jobs: int = 1,
    fasta: str | Path | None = None,
) -> int:
    """Merge per-sample VCFs into a sites-only VCF; returns the site count.
    ``fasta``: the reference of ``contigs``, for REF (``N`` without it). A
    call on a contig the reference lacks is an error (VCFs called on another
    reference).

    A cluster with no passing member is still emitted (INFO/RESCUE=RECURRENT)
    when >= rescue_min_samples distinct carriers support it and their summed
    best SQ reaches rescue_total_sq — treating per-sample calibrated scores
    as accumulating evidence for recurrent sub-threshold sites.

    ``jobs`` > 1 reads the VCFs and clusters the contigs in parallel (4 h on
    one core for 2670 samples); the output is identical to the serial run,
    and to a run on the same VCFs in any order.
    """
    global _BY_KEY
    by_key: dict[tuple[str, str], list[MemberCall]] = {}
    read = partial(
        read_sample_calls, min_gq=min_gq, pass_only=pass_only,
        rescue_min_sq=rescue_min_sq,
    )
    for calls_of in pmap(read, vcf_paths, jobs):
        for key, calls in calls_of.items():
            by_key.setdefault(key, []).extend(calls)

    contig_order = {c.name: i for i, c in enumerate(contigs)}
    unknown = sorted({k[0] for k in by_key} - contig_order.keys())
    if unknown:
        raise ValueError(
            f"{len(unknown)} contig(s) of the input VCFs not in the reference "
            f"({', '.join(unknown[:5])}{', ...' if len(unknown) > 5 else ''}): "
            "were they called on another reference?")
    header = new_header()
    header.add_line(f"##source=svengers-merge-{__version__}")
    add_coords_line(header)
    for c in contigs:
        header.contigs.add(c.name, length=c.length)
    header.add_line('##ALT=<ID=DEL,Description="Deletion">')
    header.add_line('##ALT=<ID=DUP,Description="Duplication">')
    header.add_line('##ALT=<ID=INV,Description="Inversion">')
    header.add_line('##ALT=<ID=INS,Description="Insertion">')
    header.info.add("SVTYPE", "1", "String", "Type of structural variant")
    header.info.add("END", "1", "Integer", "End position")
    header.info.add("SVLEN", ".", "Integer", "Signed length")
    header.info.add("NMEMBERS", "1", "Integer", "Number of clustered per-sample calls")
    header.info.add("NSAMPLES", "1", "Integer", "Number of distinct carrier samples")
    header.info.add("SPREAD", "1", "Integer", "Breakpoint spread among members (bp)")
    header.info.add("PRECISE_FRAC", "1", "Float", "Fraction of members with precise breakpoints")
    header.info.add("JUNC_FRAC", "1", "Float",
                    "Fraction of members with junction evidence (SOURCE BOTH or JUNCTION)")
    header.info.add("FORCED_FRAC", "1", "Float",
                    "Fraction of members whose non-reference genotype came from filter's PASS forcing "
                    "(INFO/NONREF_GT of the single-sample call: 0/0 by the genotype prior alone)")
    header.info.add("SQMAX", "1", "Float", "Highest per-sample SQ among the clustered calls")
    header.info.add("SQMEAN", "1", "Float", "Mean of the per-sample best SQ among carriers")
    header.info.add(
        "RESCUE", "1", "String",
        "Site discovery mode when no member passed the single-sample filter "
        "(RECURRENT: rescued by cross-sample recurrence of sub-threshold calls)",
    )

    contig_length = {c.name: c.length for c in contigs}
    work = [
        (contig, contig_length.get(contig), rescue_min_samples, rescue_total_sq)
        for contig in sorted(
            {k[0] for k in by_key}, key=lambda c: contig_order.get(c, 1_000_000)
        )
    ]
    # workers read the calls from this module global, shared copy-on-write
    # by fork instead of pickled to each of them
    # (all sites computed before the output opens: no htslib handle may be
    # open in the parent when the pool forks)
    _BY_KEY = by_key
    try:
        per_contig = list(pmap(_contig_sites, work, jobs))
    finally:
        _BY_KEY = None
    n_sites = n_inv = n_ins = 0   # inversion and insertion sites numbered apart: DEL/DUP site ids do not move
    out_path = str(out_vcf)
    mode = "wz" if out_path.endswith(".gz") else "w"
    with (
        pysam.VariantFile(out_path, mode, header=header) as out,
        gzip.open(members_path(out_path), "wt") as mem,
        (pysam.FastaFile(str(fasta)) if fasta else nullcontext()) as fa,
    ):
        for (contig, *_), sites in zip(work, per_contig, strict=True):
            for start, end, svtype, info, own in sites:
                if svtype == "INV":
                    n_inv += 1
                    site_id = f"svengers_inv_site_{n_inv}"
                elif svtype == "INS":
                    n_ins += 1
                    site_id = f"svengers_ins_site_{n_ins}"
                else:
                    n_sites += 1
                    site_id = f"svengers_site_{n_sites}"
                rec = sv_record(out, contig, start, end, svtype, site_id, fasta=fa)
                for k, v in info:
                    rec.info[k] = v
                out.write(rec)
                for s in own:
                    mem.write(f"{site_id}\t{s}\n")
    if mode == "wz":
        pysam.tabix_index(out_path, preset="vcf", force=True)
    logger.info("merge: %d input VCFs -> %d DEL/DUP sites, %d inversion sites, %d insertion sites",
                len(vcf_paths), n_sites, n_inv, n_ins)
    return n_sites + n_inv + n_ins
