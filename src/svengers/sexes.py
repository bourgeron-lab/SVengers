"""One sex and ploidy per sample, read by every cohort stage.

Before v3.0 each stage decided a sample's sex on its own: cohort-filter from the copy
number of its reference genotypes on chrX (PARs included), ped-annotate from the same on
up to 3,000 sampled records (PARs excluded, the pedigree sex as a fallback), the report
from the store's karyotype. An XXY, X0 or mosaic genome could be classed differently by
each, and a woman was counted on chrY.

Now: every genotype table carries its store's chrX and chrY copy number (``call`` sets
them from the karyotype), cohort-filter writes them into the cohort VCF header, one
``##svengers_ploidy`` line per sample with the pedigree sex and a mismatch flag, and
ped-annotate and ``bench`` read them back. At a site the ploidy is 2 on the autosomes
and in the pseudo-autosomal regions, and the sample's chrX or chrY copies elsewhere on
those contigs; a sample with no copy (a woman on chrY) is not genotyped there.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

HEADER_KEY = "svengers_ploidy"

# GRCh38 pseudo-autosomal regions, 0-based half-open
PAR = {"chrX": ((10_000, 2_781_479), (155_701_382, 156_030_895)),
       "chrY": ((10_000, 2_781_479), (56_887_902, 57_217_415))}


def site_mode(contig: str, start: int, stop: int) -> str:
    """'auto', 'x', 'y' or 'par' (a site overlapping a pseudo-autosomal region)."""
    c = contig if contig.startswith("chr") else f"chr{contig}"
    if c not in PAR:
        return "auto"
    if any(start < e and stop > b for b, e in PAR[c]):
        return "par"
    return "x" if c == "chrX" else "y"


_LINE = re.compile(r"^##" + HEADER_KEY + r"=<(.*)>$")


def pon_profile(kind: str, ploidy: int) -> tuple[str, float]:
    """(panel profile, level) for one contig. The level is the copy number
    of the PROFILE / 2, not the sample's: ``normalize`` returns the ratio in
    diploid units (ratio / panel median x level), which the HMM compares to
    the contig's own ploidy — an XXX chrX on the female profile reads 1.5
    against ploidy 3, an XYY chrY on the male profile 1.0 against ploidy 2."""
    if kind == "X":
        return ("male", 0.5) if ploidy == 1 else ("female", 1.0)
    if kind == "Y":
        return ("male", 0.5) if ploidy > 0 else ("female", 0.0)
    return "all", 1.0


@dataclass(frozen=True)
class ParView:
    """The pseudo-autosomal regions of chrX as the HMM and the genotypers read them.

    ``ploidy``: copies there, the sample's chrX and chrY copies together (GRCh38
    hard-masks the chrY PARs, so their reads map to chrX's). ``scale``: what turns
    the stored copy ratio into diploid units there. With a panel of normals the
    stored ratio is ratio / panel median x the contig's profile level (pon_profile),
    and both profiles carry two PAR copies: a man normalised on the male profile
    (level 0.5) reads 0.5 in his PARs, which are diploid, so his scale is 2.
    Without a panel the ratio is already in diploid units (scale 1). The store keeps
    the ratio as normalised, so its other readers (mosaic scan, report, filter
    features) see a flat chrX as before."""

    ranges: tuple[tuple[int, int], ...]
    ploidy: int
    scale: float

    def overlaps(self, start: int, end: int) -> bool:
        return any(start < e and end > b for b, e in self.ranges)


def par_copies(x: int, y: int) -> int:
    """Copies in the PARs of chrX: chrX and chrY copies together (y -1: XY from one
    chrX, as from_store); -1 when chrX is unknown."""
    if x < 0:
        return -1
    if y < 0:
        y = 1 if x == 1 else 0
    return x + y


def par_view(contig: str, contig_ploidy: int, x: int, y: int, pon_applied: bool) -> ParView | None:
    """The PAR view of ``contig`` for a sample with ``x`` / ``y`` chrX / chrY copies
    (store ploidy; y -1: XY from one chrX, as from_store); None off chrX, or where the
    PARs read like the rest of the contig (a woman: two copies, level 1)."""
    c = contig if contig.startswith("chr") else f"chr{contig}"
    if c != "chrX" or contig_ploidy <= 0 or x < 0:
        return None
    ploidy = par_copies(x, y)
    scale = 1.0 / pon_profile("X", contig_ploidy)[1] if pon_applied else 1.0
    if ploidy == contig_ploidy and scale == 1.0:
        return None
    return ParView(PAR[c], ploidy, scale)


def apply_par(ratio, view: ParView | None, bin_size: int, contig_ploidy: int):
    """(ratio in diploid units, per-bin baseline copies) of a contig: the PAR bins
    (any overlap, as site_mode) scaled by ``view.scale`` at ``view.ploidy`` copies.
    Without a view: the ratio itself and None (the contig's ploidy everywhere)."""
    import numpy as np

    if view is None:
        return ratio, None
    out = np.array(ratio, dtype=np.float64, copy=True)
    base = np.full(len(out), contig_ploidy, dtype=np.int64)
    for b, e in view.ranges:
        b0, b1 = b // bin_size, min(-(-e // bin_size), len(out))
        if b0 < b1:
            out[b0:b1] *= view.scale
            base[b0:b1] = view.ploidy
    return out.astype(np.asarray(ratio).dtype, copy=False), base


def region_copies(ploidy: dict, contig: str, start: int, end: int) -> int:
    """A sample's copies over [start, end) from its ploidy map (the store's
    ``ploidy``: contig -> copies): in chrX's PARs (any overlap) the chrX and chrY
    copies together, elsewhere the contig's (2 when the map lacks it)."""
    p = int(ploidy.get(contig, 2))
    c = contig if contig.startswith("chr") else f"chr{contig}"
    if c == "chrX" and p > 0 and site_mode(c, start, end) == "par":
        x = int(ploidy.get("chrX", ploidy.get("X", -1)))
        y = int(ploidy.get("chrY", ploidy.get("Y", -1)))
        return par_copies(x, y) if x >= 0 else p
    return p


def written_gt(gt: tuple, copies: int) -> tuple:
    """The GT of a sample's VCF record where it has ``copies``: with one copy a
    diploid-modelled genotype is written haploid, ``(0,)`` or ``(1,)`` (any
    non-reference allele: a carrier); elsewhere, or when missing, as given."""
    if copies != 1 or len(gt) != 2 or any(a is None or a < 0 for a in gt):
        return tuple(gt)
    return (1,) if any(gt) else (0,)


def table_gt(gt: tuple) -> str:
    """A genotype as the genotype tables write it: diploid text, a haploid genotype
    as its homozygous pair (``(1,)`` -> "1/1", nalt 2: one copy, all of it
    non-reference), as tables have always counted a man's chrX; missing "./."."""
    if not gt or any(a is None or a < 0 for a in gt):
        return "./."
    if len(gt) == 1:
        return f"{gt[0]}/{gt[0]}"
    return f"{gt[0]}/{gt[1]}"


def is_ref_gt(gt) -> bool:
    """True for a called reference genotype, haploid or diploid (0, 0/0)."""
    return bool(gt) and all(a == 0 for a in gt)


def parse_sex(value) -> int:
    """1 male, 2 female, 0 unknown, from a pedigree or manifest cell: 1/2, 1.0/2.0,
    M/F, male/female (any case); anything else is unknown."""
    s = str(value if value is not None else "").strip().lower()
    if s in ("m", "male"):
        return 1
    if s in ("f", "female"):
        return 2
    try:
        code = int(float(s))
    except ValueError:
        return 0
    return code if code in (1, 2) else 0


@dataclass(frozen=True)
class SamplePloidy:
    """chrX and chrY copies of one sample outside the PARs, where they come from
    (``store``: the genotype table's store ploidy; ``genotypes``: the copy number of
    its reference genotypes on chrX; ``pedigree``), and its pedigree sex."""

    x: int
    y: int
    source: str = "store"
    pedigree_sex: int = 0

    @property
    def one_x(self) -> bool:
        return self.x == 1

    @property
    def has_y(self) -> bool:
        return self.y > 0

    @property
    def mismatch(self) -> bool:
        """The pedigree sex and the chrY disagree (a man without, a woman with)."""
        return (self.pedigree_sex == 1 and not self.has_y) or (self.pedigree_sex == 2 and self.has_y)

    def at(self, mode: str) -> int:
        """Copies at a site of ``mode`` (site_mode: auto, par, x, y); in the PARs the
        chrX and chrY copies together (par_view)."""
        if mode == "x":
            return self.x
        if mode == "y":
            return self.y
        if mode == "par":
            return self.x + self.y
        return 2


def from_store(x: int, y: int = -1, pedigree_sex: int = 0) -> SamplePloidy | None:
    """A store's ploidy (-1: unknown). Tables written before chrY was recorded give
    only chrX: one X is taken as XY, two as XX. None when chrX is unknown."""
    if x < 0:
        return None
    if y < 0:
        y = 1 if x == 1 else 0
    return SamplePloidy(x, y, "store", pedigree_sex)


def from_one_x(one_x: bool, source: str, pedigree_sex: int = 0) -> SamplePloidy:
    """XY or XX from a one-chrX verdict (genotypes, pedigree)."""
    return SamplePloidy(1 if one_x else 2, 1 if one_x else 0, source, pedigree_sex)


def header_line(sample: str, p: SamplePloidy) -> str:
    return (f"##{HEADER_KEY}=<ID={sample},chrX={p.x},chrY={p.y},Source={p.source},"
            f"PedigreeSex={p.pedigree_sex},Mismatch={int(p.mismatch)}>")


def read_header(header) -> dict[str, SamplePloidy]:
    """The ``##svengers_ploidy`` lines of a VCF header (a pysam header or its text)."""
    out: dict[str, SamplePloidy] = {}
    for line in str(header).splitlines():
        m = _LINE.match(line)
        if not m:
            continue
        kv = dict(item.split("=", 1) for item in m.group(1).split(",") if "=" in item)
        try:
            out[kv["ID"]] = SamplePloidy(int(kv["chrX"]), int(kv["chrY"]), kv.get("Source", "store"),
                                         int(kv.get("PedigreeSex", 0)))
        except (KeyError, ValueError):
            continue
    return out
