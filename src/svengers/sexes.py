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
        """Copies at a site of ``mode`` (cohort.mendel.site_mode: auto, par, x, y)."""
        if mode == "x":
            return self.x
        if mode == "y":
            return self.y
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
