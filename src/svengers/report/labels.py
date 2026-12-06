"""French inheritance labels, genotype display strings and the CNV type set."""

from __future__ import annotations

from ..export import DENOVO_RANK

_INHERIT_FR = {
    "denovo": "de novo",
    "denovo_lowconf": "de novo (GQ faible)",
    "denovo_genotype_only": "de novo (génotypage seul, sans appel de l'enfant)",
    "denovo_weak": "de novo (faible : appel de l'enfant non PASS, appel parental ou site partagé)",
    "maternal": "maternel",
    "paternal": "paternel",
    "biparental": "biparental",
    "none": "aucun parent",
}
_DENOVO_FR = tuple(_INHERIT_FR[k] for k in DENOVO_RANK)




def _inherit_fr(v: str) -> str:
    """French label of an inheritance class; ``karyotype_XXY``: a de novo
    call on the sex chromosome the child's aneuploidy explains."""
    if v.startswith("karyotype_"):
        return f"caryotype {v.removeprefix('karyotype_')}"
    return _INHERIT_FR.get(v, v)


_NALT_GT = {-1: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
_NALT_GT_HAPLOID = {-1: ".", 0: "0", 2: "1"}


def gt_text(nalt: int, copies: int = 2) -> str:
    """A genotype as the family pages and the export show it, from the genotype
    matrix (``nalt``: -1 missing, a haploid carrier counted 2) and the sample's
    copies at the site: haploid with one copy (a man's chrX outside the PARs, his
    chrY), as the VCFs write it from v3.0; missing with none (a woman on chrY)."""
    if copies == 1:
        return _NALT_GT_HAPLOID.get(nalt, _NALT_GT.get(nalt, "./."))
    if copies == 0:
        return "."
    return _NALT_GT.get(nalt, "./.")


def carries(gt: str) -> bool:
    """A displayed genotype with a non-reference allele (0/1, 1/1, 1)."""
    return "1" in gt.split("/")


# the copy-number events: per-sample load, de novo tables, rare sites, sub-threshold
# and depth rows, all calibrated on them
CNV_TYPES = ("DEL", "DUP")
# the sites the report reads: inversions (called since v2.7) reach the family pages
# and the export from v3.0, with their inheritance; insertions are not shown yet
REPORT_TYPES = ("DEL", "DUP", "INV")
