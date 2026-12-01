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


# the report reads copy-number events only; inversions (v2.7) stay in the VCFs for now
CNV_TYPES = ("DEL", "DUP")
