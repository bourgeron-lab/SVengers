"""Pedigree parsing and family structure.

Handles standard 6-column PED/TSV files, with or without a header line
(sniffed). Column semantics: family_id, sample_id, father_id, mother_id,
sex (1=male, 2=female, 0=unknown; also 1.0/2.0, M/F, male/female),
phenotype (kept verbatim). Missing parents are encoded as "0", "-9" or "".

A parent that is the individual itself, or the same sample as father and
mother, is dropped with a warning (no trio is built on it); a father of
female sex or a mother of male sex is kept, with a warning (the trio tools
read the father column as the one chrX a daughter gets from him).

Mendelian-consistency and de novo scoring live in the cohort stage; this
module only builds the structure they operate on.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path

from .sexes import parse_sex

logger = logging.getLogger(__name__)

_MISSING = {"0", "-9", "", "NA", "."}


@dataclass(frozen=True)
class Individual:
    family_id: str
    sample_id: str
    father_id: str | None
    mother_id: str | None
    sex: int          # 1 male, 2 female, 0 unknown
    phenotype: str


@dataclass
class Pedigree:
    individuals: dict[str, Individual] = field(default_factory=dict)

    @property
    def families(self) -> dict[str, list[Individual]]:
        fams: dict[str, list[Individual]] = {}
        for ind in self.individuals.values():
            fams.setdefault(ind.family_id, []).append(ind)
        return fams

    def trios(self) -> list[tuple[Individual, Individual, Individual]]:
        """(child, father, mother) triples where both parents are in the pedigree
        (two distinct samples, neither the child)."""
        out = []
        for ind in self.individuals.values():
            if (
                ind.father_id
                and ind.mother_id
                and ind.father_id != ind.mother_id
                and ind.sample_id not in (ind.father_id, ind.mother_id)
                and ind.father_id in self.individuals
                and ind.mother_id in self.individuals
            ):
                out.append(
                    (ind, self.individuals[ind.father_id], self.individuals[ind.mother_id])
                )
        return out

    def founders(self) -> list[Individual]:
        """Individuals with no parent present in the pedigree (for HWE/AF)."""
        return [
            ind
            for ind in self.individuals.values()
            if (not ind.father_id or ind.father_id not in self.individuals)
            and (not ind.mother_id or ind.mother_id not in self.individuals)
        ]

    def sex_of(self, sample_id: str) -> int:
        ind = self.individuals.get(sample_id)
        return ind.sex if ind else 0


def _is_header(fields: list[str]) -> bool:
    lowered = [f.lower() for f in fields]
    return any(tok in lowered for tok in ("fid", "sample_id", "iid", "fatherbarcode"))


def parse_ped(path: str | Path) -> Pedigree:
    """Parse a 6+ column pedigree TSV, sniffing an optional header line."""
    ped = Pedigree()
    with open(path) as fh:
        lines = [ln.rstrip("\n") for ln in fh if ln.strip()]
    if not lines:
        raise ValueError(f"Empty pedigree file: {path}")

    first = lines[0].split("\t")
    if len(first) < 6:
        raise ValueError(
            f"{path}: expected >=6 tab-separated columns, got {len(first)} in first line"
        )
    body = lines[1:] if _is_header(first) else lines

    for i, line in enumerate(body, start=2 if _is_header(first) else 1):
        fields = line.split("\t")
        if len(fields) < 6:
            raise ValueError(f"{path}:{i}: expected >=6 columns, got {len(fields)}")
        fam, sid, father, mother, sex, pheno = (f.strip() for f in fields[:6])
        if sid in ped.individuals:
            prev = ped.individuals[sid]
            same = (
                prev.family_id == fam
                and (prev.father_id or "0") in (father, "0")
                and (prev.mother_id or "0") in (mother, "0")
            )
            if same:  # repeated line: tolerate (real GHFC files have these)
                if parse_sex(sex) == prev.sex and pheno == prev.phenotype:
                    logger.warning("%s:%d: duplicate identical line for %s, ignored", path, i, sid)
                else:
                    # PMS: two individuals each written twice, once per sex —
                    # the second line was another person's (a missing parent)
                    logger.warning(
                        "%s:%d: duplicate line for %s with another sex/phenotype (%s/%s, first "
                        "line %d/%s kept): likely another individual's line under this id",
                        path, i, sid, sex, pheno, prev.sex, prev.phenotype,
                    )
                continue
            raise ValueError(f"{path}:{i}: conflicting duplicate sample_id {sid!r}")
        father_id = None if father in _MISSING else father
        mother_id = None if mother in _MISSING else mother
        if sid in (father_id, mother_id):
            logger.warning("%s:%d: %s is its own parent, parent dropped", path, i, sid)
            father_id = None if father_id == sid else father_id
            mother_id = None if mother_id == sid else mother_id
        if father_id is not None and father_id == mother_id:
            logger.warning("%s:%d: %s has %s as both father and mother, parents dropped",
                           path, i, sid, father_id)
            father_id = mother_id = None
        ped.individuals[sid] = Individual(
            family_id=fam,
            sample_id=sid,
            father_id=father_id,
            mother_id=mother_id,
            # the GHFC pedigrees write "1.0"/"2.0" (int() refused them once and every
            # individual came out of unknown sex); other files write M/F
            sex=parse_sex(sex),
            phenotype=pheno,
        )

    # referenced parents absent from the file: warn once, keep the reference
    missing = {
        pid
        for ind in ped.individuals.values()
        for pid in (ind.father_id, ind.mother_id)
        if pid and pid not in ped.individuals
    }
    if missing:
        logger.warning(
            "%s: %d referenced parent(s) not present as individuals (e.g. %s)",
            path, len(missing), sorted(missing)[0],
        )
    _check_parent_sexes(ped, path)
    logger.info(
        "Pedigree %s: %d individuals, %d families, %d trios",
        Path(path).name, len(ped.individuals), len(ped.families), len(ped.trios()),
    )
    return ped


def _check_parent_sexes(ped: Pedigree, path) -> None:
    """Warn about fathers of female sex and mothers of male sex (swapped columns, or
    a sex typo): kept as written, since the pedigree cannot say which is wrong."""
    fathers = {i.father_id for i in ped.individuals.values() if i.father_id}
    mothers = {i.mother_id for i in ped.individuals.values() if i.mother_id}
    for role, ids, wrong in (("father", fathers, 2), ("mother", mothers, 1)):
        bad = sorted(p for p in ids if ped.sex_of(p) == wrong)
        if bad:
            logger.warning("%s: %d %s(s) of %s sex in the pedigree (e.g. %s): check the "
                           "parent columns and the sex", path, len(bad), role,
                           "female" if wrong == 2 else "male", bad[0])
    both = sorted(fathers & mothers)
    if both:
        logger.warning("%s: %d sample(s) both a father and a mother (e.g. %s)", path, len(both), both[0])
