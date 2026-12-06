"""Gene overlap and NDD impact scoring of the report rows."""

from __future__ import annotations

import csv
import os
import re
from pathlib import Path

import pysam

from ..clingen import ClinGen, region_points


def _impact_points(label: str) -> float:
    """Leading number of an impact label ("+1.90 — élevé · ..."), 0 if none."""
    m = re.match(r"\s*([+-]?\d+(?:\.\d+)?)", label or "")
    return float(m.group(1)) if m else 0.0


class _GeneIndex:
    """Overlap lookup of genes/exons in a tabix-indexed Ensembl GTF/GFF."""

    def __init__(self, gff_path: str | Path, ndd_tsv: str | Path | None = None,
                 clingen: ClinGen | None = None):
        self._gff_path = str(gff_path)
        self.clingen = clingen
        self._tbx, self._tbx_pid = pysam.TabixFile(self._gff_path), os.getpid()
        self._contigs = set(self._tbx.contigs)
        # GeneTrek gene annotations, keyed by ENSG and by symbol
        self.gt: dict[str, _GeneTrek] = {}
        if ndd_tsv:
            with open(ndd_tsv) as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    g = _GeneTrek.from_row(row)
                    if g is None:
                        continue
                    for key in (row.get("ensg", ""), row.get("hgnc_symbol", "")):
                        if key:
                            self.gt[key] = g

    @property
    def tbx(self) -> pysam.TabixFile:
        """The GFF handle of THIS process: the family pages are written by
        forked workers, and an inherited htslib handle shares its file offset
        with the parent's and the siblings' (concurrent fetches would read
        each other's blocks)."""
        if self._tbx_pid != os.getpid():
            self._tbx, self._tbx_pid = pysam.TabixFile(self._gff_path), os.getpid()
        return self._tbx

    def _hits(self, contig: str, start: int, end: int):
        """[(name, ensg, coding, exon_overlap, gene_start, gene_end)] of genes
        overlapping the site (gene bounds 1-based inclusive, 0 if unknown)."""
        if contig not in self._contigs:
            contig = contig.removeprefix("chr")
            if contig not in self._contigs:
                return []
        genes: dict[str, list] = {}
        try:
            rows = self.tbx.fetch(contig, max(start, 0), end)
        except (ValueError, OSError):
            return []
        for row in rows:
            f = row.split("\t")
            if len(f) < 9 or f[2] not in ("gene", "exon"):
                continue
            gid = re.search(r'gene_id="?([^";.]+)', f[8])
            name = re.search(r'gene_name="?([^";]+)"?', f[8])
            if not gid:
                continue
            g = genes.setdefault(
                gid.group(1),
                [name.group(1) if name else gid.group(1), gid.group(1),
                 "protein_coding" in f[8], False, 0, 0],
            )
            if f[2] == "exon":
                g[3] = True
            else:
                g[4], g[5] = int(f[3]), int(f[4])
                if "protein_coding" in f[8]:
                    g[2] = True
        return list(genes.values())

    def gene_lists(self, contig: str, start: int, end: int):
        """([(name, ensg)] exonic, [(name, ensg)] intronic only): every
        protein-coding gene the span overlaps, in position order, untruncated."""
        hits = sorted((h for h in self._hits(contig, start, end) if h[2]), key=lambda h: h[4])
        return ([(h[0], h[1]) for h in hits if h[3]], [(h[0], h[1]) for h in hits if not h[3]])

    def genes(self, contig: str, start: int, end: int, max_names: int = 6) -> str:
        hits = self._hits(contig, start, end)
        coding = [h[0] for h in hits if h[2]]
        names = coding or [h[0] for h in hits]
        out = ", ".join(names[:max_names])
        if len(names) > max_names:
            out += f" (+{len(names) - max_names})"
        return out

    def impact(self, contig: str, start: int, end: int,
               svtype: str = "DEL") -> tuple[float, str]:
        """(points, label): gene-content score of a CNV, after the ACMG/ClinGen
        CNV scoring rules (Riggs et al. 2020, sections 1-3): the ClinGen
        dosage map when given (regions and genes, see clingen.py), GeneTrek
        for the genes ClinGen has not scored. Not an ACMG classification —
        inheritance and phenotype (sections 4-5) are left to the reader.

        The previous score (0 intergenic / 1 intronic / 2 exonic, +1/+2 for an
        NDD gene) had 5 values and ignored dosage, inheritance mode and the
        type of event: half the coding genome landed on the same level.
        """
        hits = [h for h in self._hits(contig, start, end) if h[2]]  # coding
        if svtype == "INV":
            return self._inversion_impact(hits, start, end)
        dup = svtype == "DUP"
        # ClinGen regions (section 2A/2B), scored like the best gene
        reg_pts, reg_rule, benign = region_points(self.clingen, contig, start, end, dup)
        if not hits and not reg_pts:
            if benign:
                return -1.00, f"-1.00 — bénin · {benign}"
            return -0.60, "-0.60 — aucun gène codant"
        scored = []
        for name, ensg, _coding, exonic, gs, ge in hits:
            g = self.gt.get(ensg) or self.gt.get(name)
            cg = self.clingen.gene(name) if self.clingen else None
            whole = gs > 0 and start < gs and end >= ge
            inside = gs > 0 and start >= gs and end <= ge
            pts, rule, desc = _gene_points(g, dup, whole, exonic, inside, cg)
            scored.append((pts, name, rule, desc))
        if reg_pts:
            scored.append((reg_pts, "", reg_rule, ""))
        scored.sort(key=lambda t: -t[0])
        best_pts, best_name, best_rule, best_desc = scored[0]
        n_coding = sum(1 for h in hits if h[3] or (h[4] > 0 and start < h[4] and end >= h[5]))
        # section 3: number of protein-coding genes (losses 25/35, gains 35/50)
        lo, hi = (35, 50) if dup else (25, 35)
        n_pts = 0.90 if n_coding >= hi else 0.45 if n_coding >= lo else 0.0
        total = round(best_pts + n_pts, 2)
        if benign and best_pts < 0.45:
            # inside a region curated "dosage sensitivity unlikely" (2F, 2C-2D)
            return -1.00, f"-1.00 — bénin · {benign}"
        band = ("élevé" if total >= 0.90 else "modéré" if total >= 0.45
                else "faible" if total >= 0 else "aucun gène codant")
        parts = [f"{total:+.2f} — {band}"]
        if best_pts > 0:
            parts.append(f"{best_rule} {best_name} ({best_desc})" if best_name else best_rule)
        else:
            exonic_any = any(h[3] for h in hits)
            parts.append("exonique" if exonic_any else "intronique")
        others = sum(1 for p, name, *_ in scored[1:] if p >= 0.45 and name)
        if others:
            parts.append(f"+{others} gène{'s' if others > 1 else ''} NDD")
        if n_coding > 1:
            parts.append(f"{n_coding} gènes codants")
        return total, " · ".join(parts)

    def _inversion_impact(self, hits, start: int, end: int) -> tuple[float, str]:
        """(points, label) of an inversion: the coding genes one of its breakpoints
        cuts, a gene with bases on both sides of it. A balanced inversion changes no
        dosage, so the genes inside it, the ClinGen regions and the gene count of
        section 3 score nothing; a cut gene is scored as an intragenic duplication
        (2I): a possible loss of function, 0.45 for an HI 3 or dominant NDD gene,
        0.15 for another scored gene."""
        cut = [h for h in hits if h[4] > 0 and any(h[4] <= b < h[5] for b in (start, end))]
        if not cut:
            return -0.60, "-0.60 — aucun gène coupé"
        scored = []
        for name, ensg, *_rest in cut:
            g = self.gt.get(ensg) or self.gt.get(name)
            cg = self.clingen.gene(name) if self.clingen else None
            pts, _rule, desc = _gene_points(g, True, False, True, True, cg)
            scored.append((pts, name, desc))
        scored.sort(key=lambda t: -t[0])
        total, best_name, best_desc = scored[0]
        band = ("élevé" if total >= 0.90 else "modéré" if total >= 0.45 else "faible")
        parts = [f"{total:+.2f} — {band}"]
        if total > 0:
            parts.append(f"INV coupe {best_name} ({best_desc})")
            others = sum(1 for p, *_ in scored[1:] if p >= 0.45)
            if others:
                parts.append(f"+{others} gène{'s' if others > 1 else ''} NDD")
        else:
            parts.append("coupe " + ", ".join(n for _, n, _ in scored))
        return total, " · ".join(parts)


class _GeneTrek:
    """The GeneTrek columns the impact score reads, for one gene."""

    __slots__ = ("established", "candidate", "dominant", "recessive_only",
                 "constrained", "shet", "loeuf")

    _CANDIDATE_COLS = (
        "candidate_ndd_v5", "sfari_1_20260322", "autism_combined_v7",
        "panelapp_eng_id_20260331", "panelapp_aus_id_20260331",
        "panelapp_eng_epilepsy_20260331", "panelapp_aus_epilepsy_20260331",
        "panelapp_aus_autism_20260331",
    )
    _MODE_COLS = ("inheritance", "inheritance_panelapp_20260617",
                  "inheritance_sysndd_definitive_v0_11_2")

    @classmethod
    def from_row(cls, row: dict):
        def flag(c):
            return row.get(c, "").strip().lower() == "true"

        def num(c):
            try:
                return float(row.get(c, ""))
            except ValueError:
                return None

        g = cls()
        g.established = flag("hc_ndd_v7") or flag("sysndd_definitive_v0_11_2")
        g.candidate = any(flag(c) for c in cls._CANDIDATE_COLS)
        modes = " ".join(row.get(c, "") for c in cls._MODE_COLS).lower()
        g.dominant = "dominant" in modes
        g.recessive_only = "recessive" in modes and not g.dominant
        g.shet, g.loeuf = num("shet_mean"), num("loeuf")
        # haploinsufficiency predictors (ClinGen 2H): s_het or LOEUF
        g.constrained = (flag("is_shet_constrained")
                         or (g.shet is not None and g.shet >= 0.1)
                         or (g.loeuf is not None and g.loeuf < 0.35))
        if not (g.established or g.candidate or g.constrained):
            return None
        return g

    def describe(self) -> str:
        bits = ["NDD établi" if self.established else "NDD candidat" if self.candidate
                else "contraint"]
        if self.dominant:
            bits.append("AD")
        elif self.recessive_only:
            bits.append("AR")
        if self.shet is not None:
            bits.append(f"s_het {self.shet:.2f}")
        elif self.loeuf is not None:
            bits.append(f"LOEUF {self.loeuf:.2f}")
        return ", ".join(bits)


def _gene_points(g, dup: bool, whole: bool, exonic: bool, inside: bool,
                 cg: tuple[int | None, int | None] | None = None) -> tuple[float, str, str]:
    """(points, rule, description) of one coding gene hit by a CNV; see
    _GeneIndex.impact. ``cg``: the gene's ClinGen (HI, TS) scores.

    Losses (section 2): a ClinGen haploinsufficient gene (HI 3), or else an
    established NDD gene with dominant inheritance — complete deletion 1.00
    (2A), exonic 0.90 (2C/2D, 5'/3' not distinguished). Unknown mode 0.45,
    recessive only (or ClinGen HI 30) 0.15 (a heterozygous loss is a carrier
    state). Candidate NDD genes 0.30, 0.45 when also constrained; a
    constrained gene with no NDD evidence 0.15 (2H). Intronic: 0.

    Gains: a complete duplication of a ClinGen triplosensitive gene (TS 3)
    scores 1.00 (2A). Without it, triplosensitivity is unknown (GeneTrek has
    none) and a complete duplication scores 0.15 at most (dominant NDD gene).
    A duplication with both breakpoints inside a gene can disrupt it (2I)
    and is scored as a partial loss: 0.45 for a dominant NDD gene or an HI 3
    gene, 0.15 otherwise.
    """
    hi, ts = cg if cg else (None, None)
    if (g is None and hi not in (3, 30) and ts != 3) or not (whole or exonic):
        return 0.0, "", ""
    desc = g.describe() if g is not None else ""

    def with_clingen(score: str) -> str:
        return f"ClinGen {score}, {desc}" if desc else f"ClinGen {score}"

    if not dup:
        rule = "DEL complète" if whole else "DEL exonique"
        if hi == 3:
            return (1.00 if whole else 0.90), rule, with_clingen("HI 3")
        if g is None:
            return (0.15, rule, with_clingen("HI 30")) if hi == 30 else (0.0, "", "")
        if g.established and g.dominant:
            return (1.00 if whole else 0.90), rule, desc
        if g.established:
            return (0.15 if g.recessive_only else 0.45), rule, desc
        if g.candidate:
            return (0.45 if g.constrained else 0.30), rule, desc
        return 0.15, rule, desc
    if whole and ts == 3:
        return 1.00, "DUP complète", with_clingen("TS 3")
    if inside and exonic and not whole:
        rule = "DUP intragénique"
        if hi == 3:
            return 0.45, rule, with_clingen("HI 3")
        if g is None:
            return 0.0, "", ""
        if g.established and g.dominant:
            return 0.45, rule, desc
        return 0.15, rule, desc
    if whole and g is not None and g.established and g.dominant:
        return 0.15, ("DUP complète (TS non évaluée)" if ts is None
                      else f"DUP complète (TS {ts})"), desc
    return 0.0, "", ""
