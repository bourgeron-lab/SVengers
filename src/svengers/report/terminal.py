"""Terminal (chromosome-end) losses: row flags and the report section."""

from __future__ import annotations

from pathlib import Path

from ..ped import Pedigree
from .figures import _table


def terminal_flags(losses: list[dict], e: dict) -> list[str]:
    """The mechanism of the carrier's terminal loss this DEL row belongs to
    (`svengers bnd`: translocation, inv-dup, healed telomere)."""
    if e.get("svtype", "DEL") != "DEL":
        return []
    return [f"perte terminale : {t['label']}" for t in losses
            if t["contig"] == e["contig"] and min(t["end"], e["end"]) - max(t["start"], e["pos"] - 1) > 0]


def _terminal_losses(run_dir: Path, samples: list[str], pedigree: Pedigree | None,
                     lengths: dict[str, int], bnd_dir: str | Path | None = None,
                     ) -> tuple[dict[str, list[dict]], str]:
    """Per sample, its terminal losses with a one-line mechanism (family-page
    alerts), and the cohort section. A translocation or inv-dup junction also
    found in a parent marks that parent a balanced carrier."""
    from ..bnd import junction_carriers, loss_carriers, read_terminal, read_tsv, terminal_label

    parents = {i.sample_id: [p for p in (i.father_id, i.mother_id) if p]
               for i in (pedigree.individuals.values() if pedigree else [])}
    bnd_cache: dict[str, list[dict]] = {}

    def path_of(s, suffix):
        return (Path(bnd_dir) / f"{s}.{suffix}" if bnd_dir
                else run_dir / "samples" / s / f"{s}.{suffix}")

    def bnds_of(s):
        if s not in bnd_cache:
            p = path_of(s, "bnd.tsv")
            bnd_cache[s] = read_tsv(p) if p.exists() else []
        return bnd_cache[s]

    terminal_cache: dict[str, list[dict]] = {}

    def terminal_of(s):
        if s not in terminal_cache:
            p = path_of(s, "terminal.tsv")
            terminal_cache[s] = read_terminal(p) if p.exists() else []
        return terminal_cache[s]

    by_sample: dict[str, list[dict]] = {}
    rows, scanned = [], False
    for s in samples:
        if not path_of(s, "terminal.tsv").exists():
            continue
        scanned = True
        for t in terminal_of(s):
            carriers = junction_carriers(t, {q: bnds_of(q) for q in parents.get(s, [])}, lengths)
            inherited = loss_carriers(t, {q: terminal_of(q) for q in parents.get(s, [])})
            label = terminal_label(t, carriers, inherited)
            by_sample.setdefault(s, []).append({"contig": t["contig"], "start": t["start"],
                                                "end": t["end"], "label": label})
            evidence = (f"{t['junction_pe']} paires" if t["junction_pe"] else "")
            if t["telo_clips"]:
                evidence += (", " if evidence else "") + f"{t['telo_clips']} clips TTAGGG"
            rows.append([s, t["contig"], f'{t["start"] / 1e6:.2f}-{min(t["end"], lengths.get(t["contig"], t["end"])) / 1e6:.2f}',
                         "mosaïque" if t["source"] == "mosaic" else "appel", label, evidence or "—"])
    if not scanned:
        return by_sample, "<p>Scan non lancé (<code>svengers bnd --run-dir</code>).</p>"
    if not rows:
        return by_sample, "<p>Aucune perte terminale.</p>"
    rows.sort(key=lambda r: (r[1], r[0]))
    return by_sample, (
        "<p>Délétions ≥ 100 kb atteignant l'extrémité d'un chromosome, et leur mécanisme lu "
        "dans les lectures : jonction avec un autre chromosome (translocation déséquilibrée ; "
        "le gain de l'extrémité partenaire la confirme, et la même jonction chez un parent "
        "en fait un porteur équilibré), repli sur le côté conservé (duplication inversée "
        "adjacente, inv-dup), ou répétitions TTAGGG ajoutées à la cassure (télomère "
        "néoformé). Jonctions récurrentes dans la cohorte et loci répétés exclus ; "
        "« héritée de » : un parent porte la même perte.</p>"
        + _table(["échantillon", "chr", "Mb", "source", "mécanisme", "preuves"], rows)
    )
