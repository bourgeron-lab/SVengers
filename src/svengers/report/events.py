"""Per-family events pages and exports (``--family-events``)."""

from __future__ import annotations

import html
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from ..export import qc_row, write_family_export
from ..karyotype import aneuploid_sex_chromosomes
from ..qc import CLIP_RATE_WARN, WAVE_WARN, WAVE_WARN_CORRECTED
from ..sexes import site_mode
from .assets import _EVENTS_CSS, _EVENTS_JS
from .cohortvcf import site_copies
from .collapse import _reannotate, collapse_events
from .denovo import denovo_alerts
from .depth import REFINE_MAX_WAVE, _DepthCache, refine_bounds
from .genes import _impact_points
from .labels import _inherit_fr, carries, gt_text
from .mosaic import constitutional_events, fold_mosaic_fragments, mosaic_events, mosaic_flags
from .owncalls import (
    _cohort_site_pass,
    _site_index,
    own_call_detail,
    own_call_index,
    own_call_status,
    own_span,
)
from .samples import BIG_CNV_WARN, big_cnv_counts, row_wave_score
from .subthreshold import SubCalls, subthreshold_events
from .terminal import terminal_flags


class _FamilySpill:
    """Buffered per-family append-only TSV spill files.

    The events pass is site-major (one sweep over the genotype matrices) but
    the pages are per family; holding every family's rows in memory scales
    with families x carried sites (~15M rows on dataset_paper), so rows are
    spilled to one file per family and re-read family by family at assembly.
    """

    def __init__(self, root: Path, flush_at: int = 500_000):
        self.root = root
        self.root.mkdir(parents=True, exist_ok=True)
        self.buf: dict[str, list[str]] = defaultdict(list)
        self.n = 0
        self.flush_at = flush_at

    def add(self, fid: str, line: str) -> None:
        self.buf[fid].append(line)
        self.n += 1
        if self.n >= self.flush_at:
            self.flush()

    def flush(self) -> None:
        for fid, lines in self.buf.items():
            with open(self.root / f"{fid}.tsv", "a") as fh:
                fh.write("\n".join(lines) + "\n")
        self.buf.clear()
        self.n = 0

    def read(self, fid: str) -> list[list[str]]:
        path = self.root / f"{fid}.tsv"
        if fid in self.buf or not path.exists():
            self.flush()
        if not path.exists():
            return []
        return [line.split("\t") for line in path.read_text().splitlines()]

    def cleanup(self) -> None:
        import shutil

        shutil.rmtree(self.root, ignore_errors=True)


_EVENTS_MAX_MEMBERS = 20  # no events page for catch-all pseudo-families
# non-PASS sites of the family export (with --events-pass-only): most of them
# are carried by over half the cohort (dataset_paper: 167k of 190k non-PASS
# sites, 33x the carriers of the PASS sites), reference artifacts of no
# clinical use; at <= 20 % the export grows by 7 % (2,868 sites)
EXPORT_NONPASS_MAX_CF = 0.20


def _events_link(fid: str, n_members: int) -> str:
    """The family summary's link to its events page — or why there is none:
    dataset_paper's 38-member pedigree got a link to a page never written."""
    if n_members > _EVENTS_MAX_MEMBERS:
        return (f" · pas de page d'événements : {n_members} membres "
                f"(au-delà de {_EVENTS_MAX_MEMBERS} par page)")
    return (f' · <a href="families/{html.escape(fid)}/events.html">'
            f"tous les événements (filtres chr/type)</a>")


# the page writer of the running _write_all_family_events, reached by its
# forked workers (a closure over the genotype matrices: shared, not pickled)
_FAMILY_PAGE = None


def _run_family_page(fid: str) -> int:
    return _FAMILY_PAGE(fid)


def _write_all_family_events(
    run_dir: Path,
    families: dict[str, list[str]],
    samples: list[str],
    sites: list[dict],
    nalt_m,
    gq_m,
    cn_m,
    genes_fn,
    impact_fn,
    inh_spill: _FamilySpill,
    pass_only: bool = False,
    segdup_iv=None,
    lcr_iv=None,
    collapse: bool = True,
    min_carrier_gq: int = 20,
    sample_qc: dict[str, list[str]] | None = None,
    wave_scores: dict[str, float | None] | None = None,
    wave_by_contig: dict[str, dict] | None = None,
    wave_warn: dict[str, float] | None = None,
    mosaic_by_sample: dict[str, list[dict]] | None = None,
    terminal_by_sample: dict[str, list[dict]] | None = None,
    subthreshold: SubCalls | None = None,
    denovo_families: dict[str, int] | None = None,
    low_quality_prefixes: tuple[str, ...] = (),
    jobs: int = 1,
    gene_lists_fn=None,
    export: bool = True,
    sample_info: dict[str, dict] | None = None,
    export_meta: dict | None = None,
    export_nonpass_max_cf: float = EXPORT_NONPASS_MAX_CF,
    ploidy: dict | None = None,
) -> int:
    """families/<FID>/events.html for every family, in ONE sweep of the
    genotype matrices (no per-family rescan of the cohort VCF — that was the
    36 h trap on 1207-family cohorts). Returns the number of pages written.

    With ``pass_only`` the page holds PASS sites only, and the family export
    also the non-PASS sites carried by at most ``export_nonpass_max_cf`` of
    the cohort (see EXPORT_NONPASS_MAX_CF).

    ``ploidy`` ({sample: SamplePloidy}, cohort_ploidy) gives each member's copies
    at a site: a genotype with one copy shows haploid (``1``), as in the VCFs.

    The pages are independent: with ``jobs`` > 1 forked workers write them
    (own calls, depth bounds and collapsing were ~40 % of the report on one
    core)."""
    sample_idx = {s: i for i, s in enumerate(samples)}
    fam_members: dict[str, list[tuple[str, int]]] = {
        fid: [(m, sample_idx[m]) for m in members if m in sample_idx]
        for fid, members in families.items()
        if 0 < len(members) <= _EVENTS_MAX_MEMBERS
    }
    # sample column -> family, for the carriers->families hop
    fam_of_col = np.full(len(samples), -1, np.int32)
    fids = sorted(fam_members)
    for k, fid in enumerate(fids):
        for _, i in fam_members[fid]:
            fam_of_col[i] = k

    ploidy = ploidy or {}
    ev_spill = _FamilySpill(run_dir / "families" / ".events_tmp")
    depth = _DepthCache(run_dir)
    for site in sites:
        if pass_only and site["filter"] != "PASS" and not (
                export and site.get("carrier_frac") is not None
                and 0 < site["carrier_frac"] <= export_nonpass_max_cf):
            continue
        idx = site["idx"]
        # a carrier is a confident carrier: re-genotyping emits GT>0 with a
        # low GQ far too readily, and the trio signal says so plainly —
        # apparent de novo rate (a genotype-error proxy) on PMS is 16.7% for
        # DEL carriers at GQ<20 against 0.8% at GQ>=20, 13.9% vs 1.9% for DUP.
        carrier_cols = np.nonzero((nalt_m[idx] > 0) & (gq_m[idx] >= min_carrier_gq))[0]
        if not len(carrier_cols):
            continue
        fam_ks = np.unique(fam_of_col[carrier_cols])
        fam_ks = fam_ks[fam_ks >= 0]
        if not len(fam_ks):
            continue
        genes = genes_fn(site["contig"], site["start"], site["end"])
        impact = impact_fn(site["contig"], site["start"], site["end"], site["svtype"])[1]
        def _num(v, fmt):
            return "" if v is None else format(float(v), fmt)
        # support du portage : le CN re-génotypé d'un porteur confirme-t-il le
        # type ? Mesuré sur les 77 trios PMS, le taux de de novo apparent (proxy
        # d'erreur de génotypage) tombe de 0,8 % à 0,3 % pour les DEL et de
        # 1,9 % à 0,3 % pour les DUP quand le CN est cohérent — mais la relecture
        # IGV montre que l'exiger coûte de vrais événements, d'où une colonne et
        # non un filtre par défaut.
        def _cn_ok(cn_val, copies=2, site=site):
            if cn_m is None or cn_val < 0 or copies <= 0:
                return False
            # against the carrier's own copies: a man's chrX deletion is CN 0
            return cn_val < copies if site["svtype"] == "DEL" else cn_val > copies
        def _ovl(iv, site=site):
            return "" if iv is None else f"{iv.overlap_fraction(site['contig'], site['start'], site['end']):.2f}"
        base = "\t".join([
            site["id"] or "", site["contig"], str(site["start"] + 1), str(site["end"]),
            site["svtype"], str(site["size"]), site["filter"], site["rescue"],
            genes, impact,
            _num(site.get("sqmax"), ".1f"), _num(site.get("carrier_frac"), ".3f"),
            _num(site.get("ref_carrier_frac"), ".3f"),
            _ovl(lcr_iv), _ovl(segdup_iv),
        ])
        mode = site_mode(site["contig"], site["start"], site["end"])
        for k in fam_ks:
            fid = fids[int(k)]
            strong = any(
                nalt_m[idx, i] > 0 and gq_m[idx, i] >= min_carrier_gq
                and _cn_ok(int(cn_m[idx, i]) if cn_m is not None else -1,
                           site_copies(ploidy, m, mode))
                for m, i in fam_members[fid]
            )
            cells = "\t".join(
                f"{gt_text(int(nalt_m[idx, i]), site_copies(ploidy, m, mode))}:{gq_m[idx, i]}:"
                + ("" if cn_m is None or cn_m[idx, i] < 0 else str(int(cn_m[idx, i])))
                for m, i in fam_members[fid]
            )
            # an inversion changes no copy number: no support to read from it
            support = "" if site["svtype"] == "INV" else "fort" if strong else "faible"
            ev_spill.add(fid, base + "\t" + support + "\t" + cells)
    ev_spill.flush()

    site_idx = _site_index(sites)
    site_by_id = {s["id"]: s for s in sites if s.get("id")}

    def _family_page(fid: str) -> int:
        rows = ev_spill.read(fid)
        if not rows and not any((subthreshold is not None and m in subthreshold)
                                or m in (mosaic_by_sample or {})
                                for m, _ in fam_members[fid]):
            return 0
        inherit: dict[str, list[tuple[str, str]]] = defaultdict(list)
        inh_by: dict[str, dict[str, list[tuple[str, str]]]] = defaultdict(dict)
        for site_id, child, inh, *dnq in inh_spill.read(fid):
            inherit[site_id].append((child, inh))
            inh_by[site_id].setdefault(child, []).append((inh, dnq[0] if dnq else ""))
        members = [m for m, _ in fam_members[fid]]
        events = []
        for r in rows:
            site_id = r[0]
            inh = inherit.get(site_id, [])
            inh_s = " · ".join(
                f"{_inherit_fr(v)} ({c[-3:]})" for c, v in inh
            ) if len(inh) > 1 else (_inherit_fr(inh[0][1]) if inh else "")
            gts, carriers = [], []
            for m, cell in zip(members, r[16:], strict=False):
                gt_s, gq, cn = cell.split(":")
                gts.append((gt_s, gq, cn))
                if carries(gt_s) and int(gq or 0) >= min_carrier_gq:
                    carriers.append(m)
            events.append({
                "id": site_id,
                "contig": r[1], "pos": int(r[2]), "end": int(r[3]), "svtype": r[4],
                "size": int(r[5]), "filter": r[6], "rescue": r[7], "genes": r[8],
                "impact": r[9], "sqmax": r[10], "cfrac": r[11], "refcf": r[12],
                "lcr": r[13], "segdup": r[14], "support": r[15],
                "inherit": inh_s, "carriers": carriers, "gt": gts,
                "_inh_by": inh_by.get(site_id, {}),
            })
        own_details: dict = {}
        own_idx = own_call_index(run_dir, members, own_details if export else None)
        own_idx = {
            k: [(op, oe, ok, who,
                 _cohort_site_pass(site_idx, k[0], op, oe, k[1]) if ok else None)
                for op, oe, ok, who in v]
            for k, v in own_idx.items()
        }
        for e in events:
            e["own"] = own_call_status(own_idx, e["contig"], e["pos"], e["end"], e["svtype"])
            span = own_span(own_idx, e["contig"], e["pos"], e["end"], e["svtype"],
                            set(e["carriers"]))
            if span is not None and span != (e["pos"], e["end"]):
                e["pos"], e["end"] = span
                e["size"] = e["end"] - e["pos"]
                _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
        # non-PASS sites swept for the export only: kept apart, so the page
        # and its collapsing stay those of the PASS sites
        hidden = [e for e in events if pass_only and e["filter"] != "PASS"]
        if hidden:
            events = [e for e in events if e["filter"] == "PASS"]
            if collapse:
                hidden = collapse_events(hidden, genes_fn, impact_fn, segdup_iv, lcr_iv)
        if collapse:
            events = collapse_events(events, genes_fn, impact_fn, segdup_iv, lcr_iv)
        events += mosaic_events(members, mosaic_by_sample or {}, genes_fn, impact_fn,
                                segdup_iv, lcr_iv)
        sub_masked: dict[str, int] = {}
        if subthreshold:
            # IGV review (2026-10-13): sub-threshold rows were true 1/10 on old
            # IP genomes and 1/13 on wavy ones, 15/28 elsewhere
            skip = {m for m in members
                    if (low_quality_prefixes and m.startswith(tuple(low_quality_prefixes)))
                    or ((wave_scores or {}).get(m) or -1.0) >= (wave_warn or {}).get(m, WAVE_WARN)}
            sex_aneu = {m: aneuploid_sex_chromosomes(k) for m in members
                        if (k := ((sample_info or {}).get(m) or {}).get("karyotype"))}
            sub_rows, sub_masked = subthreshold_events(members, subthreshold, events,
                                                       genes_fn, impact_fn, segdup_iv, lcr_iv,
                                                       skip=skip, sex_aneuploid=sex_aneu,
                                                       ploidy=ploidy)
            events += sub_rows
        if not events:
            return 0
        # large rows: bounds set on the carriers' depth (refine_bounds), then
        # rows that now cover the same event are merged again
        depth.clear()
        for e in events + hidden:
            if e.get("own") == "mosaïque" or not e["carriers"]:
                continue
            span = refine_bounds(depth, e["contig"], e["pos"], e["end"], e["svtype"],
                                 e["carriers"], [m for m in members if m not in e["carriers"]])
            if span is not None:
                e["pos"], e["end"] = span
                e["size"] = e["end"] - e["pos"]
                _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
        plain = [e for e in events if not e.get("sub") and e.get("own") != "mosaïque"]
        others_rows = [e for e in events if e.get("sub") or e.get("own") == "mosaïque"]
        if collapse:
            plain = collapse_events(plain, genes_fn, impact_fn, segdup_iv, lcr_iv)
            if hidden:
                hidden = collapse_events(hidden, genes_fn, impact_fn, segdup_iv, lcr_iv)
        events = plain + [
            e for e in others_rows
            if not e.get("sub") or not any(
                p["contig"] == e["contig"] and p["svtype"] == e["svtype"]
                and min(p["end"], e["end"]) - max(p["pos"], e["pos"])
                > 0.5 * max(p["end"] - p["pos"], e["end"] - e["pos"])
                for p in plain)
        ]
        events += constitutional_events(members, mosaic_by_sample or {}, events,
                                        genes_fn, impact_fn, segdup_iv, lcr_iv)
        events = fold_mosaic_fragments(events, depth)
        # a non-PASS site the page already shows as a sub-threshold, mosaic
        # or chromosomal row is not exported twice
        hidden = [h for h in hidden if not any(
            (e.get("sub") or e.get("own") in ("mosaïque", "chromosomique"))
            and e["contig"] == h["contig"] and e["svtype"] == h["svtype"]
            and min(e["end"], h["end"]) - max(e["pos"], h["pos"])
            > 0.5 * max(e["end"] - e["pos"], h["end"] - h["pos"])
            for e in events)]
        big = big_cnv_counts(events)
        for e in events + hidden:
            alerts = []
            for m in e["carriers"]:
                fl = []
                w = row_wave_score((wave_by_contig or {}).get(m),
                                   (wave_scores or {}).get(m), e["contig"])
                if w is not None and w >= (wave_warn or {}).get(m, WAVE_WARN):
                    fl.append(f"wave {w:.3f}")
                fl += (sample_qc or {}).get(m, [])
                if big[m] >= BIG_CNV_WARN:
                    fl.append(f"grands CNV {big[m]}")
                fl += mosaic_flags((mosaic_by_sample or {}).get(m, []), e)
                fl += terminal_flags((terminal_by_sample or {}).get(m, []), e)
                if sub_masked.get(m):
                    fl.append(f"sous le seuil NDD {sub_masked[m]} masqués")
                if fl:
                    alerts.append(f"{m[-3:]} {', '.join(fl)}")
            if "de novo" in (e.get("inherit") or ""):
                ids = [e.get("id")] + list(e.get("_ids") or [])
                n_fam = max((denovo_families or {}).get(i, 0) for i in ids)
                alerts += denovo_alerts(e["size"], n_fam)
            e["qc"] = " · ".join(alerts)
        if export:
            for e in events + hidden:
                if e.get("own") not in ("mosaïque", "chromosomique"):
                    e["own_by"] = {m: own_call_detail(own_details, m, e["contig"], e["pos"],
                                                      e["end"], e["svtype"])
                                   for m in members}
        fam_dir = run_dir / "families" / fid
        fam_dir.mkdir(parents=True, exist_ok=True)
        _write_events_page(fam_dir / "events.html", f"Famille {fid}", members, events)
        if export:
            qc_rows = []
            for m in members:
                info = dict((sample_info or {}).get(m, {}))
                codes = list(info.get("flags") or [])
                text = list((sample_qc or {}).get(m, []))
                w = (wave_scores or {}).get(m)
                if w is not None and w >= (wave_warn or {}).get(m, WAVE_WARN):
                    codes.append("wavy")
                    text.append(f"wave {w:.3f}")
                c = info.get("clip_rate")
                if c is not None and c >= CLIP_RATE_WARN:
                    codes.append("junction_dense")
                    text.append(f"jonctions {c:.0f} clips/Mb/x")
                if big[m] >= BIG_CNV_WARN:
                    codes.append("big_cnv")
                    text.append(f"grands CNV {big[m]}")
                if any(g["mosaic"] for g in (mosaic_by_sample or {}).get(m, [])):
                    codes.append("mosaic")
                if sub_masked.get(m):
                    codes.append("subthreshold_masked")
                    text.append(f"sous le seuil NDD {sub_masked[m]} masqués")
                info["flags"] = codes
                qc_rows.append(qc_row(m, info, text))
            write_family_export(fam_dir, fid, members, events + hidden, gene_lists_fn, qc_rows,
                                export_meta, site_by_id)
        return 1

    from ..parallel import pmap

    global _FAMILY_PAGE
    _FAMILY_PAGE = _family_page
    try:
        n_pages = sum(pmap(_run_family_page, fids, jobs))
    finally:
        _FAMILY_PAGE = None
    ev_spill.cleanup()
    return n_pages


def _write_events_page(
    out_file: Path, title: str, members: list[str], events: list[dict]
) -> None:
    """One interactive HTML page listing every DEL/DUP of a family workspace:
    chromosome and type selectors plus a PASS-only toggle filter the table
    client-side (no server, opens from disk). Genes/impact and per-member
    GT:GQ:SQ on each row.

    ``events`` rows: id, contig, pos (1-based), end, svtype, size, filter,
    rescue, genes, impact, inherit, carriers (list), gt (list of (GT, GQ, SQ)
    per member). Each row also carries an IGV button (locus sent to a running
    IGV desktop on its batch port) and a manual vrai/faux/incertain choice,
    remembered in the browser and exportable as TSV.
    """
    by_chr: dict[str, int] = Counter(e["contig"] for e in events)
    contigs = sorted(by_chr, key=lambda c: (len(c), c))
    n_del = sum(1 for e in events if e["svtype"] == "DEL")
    n_dup = sum(1 for e in events if e["svtype"] == "DUP")
    n_inv = sum(1 for e in events if e["svtype"] == "INV")

    chr_opts = '<option value="all">tous</option>' + "".join(
        f'<option value="{html.escape(c)}">{html.escape(c)} ({by_chr[c]})</option>'
        for c in contigs
    )
    head = (
        "<tr><th>chr</th><th>pos</th><th>end</th><th>type</th><th>taille</th><th>FILTER</th>"
        "<th>rescue</th><th>SQmax</th><th>% port.</th><th>fréq. réf.</th>"
        "<th>LCR</th><th>segdup</th><th>sites</th><th data-key=\"own\">appel propre</th><th data-key=\"support\">support</th>"
        "<th>gènes</th><th data-key=\"impact\">impact</th><th>héritage</th><th>porteurs</th>"
        '<th data-key="qc">QC porteur</th>'
        '<th>IGV</th><th data-key="val">validation</th>'
        + "".join(f"<th>{html.escape(m[-3:])}</th>" for m in members) + "</tr>"
    )
    rows = []
    for e in sorted(events, key=lambda e: (contigs.index(e["contig"]), e["pos"])):
        is_pass = e["filter"] == "PASS"
        cls = e["svtype"].lower() + ("" if is_pass else " nopass")
        site = str(e.get("id") or f"{e['contig']}:{e['pos']}-{e['end']}")
        pad = max(500, round(e["size"] * 0.2))
        gt_cells = "".join(
            f'<td class="c">{html.escape(gt)}<span class="muted">:{gq}:{sq}</span></td>'
            for gt, gq, sq in e["gt"]
        )
        rows.append(
            f'<tr class="{cls}" data-chr="{html.escape(e["contig"])}" data-pos="{e["pos"]}" '
            f'data-end="{e["end"]}" data-size="{e["size"]}" data-site="{html.escape(site)}" '
            f'data-type="{e["svtype"]}" data-pass="{1 if is_pass else 0}" '
            f'data-sub="{1 if e.get("sub") else 0}" '
            f'data-own="{html.escape(e.get("own") or "aucun")}" '
            f'data-impact="{_impact_points(e.get("impact") or "")}" '
            f'data-qc="{"alerte" if e.get("qc") else "ok"}" '
            f'data-support="{html.escape(e.get("support") or "faible")}">'
            f'<td>{html.escape(e["contig"])}</td><td>{e["pos"]:,}</td><td>{e["end"]:,}</td>'
            f'<td class="t">{e["svtype"]}</td><td>{e["size"]:,}</td>'
            f'<td>{html.escape(e["filter"])}</td><td>{html.escape(e["rescue"])}</td>'
            f'<td>{html.escape(str(e.get("sqmax") or ""))}</td>'
            f'<td>{html.escape(str(e.get("cfrac") or ""))}</td>'
            f'<td>{html.escape(str(e.get("refcf") or ""))}</td>'
            f'<td>{html.escape(str(e.get("lcr") or ""))}</td>'
            f'<td>{html.escape(str(e.get("segdup") or ""))}</td>'
            f'<td title="{html.escape(" ".join(e.get("_ids", [])))}">{e.get("n_sites", 1)}</td>'
            f'<td>{html.escape(e.get("own") or "—")}</td>'
            f'<td>{html.escape(e.get("support") or "—")}</td>'
            f'<td class="g">{html.escape(e["genes"] or "—")}</td>'
            f'<td class="g">{html.escape(e["impact"])}</td>'
            f'<td class="g">{html.escape(e.get("inherit") or "—")}</td>'
            f'<td class="c">{",".join(m[-3:] for m in e["carriers"]) or "—"}</td>'
            + (f'<td class="c qcw">⚠ {html.escape(e["qc"])}</td>' if e.get("qc")
               else '<td class="c">—</td>')
            + f'<td><a class="igv" target="igv" title="Ouvrir dans IGV desktop (port 60151, ±20 %)" '
            f'href="http://localhost:60151/goto?locus={html.escape(e["contig"])}:{max(1, e["pos"] - pad)}-{e["end"] + pad}">IGV</a></td>'
            f'<td class="val"><label><input type="checkbox" class="v-true"> vrai</label> '
            f'<label><input type="checkbox" class="v-false"> faux</label> '
            f'<label><input type="checkbox" class="v-unsure"> incertain</label></td>{gt_cells}</tr>'
        )
    out_file.write_text(
        # without the charset a page opened from disk is decoded as
        # windows-1252 by Chrome ("filtrÃ©", "â€”" everywhere)
        f'<!doctype html><meta charset="utf-8"><title>{html.escape(title)} — événements</title>'
        f"<style>{_EVENTS_CSS}</style><h1>{html.escape(title)} — "
        f"{n_del} DEL + {n_dup} DUP + {n_inv} INV</h1>"
        f'<div class="bar">'
        f'<label>chromosome <select id="chr">{chr_opts}</select></label>'
        f'<label>type <select id="type"><option value="all">tous</option>'
        f'<option>DEL</option><option>DUP</option><option>INV</option></select></label>'
        f'<label>appel propre <select id="own">'
        f'<option value="any" selected>avec appel propre</option>'
        f'<option value="all">tous</option><option value="PASS">PASS seulement</option>'
        f'<option value="aucun">sans appel propre</option></select></label>'
        f'<label>support <select id="sup"><option value="all">tous</option>'
        f'<option value="fort">fort (CN cohérent)</option></select></label>'
        f'<label>QC porteur <select id="qc"><option value="all">tous</option>'
        f'<option value="ok">sans alerte</option><option value="alerte">avec alerte</option>'
        f'</select></label>'
        f'<label>validation <select id="val"><option value="all">toutes</option>'
        f'<option value="none">non validé</option><option value="true">vrai</option>'
        f'<option value="false">faux</option><option value="unsure">incertain</option></select></label>'
        f'<label><input type="checkbox" id="pass" checked> PASS uniquement</label>'
        f'<label><input type="checkbox" id="sub" checked> + sous le seuil (gènes NDD)</label>'
        f'<span class="muted"><b id="count"></b> lignes</span>'
        f'<button id="export" type="button">Exporter validations (TSV)</button>'
        f'<label class="muted">Importer <input type="file" id="import" accept=".tsv,.txt"></label></div>'
        f'<p class="muted">GT<span class="muted">:GQ:CN</span> par membre (suffixe du '
        f'barcode ; ordre : {html.escape(", ".join(members))}). Lignes grisées = non-PASS. '
        f'Porteur = génotype alternatif avec GQ suffisant (les génotypes moins sûrs restent '
        f'affichés mais ne comptent pas comme porteurs). Support « fort » = le CN re-génotypé '
        f"d'un porteur confirme le type (sur les trios PMS, taux de de novo apparent 0,3 % contre "
        f'0,8 % pour les DEL et 1,9 % pour les DUP sans cette condition) ; ce n\'est pas un filtre '
        f'par défaut car la relecture IGV montre qu\'il écarte aussi de vrais événements. '
        f'SQmax = meilleur SQ par échantillon au merge ; % port. = fraction de porteurs dans ce run ; '
        f'fréq. réf. = fraction de porteurs du site correspondant dans la cohorte de référence (--known-sites) ; '
        f'LCR / segdup = fraction du site chevauchant ces masques ; sites = nombre de sites cohorte '
        f'fusionnés dans la ligne (les points de cassure diffèrent d\'un patient à l\'autre, '
        f'survolez pour les identifiants) ; appel propre = un membre a-t-il son propre appel à ce '
        f'locus, ou le portage vient-il seulement du re-génotypage de cohorte (sur PMS, 80 % des '
        f'événements sont dans ce dernier cas et la relecture IGV les a tous jugés faux). '
        f'QC porteur = alertes QC de chaque porteur : wave au-delà du seuil (calculé sans le '
        f'chromosome de la ligne, qu\'un grand CNV fait osciller à lui seul), charge de sites PASS '
        f'≥ 5× la médiane de la cohorte, nombre de candidats de novo au-delà du garde-fou, ou '
        f'« grands CNV » : au moins 3 événements ≥ 1 Mb avec appel propre PASS chez ce porteur '
        f'(médiane de dataset_paper 0, p99 1), ou « mosaïque » : le porteur a un segment chromosomique '
        f'à nombre de copies fractionnaire confirmé par la BAF (svengers mosaic) — '
        f'un événement porté par un génome techniquement atypique est à relire avant d\'y croire, '
        f'quel que soit son impact. Sous le seuil (rescue « SOUS-SEUIL NDD ») = appel propre '
        f'rejeté par le seul score SQ, avec un CN franc (DEL CN ≤ 1, DUP CN ≥ 3, GQ ≥ 90, ≥ 1 kb), '
        f'touchant un gène NDD établi (impact ≥ 0,90) et absent de tout génome hors de la famille '
        f'; « SOUS-SEUIL GRANDE DUP » = duplications de même nature d\'au moins 100 kb une fois '
        f'leurs morceaux joints (écart ≤ 10 % de l\'étendue, ≤ 1 Mb), quels que soient leurs gènes, '
        f'hors chromosome sexuel d\'un caryotype atypique (relecture IGV v5 : 12 vraies sur 15) '
        f': une liste à relire dans IGV, pas des appels validés '
        f'(case « + sous le seuil » pour les masquer). Au-delà de 3 par génome, le génome est '
        f'jugé bruité : ses lignes sont masquées et ses autres lignes portent l\'alerte '
        f'« sous le seuil NDD n masqués ». Pas de ligne sous le seuil pour les génomes ondulés '
        f'(wave ≥ {WAVE_WARN}, ou {WAVE_WARN_CORRECTED:g} après correction des waves) ni pour les génomes anciens de moindre qualité (préfixes de barcode '
        f'configurés, IP au GHFC) : relecture IGV du 13/10, 1 vraie sur 10 chez les IP et 1 sur '
        f'13 chez les ondulés, contre 15 sur 28 ailleurs. Alertes de novo : « de novo < 1 kb » et '
        f'« de novo récurrent (n familles) » sous 10 kb — les 7 faux de novo de la relecture, '
        f'aucun des 56 vrais. Bornes des délétions d\'au moins 50 kb : ajustées sur la profondeur '
        f'des porteurs, comparée à celle des autres membres de la famille, comme on le fait à '
        f'l\'œil dans IGV (relecture du 13/10 : erreur au début de 0,5 Mb en médiane ramenée à '
        f'2 kb) ; pas pour les duplications ni sur les génomes très ondulés (wave ≥ {REFINE_MAX_WAVE}), '
        f'où la seconde relecture l\'a trouvé juste une fois sur deux. Les fragments d\'une mosaïque '
        f'(même porteur seul, dans le segment, au même niveau de copie) sont regroupés dans sa ligne '
        f'(colonne sites) ; un événement plus profond à l\'intérieur reste une ligne à part. '
        f'Rescue « CHROMOSOMIQUE » = gain ou perte d\'au moins 3 Mb à un nombre de copies entier '
        f'(aneuploïdie, bras, grande région), confirmé par la BAF (svengers mosaic) et qu\'aucun '
        f'appel PASS ne couvrait : à confirmer par caryotype ou ACPA. '
        f'Le lien IGV envoie le locus (±20 %) à un IGV desktop ouvert sur cette machine '
        f'(View → Preferences → Advanced → « Enable port » 60151, CRAM de la famille chargés) ; '
        f'un onglet « OK » peut s\'ouvrir la première fois. Les cases vrai/faux/incertain sont '
        f'mémorisées dans ce navigateur et exportables en TSV (colonne <code>validation</code>).</p>'
        # the header must live in <thead>: a loose <tr> lands in an implicit
        # tbody and the filter JS (tbody tr) hides/sorts it like a data row
        f'<table><thead>{head}</thead><tbody>{"".join(rows)}</tbody></table>'
        f"<script>{_EVENTS_JS}</script>"
    )
