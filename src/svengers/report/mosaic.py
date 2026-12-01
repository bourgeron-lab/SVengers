"""Mosaic segments on the family pages: fragment folding, constitutional and
mosaic rows, mosaic flags."""

from __future__ import annotations

import numpy as np

from .collapse import _reannotate

# A clone carrying an arm-level loss comes back from the integer CN-HMM as
# a string of CN 1 fragments; the family page showed them as rows beside the
# mosaic row (second IGV review, 2026-10-14: a clonal genome's 6p, 10q, 12p
# and 17p losses spread over 9 rows). A fragment carried by the mosaic's
# sample alone, lying in the segment and at the segment's copy number, is
# folded into the mosaic row; a deeper event inside it (a constitutional
# deletion within a mosaic one, CN 1.0 inside CN 1.3, also reviewed) stays.
FOLD_MIN_INSIDE = 0.5
FOLD_CN_TOL = 0.25


def fold_mosaic_fragments(events: list[dict], depth=None) -> list[dict]:
    """Rows folded into the mosaic row that contains them (see FOLD_*)."""
    mos = [e for e in events if e.get("own") in ("mosaïque", "chromosomique")]
    if not mos:
        return events
    folded: set[int] = set()
    for m in mos:
        carrier = m["carriers"][0]
        n_in = 0
        for k, e in enumerate(events):
            if (e is m or e.get("own") in ("mosaïque", "chromosomique") or k in folded
                    or e["carriers"] != [carrier] or e["contig"] != m["contig"]
                    or e["svtype"] != m["svtype"]):
                continue
            inside = min(e["end"], m["end"]) - max(e["pos"], m["pos"])
            if inside < FOLD_MIN_INSIDE * max(e["end"] - e["pos"], 1):
                continue
            if depth is not None and m.get("mosaic_cn") is not None:
                t = depth.get(carrier, e["contig"])
                if t is not None:
                    cn, _normal, bs = t
                    x = cn[(e["pos"] - 1) // bs:e["end"] // bs]
                    x = x[np.isfinite(x)]
                    if len(x) and abs(float(np.median(x)) - m["mosaic_cn"]) > FOLD_CN_TOL:
                        continue   # its own level: a distinct event inside the mosaic
            folded.add(k)
            n_in += 1
            m.setdefault("_ids", []).extend([e.get("id")] + list(e.get("_ids") or []))
        if n_in:
            m["n_sites"] = m.get("n_sites", 1) + n_in
            m["inherit"] += f" · {n_in} fragment{'s' if n_in > 1 else ''} regroupé{'s' if n_in > 1 else ''}"
    return [e for k, e in enumerate(events) if k not in folded]


def constitutional_events(members: list[str], mosaic_by_sample: dict[str, list[dict]],
                          shown: list[dict], genes_fn=None, impact_fn=None,
                          segdup_iv=None, lcr_iv=None) -> list[dict]:
    """Family-page rows for the scan's whole-copy segments (aneuploidies,
    arm-level and large constitutional gains or losses) that no PASS row of
    the carrier already covers by half: a trisomy 21 and a trisomy 13 came
    back from the integer HMM as dozens of LowSQ pieces and were on no page.
    A segment the PASS rows do cover (a PMS terminal deletion) keeps the
    calls' bounds, which are finer than the scan's 1 Mb windows."""
    rows = []
    for m in members:
        for g in mosaic_by_sample.get(m, []):
            if g["mosaic"]:
                continue
            pos, end = g["start"] + 1, g["end"]
            covered = sum(
                max(0, min(e["end"], end) - max(e["pos"], pos))
                for e in shown
                if e["contig"] == g["contig"] and e["svtype"] == g["svtype"]
                and e.get("filter") == "PASS" and m in e["carriers"]
                and e.get("own") not in ("mosaïque", "chromosomique")
            )
            if covered >= 0.5 * (end - pos):
                continue
            also = sorted(
                x[-3:] for x in members if x != m and any(
                    h["contig"] == g["contig"] and h["svtype"] == g["svtype"]
                    and min(h["end"], end) - max(h["start"] + 1, pos) > 0.5 * (end - pos)
                    for h in mosaic_by_sample.get(x, []))
            )
            kind = "gain" if g["svtype"] == "DUP" else "perte"
            e = {
                "id": f"chrom_{m}_{g['contig']}_{g['start']}",
                "contig": g["contig"], "pos": pos, "end": end,
                "svtype": g["svtype"], "size": end - g["start"],
                "filter": "PASS", "rescue": "CHROMOSOMIQUE", "genes": "", "impact": "",
                "sqmax": "", "cfrac": "", "refcf": "", "lcr": "", "segdup": "",
                "support": "fort", "own": "chromosomique",
                "inherit": f"{kind} constitutionnel (CN {g['cn']:.2f}, BAF)"
                           + (f" · aussi chez {', '.join(also)}" if also else ""),
                "mosaic_cn": float(g["cn"]),
                "carriers": [m],
                "gt": [("chr", "", f"{g['cn']:.2f}") if x == m else ("—", "", "") for x in members],
                "n_sites": 1, "_ids": [],
            }
            _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
            rows.append(e)
    return rows


def mosaic_events(members: list[str], mosaic_by_sample: dict[str, list[dict]],
                  genes_fn=None, impact_fn=None, segdup_iv=None, lcr_iv=None) -> list[dict]:
    """Family-page rows for the members' mosaic segments (`svengers mosaic`).

    A mosaic loss or gain has no cohort site of its own: the integer CN-HMM
    either fragments it or, close to CN 2, does not call it at all (a PMS
    proband's terminal 22q13 loss at CN 1.62 had no call; it was only in the
    report's mosaic table, so the family page showed nothing there). Each
    segment becomes one row, carried by its sample, visible by default.
    """
    rows = []
    for m in members:
        for g in mosaic_by_sample.get(m, []):
            if not g["mosaic"]:
                continue
            frac = round(100 * g["fraction"])
            e = {
                "id": f"mosaic_{m}_{g['contig']}_{g['start']}",
                "contig": g["contig"], "pos": g["start"] + 1, "end": g["end"],
                "svtype": g["svtype"], "size": g["end"] - g["start"],
                "filter": "PASS", "rescue": "MOSAÏQUE", "genes": "", "impact": "",
                "sqmax": "", "cfrac": "", "refcf": "", "lcr": "", "segdup": "",
                "support": "—", "own": "mosaïque",
                "inherit": f"mosaïque {frac} % (CN {g['cn']:.2f})",
                "mosaic_cn": float(g["cn"]),
                "carriers": [m],
                "gt": [("mos", f"{frac}%", f"{g['cn']:.2f}") if x == m else ("—", "", "")
                       for x in members],
                "n_sites": 1, "_ids": [],
            }
            _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
            rows.append(e)
    return rows


def mosaic_flags(segments: list[dict], e: dict) -> list[str]:
    """Alerts of a carrier with mosaic segments (`svengers mosaic`): the row's
    own segment when the row lies in one, else a sample-level warning.

    A clone present in a fraction of the cells makes the integer CN-HMM emit
    fragments: a dataset_paper parent's 50 Mb 10q loss at CN 1.33 came back
    as 57 CN=1 rows. The row says which mosaic it belongs to."""
    mos = [g for g in segments if g["mosaic"]]
    if not mos:
        return []
    for g in mos:
        if (g["contig"] == e["contig"] and g["svtype"] == e.get("svtype", g["svtype"])
                and min(g["end"], e["end"]) - max(g["start"], e["pos"] - 1) > 0):
            return [f"mosaïque {round(100 * g['fraction'])} % "
                    f"{g['contig']}:{g['start'] / 1e6:.1f}-{g['end'] / 1e6:.1f} Mb"]
    return [f"porteur mosaïque ({len(mos)} segment{'s' if len(mos) > 1 else ''})"]
