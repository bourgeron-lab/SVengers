"""Row re-annotation and the collapse of adjacent pieces of one event (GAP_*)."""

from __future__ import annotations

from collections import defaultdict

from ..export import majority_inheritance
from .labels import _DENOVO_FR


def _reannotate(e: dict, genes_fn=None, impact_fn=None, segdup_iv=None, lcr_iv=None) -> None:
    """Genes, impact and masks of an event whose span changed."""
    start0 = e["pos"] - 1
    if genes_fn is not None:
        e["genes"] = genes_fn(e["contig"], start0, e["end"])
    if impact_fn is not None:
        e["impact"] = impact_fn(e["contig"], start0, e["end"], e["svtype"])[1]
    if lcr_iv is not None:
        e["lcr"] = f"{lcr_iv.overlap_fraction(e['contig'], start0, e['end']):.2f}"
    if segdup_iv is not None:
        e["segdup"] = f"{segdup_iv.overlap_fraction(e['contig'], start0, e['end']):.2f}"


# A fragmented event leaves gaps where the HMM called CN=0 islands or where a
# segment failed a filter. Tolerating a gap proportional to the larger of the
# two neighbours closes them without chaining unrelated calls: measured over
# 25 PMS families it merges 0.9% of rows and the widest span stays 8.7 Mb
# (none above 15 Mb). The absolute cap bounds the worst case.
GAP_ABS = 2_000
GAP_FRAC = 0.02
GAP_MAX = 250_000


def _bridges(a_pos: int, a_end: int, b_pos: int, b_end: int) -> bool:
    """Whether b (starting at or after a) continues event a.

    Overlap always does. A gap is bridged when it is within the tolerance
    (GAP_*) AND the smaller neighbour is at least as long as the gap: a 0.6 kb
    polymorphism 21 kb off a 4.9 Mb deletion is its own event (FAM-10),
    whereas fragments of one event are large.
    """
    gap = b_pos - a_end
    if gap <= 0:
        return True
    tol = min(max(GAP_ABS, int(GAP_FRAC * max(a_end - a_pos, b_end - b_pos))), GAP_MAX)
    return gap <= tol and min(a_end - a_pos, b_end - b_pos) >= gap


def _span(e: dict) -> int:
    return max(1, int(e["end"]) - int(e["pos"]))


def _sized_inh_by(e: dict) -> dict[str, list[tuple]]:
    """The event's per-child (label, dnq) with its length, the vote weight of
    `majority_inheritance` once rows merge."""
    n = _span(e)
    return {c: [(t[0], t[1], t[2] if len(t) > 2 else n) for t in v]
            for c, v in (e.get("_inh_by") or {}).items()}


def collapse_events(events: list[dict], genes_fn=None, impact_fn=None,
                    segdup_iv=None, lcr_iv=None) -> list[dict]:
    """Merge overlapping same-type events carried by exactly the same members.

    A cohort site is one breakpoint cluster, and in a cohort ascertained for a
    locus (Phelan-McDermid: terminal 22q13 deletions of every size) each
    patient's deletion spans many of them, so one biological event shows up as
    a stack of nested rows. Grouping on the exact carrier set keeps genuinely
    different events apart: a de novo deletion in the child stays separate
    from an inherited one the parents also carry, even where they overlap.

    Neighbours separated by a small gap are merged too (see GAP_*): a terminal
    deletion comes back as several intervals with CN=0 islands or filtered
    segments between them — FAM-01's 8.9 Mb 22q13 deletion arrived as
    four pieces split by gaps of 3, 15 and 55 kb.

    Inversions stay one row per site: what an inversion does is at its
    breakpoints, and a merged span has breakpoints none of its sites has.
    """
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for e in events:
        key = (e["contig"], e["svtype"], tuple(sorted(e["carriers"])))
        groups[key + ((id(e),) if e["svtype"] == "INV" else ())].append(e)
    out: list[dict] = []
    for evs in groups.values():
        evs.sort(key=lambda e: (e["pos"], e["end"]))
        cur: dict | None = None
        for e in evs:
            if cur is not None and _bridges(cur["pos"], cur["end"], e["pos"], e["end"]):
                cur["end"] = max(cur["end"], e["end"])
                cur["_ids"].extend(e.get("_ids") or [e["id"]])
                for k in ("sqmax", "cfrac", "refcf"):
                    a, b = cur.get(k) or "", e.get(k) or ""
                    if b and (not a or float(b) > float(a)):
                        cur[k] = b
                if e.get("support") == "fort":
                    cur["support"] = "fort"
                if e.get("own") == "PASS" or (e.get("own") and not cur.get("own")):
                    cur["own"] = e["own"]
                cur["_inh"].append(e.get("inherit") or "")
                cur["_inh_w"].append(_span(e))
                for c, labels in _sized_inh_by(e).items():
                    cur["_inh_by"].setdefault(c, []).extend(labels)
                if e.get("rescue"):
                    cur["rescue"] = e["rescue"]
                continue
            if cur is not None:
                out.append(cur)
            cur = dict(e, _ids=list(e.get("_ids") or [e["id"]]), _inh=[e.get("inherit") or ""],
                       _inh_w=[_span(e)], _inh_by=_sized_inh_by(e))
        if cur is not None:
            out.append(cur)
    # re-annotate merged spans: genes, impact and masks describe the union
    for e in out:
        # inheritance of a merged row: the label that covers most of it, not
        # the concatenation of every variant seen. A terminal deletion picks
        # up a handful of sites a parent also carries, and listing them all
        # buried the fact that the event is de novo; a de novo majority shows
        # the strongest de novo label of the sites (majority_inheritance).
        inh, inh_w = e.pop("_inh", []), e.pop("_inh_w", [])
        labels = [x for x in inh if x]
        if labels:
            top, n = majority_inheritance(inh, _DENOVO_FR, inh_w)
            e["inherit"] = top if n == len(labels) else f"{top} ({n}/{len(labels)})"
        e["n_sites"] = len(e["_ids"])
        e["size"] = e["end"] - e["pos"]
        if e["n_sites"] > 1:
            _reannotate(e, genes_fn, impact_fn, segdup_iv, lcr_iv)
    out.sort(key=lambda e: (e["contig"], e["pos"]))
    return out
