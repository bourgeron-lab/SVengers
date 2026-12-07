"""`svengers genotype`: force-genotype cohort sites in one sample, evidence-store only.

Reads the sites VCF from `svengers merge` and this sample's evidence store —
never the CRAM — and emits one genotype row per site: a binary table
(``<sample>.gt.npz``, one row per site in sites order, see gtable.py) or,
for debugging, the text table (GENOTYPE_COLUMNS). Sample-parallel by
construction: run one job per sample, then assemble with `svengers cohort-filter`.
"""

from __future__ import annotations

import contextlib
import csv
import gzip
import logging
from pathlib import Path

import numpy as np
import pysam

from ..breakpoints.cluster import keep_del_pairs, store_del_pair_bound
from ..config import Config
from ..extract.store import PE_DEL, PE_DUP, SR_LEFT_CLIP, SR_RIGHT_CLIP, EvidenceStore
from ..genotype.clipverify import ContigReference, count_verified
from ..genotype.likelihood import ContigData, Genotyper
from ..genotype.refcounts import Slider, annotate, store_tracks
from ..segment.hmm import fit_sigma0
from ..sexes import apply_par, is_ref_gt, par_copies, par_view, table_gt
from ..variants import SOURCE_BOTH, SOURCE_DEPTH, CNVCall
from ..vcfout import span, spec_coords

logger = logging.getLogger(__name__)

GENOTYPE_COLUMNS = [
    "site_id", "contig", "start", "end", "svtype",
    "sample", "gt", "gq", "cn", "cnq", "rd", "pe", "sr", "cig", "baf_n", "baf_dev",
    "own",  # 1: this sample's own passing call nominated the site (sites.members.tsv.gz)
    "rq",   # reference quality from the likelihood alone (flat prior), for de novo checks
    "pl",   # phred genotype likelihoods 0/0,0/1,1/1 (flat prior; 255: impossible), for
            # the cohort's per-site priors (cohort-filter)
    "srv",  # of the sr clips, those continuing across the deletion (DEL < clip_verify_max_size
            # with a reference; empty: not measured), for cohort-filter's UnverifiedJunction
]

_SR_TOL = 100  # bp tolerance around site breakpoints for SR support


def pl_string(gl: tuple[float, ...]) -> str:
    """Phred-scaled genotype likelihoods "0/0,0/1,1/1" (0 for the best, capped at
    254); a haploid site (0, 1) is written "0/0,255,1/1" (255: impossible)."""
    if not gl:
        return ""
    ph = [min(254, int(round(-10.0 * g / np.log(10.0)))) for g in gl]
    if len(ph) == 2:
        ph = [ph[0], 255, ph[1]]
    return ",".join(str(x) for x in ph)


class StoreGenotyper:
    def __init__(self, store: EvidenceStore, config: Config,
                 rewritten_baf: bool | None = None, one_contig: bool = False):
        self.store = store
        self.config = config
        self.original_baf = not (config.genotype.rewritten_baf if rewritten_baf is None
                                 else rewritten_baf)
        self.genotyper = Genotyper(config.genotype, config.segment.max_cn, site_background=True)
        self.mean_depth = float(store.meta["mean_depth"])
        self.coverage = float(store.meta.get("coverage", self.mean_depth))
        self.ploidy: dict[str, int] = {
            k: int(v) for k, v in dict(store.meta.get("ploidy", {})).items()
        }
        self.ploidy_x = self.ploidy.get("chrX", self.ploidy.get("X", -1))
        self.ploidy_y = self.ploidy.get("chrY", self.ploidy.get("Y", -1))
        # copies in the PARs of chrX, the ploidy of their genotypes (in the table)
        self.ploidy_par = par_copies(self.ploidy_x, self.ploidy_y)
        insert_mu = float(store.meta.get("insert_mu", 0.0))
        insert_sigma = float(store.meta.get("insert_sigma", 0.0))
        self.pe_window = int(insert_mu + 3 * insert_sigma) if insert_mu else 1000
        self._pe_bound: float | None = None   # pe_del_bound, read or computed on first use
        self.pair_min_size = (max(int(config.genotype.ref_pair_min_sigma * insert_sigma),
                                  config.genotype.ref_pair_min_bp)
                              if insert_sigma else 2**62)
        self._data: dict[str, ContigData] = {}
        self._has_junctions: dict[str, bool] = {}
        self._junc: dict[str, dict] = {}
        self._ref: dict[str, tuple] = {}
        fasta = config.reference.fasta
        self._slider = Slider(fasta) if (config.genotype.ref_channel and fasta) else None
        if config.genotype.ref_channel and not fasta:
            logger.warning("no reference.fasta configured: the reference-allele channel is off "
                           "(it needs the repeat context of each site)")
        self._verify_max = config.genotype.clip_verify_max_size if fasta else 0
        self._refseq = ContigReference(fasta) if self._verify_max else None
        # one contig at a time: the depth track, BAF and junction arrays of
        # the previous contig are dropped when the next one is asked for
        # (sites VCFs are contig-sorted; a whole genome's arrays were kept)
        self.one_contig = one_contig
        self._current: str | None = None

    def _enter(self, contig: str) -> None:
        if self.one_contig and contig != self._current:
            self._data.clear()
            self._has_junctions.clear()
            self._junc.clear()
            self._ref.clear()
            self._current = contig

    def _contig_data(self, contig: str) -> ContigData | None:
        self._enter(contig)
        if contig not in self._data:
            if not self.store.has_contig(contig):
                self._data[contig] = None
            else:
                _raw, corr, mask = self.store.depth(contig)
                # the PARs of chrX at their own copies (sexes.par_view), from the
                # stored ratio as normalised (a man's PARs on the male profile: x 2)
                par = par_view(contig, self.ploidy.get(contig, 2), self.ploidy_x, self.ploidy_y,
                               bool(self.store.meta.get("pon")))
                ratio, _base = apply_par(corr / self.mean_depth, par, self.store.bin_size,
                                         self.ploidy.get(contig, 2))
                length = len(ratio) * self.store.bin_size
                baf = self.store.baf(contig, 0, length, original=self.original_baf)
                n_het = int(((baf["vaf"] > 0.15) & (baf["vaf"] < 0.85)).sum())
                callable_bp = int((~mask).sum()) * self.store.bin_size
                self._data[contig] = ContigData(
                    ratio=ratio,
                    mask=mask,
                    baf_pos=baf["pos"].astype(np.int64),
                    baf_vaf=baf["vaf"],
                    bin_size=self.store.bin_size,
                    ploidy=self.ploidy.get(contig, 2),
                    mean_depth=self.coverage,
                    sigma0=fit_sigma0(ratio, mask, self.ploidy.get(contig, 2)),
                    het_rate=n_het / callable_bp if callable_bp else None,
                    extra_sd=self.store.pon_sd(contig),
                    pair_min_size=self.pair_min_size,
                    par=par,
                )
                self._has_junctions[contig] = self.store.has_junction_evidence(contig)
        return self._data[contig]

    @property
    def pe_del_bound(self) -> float | None:
        """Fragment length a deletion-like pair must exceed to count (`call`'s, from the
        store; None without an insert model)."""
        if self._pe_bound is None:
            bound = self.store.meta.get("pe_del_bound")
            if bound is None and float(self.store.meta.get("insert_sigma", 0) or 0) > 0:
                bound = store_del_pair_bound(self.store, self.store.insert_model(), self.config.breakpoint)
            self._pe_bound = float(bound) if bound is not None else float("-inf")
        return None if self._pe_bound == float("-inf") else self._pe_bound

    def _junction_arrays(self, contig: str) -> dict:
        """Whole-contig PE/SR/CIG arrays, loaded once: per-site ranged zarr
        reads decompress the same chunks over and over (profiled at ~9 sites/s
        on 238k cohort sites — days per cohort); in-memory searchsorted slices
        are ~100x faster for a few hundred MB per contig at most."""
        self._enter(contig)
        if contig not in self._junc:
            length = 2**62  # whole contig
            # the deletion-like pairs the call counted: beyond its pe_del_bound (a store
            # written before 3.0 has none: computed as `call` would)
            pe = keep_del_pairs(self.store.pe(contig, 0, length), self.pe_del_bound,
                                self.store.read_length or 150.0)
            sr = self.store.sr(contig, 0, length)
            cig = self.store.cig(contig, 0, length)
            self._junc[contig] = {
                "pe_pos1": pe["pos1"].astype(np.int64),
                "pe_pos2": pe["pos2"].astype(np.int64),
                "pe_orient": pe["orient"],
                "sr_pos": sr["pos"].astype(np.int64),
                "sr_side": sr["side"],
                "cig_pos": cig["pos"].astype(np.int64),
                "cig_svlen": cig["svlen"].astype(np.int64),
            }
        return self._junc[contig]

    def _clip_seqs(self, contig: str) -> tuple[np.ndarray, np.ndarray]:
        """(offsets, blob) of the contig's clip sequences, aligned with
        ``_junction_arrays(contig)["sr_pos"]``, loaded once."""
        j = self._junction_arrays(contig)
        if "sr_off" not in j:
            seqs = self.store.sr_seqs(contig, 0, 2**62)
            j["sr_off"], j["sr_blob"] = seqs.offsets.astype(np.int64), seqs.blob
        return j["sr_off"], j["sr_blob"]

    def _verified_clips(self, contig: str, start: int, end: int, svtype: str,
                        sr: int, has_junc: bool) -> int:
        """Clips counted in ``sr`` that continue across the deletion; -1 where
        not measured (not a DEL below clip_verify_max_size, no reference, no
        junction evidence)."""
        if (svtype != "DEL" or not self._verify_max or end - start >= self._verify_max
                or not has_junc):
            return -1
        if sr == 0:
            return 0
        ref = self._refseq.get(contig)
        if ref is None:
            return -1
        j = self._junction_arrays(contig)
        off, blob = self._clip_seqs(contig)
        return count_verified(ref, j["sr_pos"], j["sr_side"], off, blob, start, end,
                              _SR_TOL, SR_RIGHT_CLIP)

    def _junction_support(
        self, contig: str, start: int, end: int, svtype: str
    ) -> tuple[int, int, int]:
        """(pe, sr, cig) support for the adjacency start->end in this sample."""
        j = self._junction_arrays(contig)
        w = self.pe_window
        orient = PE_DEL if svtype == "DEL" else PE_DUP
        n_pe = 0
        lo = int(np.searchsorted(j["pe_pos1"], max(start - w, 0), side="left"))
        hi = int(np.searchsorted(j["pe_pos1"], start + w, side="right"))
        if hi > lo:
            pos2 = j["pe_pos2"][lo:hi]
            sel = (
                (j["pe_orient"][lo:hi] == orient)
                & (pos2 >= end - w) & (pos2 <= end + w)
            )
            n_pe = int(sel.sum())
        # the clip sides of the junction, as make_junctions takes them: a
        # deletion's reads are clipped on the right at its start and on the left
        # at its end; a tandem duplication joins its end back to its start, so
        # its reads are clipped on the left at the start and on the right at the
        # end (before 3.0 the deletion's sides were counted at every site:
        # duplication carriers that did not nominate a site read SR ~ 0)
        start_side, end_side = (
            (SR_LEFT_CLIP, SR_RIGHT_CLIP) if svtype == "DUP" else (SR_RIGHT_CLIP, SR_LEFT_CLIP)
        )
        n_sr = 0
        lo = int(np.searchsorted(j["sr_pos"], max(start - _SR_TOL, 0), side="left"))
        hi = int(np.searchsorted(j["sr_pos"], start + _SR_TOL, side="right"))
        if hi > lo:
            n_sr += int((j["sr_side"][lo:hi] == start_side).sum())
        lo = int(np.searchsorted(j["sr_pos"], max(end - _SR_TOL, 0), side="left"))
        hi = int(np.searchsorted(j["sr_pos"], end + _SR_TOL, side="right"))
        if hi > lo:
            n_sr += int((j["sr_side"][lo:hi] == end_side).sum())
        n_cig = 0
        if svtype == "DEL":
            lo = int(np.searchsorted(j["cig_pos"], max(start - _SR_TOL, 0), side="left"))
            hi = int(np.searchsorted(j["cig_pos"], start + _SR_TOL, side="right"))
            if hi > lo:
                size = max(end - start, 1)
                sel = np.abs(j["cig_svlen"][lo:hi] - size) <= max(10, 0.2 * size)
                n_cig = int(sel.sum())
        return n_pe, n_sr, n_cig

    def _ref_annotate(self, call: CNVCall) -> None:
        """Reference reads / pairs at the call's breakpoints, refined to this
        genome's pileup (store schema 0.8; nothing on older stores)."""
        if not self.config.genotype.ref_channel or call.svtype not in ("DEL", "DUP"):
            return
        contig = call.contig
        if contig not in self._ref:
            self._ref[contig] = store_tracks(self.store, contig)
        span, gap = self._ref[contig]
        if span is None:
            return
        junc = (self._junction_arrays(contig) if self._has_junctions.get(contig, False)
                else None)
        annotate(call, span, gap, junc, self._slider, self.config.genotype.ref_max_slide)

    def nonref(
        self, contig: str, start: int, end: int, svtype: str, source: str,
        pe: int, sr: int, cig: int, precise: bool = False,
    ) -> tuple[tuple[int, ...], int] | None:
        """(GT, GQ) of the most likely non-reference genotype of a call with
        this junction support (haploid where the sample has one copy), or None
        where the sample has no copy (chrY in a female) or the store lacks the
        contig."""
        data = self._contig_data(contig)
        if data is None or data.ploidy == 0:
            return None
        call = CNVCall(contig=contig, start=start, end=end, svtype=svtype, source=source,
                       pe_support=pe, sr_support=sr, cig_support=cig, precise=precise)
        self._ref_annotate(call)
        self.genotyper.genotype(call, data)
        return call.gt_alt, call.gq_alt

    def genotype_site(
        self, site_id: str, contig: str, start: int, end: int, svtype: str,
        own: bool = False, precise: bool = False,
    ) -> dict | None:
        """Force-genotype one site. ``own``: the sample's own passing call
        nominated the site, so the site is known to be present in it and the
        genotype is the best non-reference one when the prior alone made it 0/0."""
        data = self._contig_data(contig)
        if data is None:
            return None
        if data.ploidy == 0:
            return None  # chrY in a female sample
        has_junc = self._has_junctions.get(contig, False)
        pe, sr, cig = (
            self._junction_support(contig, start, end, svtype) if has_junc else (0, 0, 0)
        )
        call = CNVCall(
            contig=contig, start=start, end=end, svtype=svtype,
            source=SOURCE_BOTH if has_junc else SOURCE_DEPTH,
            pe_support=pe, sr_support=sr, cig_support=cig, precise=precise,
        )
        srv = self._verified_clips(contig, start, end, svtype, sr, has_junc)
        self._ref_annotate(call)
        self.genotyper.genotype(call, data)
        if own and is_ref_gt(call.gt) and call.gt_alt != (-1, -1):
            call.gt, call.gq = call.gt_alt, call.gq_alt
        gt = table_gt(call.gt)
        return {
            "site_id": site_id, "contig": contig, "start": start, "end": end,
            "svtype": svtype, "sample": self.store.sample,
            "gt": gt, "gq": call.gq, "cn": call.cn,
            "cnq": round(call.cn_posterior, 4) if call.cn >= 0 else "",
            "rd": round(call.mean_ratio, 4) if not np.isnan(call.mean_ratio) else "",
            "pe": pe, "sr": sr, "cig": cig, "baf_n": call.baf_n,
            "baf_dev": round(call.baf_dev, 4) if not np.isnan(call.baf_dev) else "",
            "own": int(own), "rq": call.rq, "pl": pl_string(call.gl),
            "srv": srv if srv >= 0 else "",
        }


class InvGenotyper:
    """Inversion sites: the sample's verified clips and same-strand pairs at the site's breakpoints
    (svengers.inv.measure), genotyped by inv.genotype. A sample whose own passing call nominated the site
    and comes out 0/0 (clips beyond the measuring tolerance) reports 0/1."""

    def __init__(self, store: EvidenceStore, config: Config):
        self.store = store
        self.coverage = float(store.meta.get("coverage", store.meta.get("mean_depth", 0)))
        self.fasta = config.reference.fasta
        self._contig = None
        self._ref = b""
        self._ev = None

    def row(self, site_id: str, contig: str, start: int, end: int, own: bool = False,
            precise: bool = True) -> dict:
        from .. import inv

        if contig != self._contig:
            with pysam.FastaFile(str(self.fasta)) as fa:
                self._ref = fa.fetch(contig).upper().encode() if contig in fa.references else b""
            self._ev = inv.ContigEvidence(self.store, contig)
            self._contig = contig
        ev = inv.measure(self.store, contig, start, end, self._ref, self._ev) if self._ref else \
            {"sr_j1": 0, "sr_j2": 0, "pe_j1": 0, "pe_j2": 0}
        gt, gq, rq, _ratio = inv.genotype(ev, self.coverage,
                                          read_length=self.store.read_length or 150.0,
                                          precise=precise)
        if gt == "0/0" and own:
            gt = "0/1"
        return {
            "site_id": site_id, "contig": contig, "start": start, "end": end,
            "svtype": "INV", "sample": self.store.sample,
            "gt": gt, "gq": gq, "cn": -1, "cnq": "", "rd": "",
            "pe": ev["pe_j1"] + ev["pe_j2"], "sr": ev["sr_j1"] + ev["sr_j2"], "cig": 0,
            "baf_n": 0, "baf_dev": "", "own": int(own), "rq": rq,
        }



class InsGenotyper:
    """Insertion sites: the sample's clips and reference reads at the site (svengers.ins.measure),
    genotyped by ins.genotype. A sample whose own passing call nominated the site keeps its best
    non-reference genotype. RQ is the quality of the carrier status (see ins.genotype)."""

    def __init__(self, store: EvidenceStore):
        self.store = store
        self._contig = None
        self._ev = None

    def row(self, site_id: str, contig: str, start: int, end: int, own: bool = False) -> dict:
        from .. import ins

        if contig != self._contig:
            self._ev = ins.ContigEvidence(self.store, contig)
            self._contig = contig
        ev = ins.measure(self._ev, start)
        gt, gq, rq, _af = ins.genotype(ev, carrier=own)
        return {
            "site_id": site_id, "contig": contig, "start": start, "end": end,
            "svtype": "INS", "sample": self.store.sample,
            "gt": gt, "gq": gq, "cn": -1, "cnq": "", "rd": "",
            "pe": 0, "sr": ev["n_l"] + ev["n_r"], "cig": 0,
            "baf_n": 0, "baf_dev": "", "own": int(own), "rq": rq,
        }


def read_own_sites(members: str | Path, sample: str) -> set[str]:
    """Site IDs nominated by ``sample``'s own passing calls, from the
    ``site_id<TAB>sample`` table `svengers merge` writes beside the sites.

    The table lists every nominating sample of every site (~19 million
    lines for a cohort of 2,670 genomes, read by each per-sample job): it
    is decompressed in large chunks and this sample's lines are found with
    bytes.find on ``<TAB>sample<NEWLINE>`` instead of a Python loop over
    every line."""
    needle = b"\t" + sample.encode() + b"\n"
    own: set[str] = set()
    opener = gzip.open if str(members).endswith(".gz") else open
    rest = b""
    with opener(members, "rb") as fh:
        while chunk := fh.read(1 << 24):
            chunk = rest + chunk
            cut = chunk.rfind(b"\n") + 1
            rest = chunk[cut:]
            pos = chunk.find(needle, 0, cut)
            while pos >= 0:
                line = chunk.rfind(b"\n", 0, pos) + 1
                own.add(chunk[line:chunk.index(b"\t", line)].decode())
                pos = chunk.find(needle, pos + len(needle), cut)
    return own


def _tsv_format(out: str | Path) -> bool:
    s = str(out)
    return s.endswith((".tsv", ".tsv.gz", ".txt"))


def run_genotype(
    sites_vcf: str | Path,
    store_path: str | Path,
    out: str | Path,
    config: Config,
    members: str | Path | None = None,
    fmt: str = "auto",
) -> int:
    """Genotype every site of ``sites_vcf`` in one sample. ``fmt``: 'npz'
    (the binary table of gtable.py, one row per site in sites order),
    'tsv' (the text table, GENOTYPE_COLUMNS, for debugging) or 'auto' (text
    when ``out`` ends in .tsv, binary otherwise)."""
    from .gtable import SiteList, TableBuilder

    if fmt == "auto":
        fmt = "tsv" if _tsv_format(out) else "npz"
    if fmt not in ("npz", "tsv"):
        raise ValueError(f"unknown genotype table format {fmt!r} (npz or tsv)")
    store = EvidenceStore(store_path)
    gtr = StoreGenotyper(store, config, one_contig=True)
    own = read_own_sites(members, store.sample) if members else set()
    sites_list = SiteList(sites_vcf, ids=False) if fmt == "npz" else None
    table = TableBuilder(sites_list.n) if sites_list is not None else None
    n = 0
    with (
        pysam.VariantFile(str(sites_vcf)) as sites,
        open(out, "w", newline="") if fmt == "tsv" else contextlib.nullcontext() as fh,
    ):
        writer = None
        if fh is not None:
            writer = csv.DictWriter(fh, fieldnames=GENOTYPE_COLUMNS, delimiter="\t")
            writer.writeheader()
        spec = spec_coords(sites.header)
        inv_gtr = ins_gtr = None
        for i, rec in enumerate(sites):
            if rec.info["SVTYPE"] == "INS":
                if ins_gtr is None:
                    ins_gtr = InsGenotyper(store)
                row = ins_gtr.row(rec.id, rec.contig, *span(rec, spec), own=rec.id in own)
            elif rec.info["SVTYPE"] == "INV":
                if inv_gtr is None:
                    inv_gtr = InvGenotyper(store, config)
                row = inv_gtr.row(rec.id, rec.contig, *span(rec, spec), own=rec.id in own,
                                  precise=float(rec.info.get("PRECISE_FRAC", 1.0)) >= 0.5)
            else:
                row = gtr.genotype_site(rec.id, rec.contig, *span(rec, spec), rec.info["SVTYPE"],
                                        own=rec.id in own,
                                        precise=float(rec.info.get("PRECISE_FRAC", 0.0)) >= 0.5)
            if row is not None:
                if writer is not None:
                    writer.writerow(row)
                else:
                    table.set_row(i, row)
                n += 1
    if table is not None:
        table.save(out, store.sample, sites_list.digest,
                   ploidy_x=gtr.ploidy_x, ploidy_y=gtr.ploidy_y, ploidy_par=gtr.ploidy_par)
    logger.info("genotype: %s -> %d site genotypes (%d nominated by its own calls)",
                store.sample, n, len(own))
    return n
