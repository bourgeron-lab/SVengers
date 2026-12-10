"""Single-sample calling pipeline: evidence -> evidence store + VCF.

Two depth sources share one flow:
- fast path: precomputed dense depth bedgraph (e.g. 1 kb) + per-site VAF track;
- self-contained path: single-pass CRAM scan (100 bp read-start counts).

PE/SR junction evidence always comes from the CRAM scan when a CRAM is given;
without one (fast path only) calling is depth+BAF-only. Candidates are the
reconciliation of CN-HMM segments and PE/SR junctions, genotyped by the
unified RD+PE/SR+BAF likelihood.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np

from .breakpoints.cluster import make_junctions
from .config import Config
from .extract import baf as baf_mod
from .extract import depth as depth_mod
from .extract.store import EvidenceStore, EvidenceStoreWriter, InsertModel
from .genotype.likelihood import ContigData, Genotyper
from .genotype.refcounts import Slider, annotate, junction_arrays, store_tracks
from .karyotype import autosomal_aneuploidies, sex_ploidy
from .legacy import RAW_CALLS_SUFFIXES
from .merge_candidates import reconcile
from .reference import (
    Contig,
    GenomeBins,
    ReferenceTracks,
    build_bin_mask,
    build_mappability,
    build_tracks,
    read_bed,
    read_fai,
    reference_id,
)
from .segment import hmm
from .sexes import apply_par, par_view, pon_profile  # noqa: F401 (pon_profile re-exported)
from .variants import CNVCall
from .vcfout import write_vcf

logger = logging.getLogger(__name__)


def estimate_sex_ploidy(
    ratio_by_contig: dict[str, np.ndarray],
    mask_by_contig: dict[str, np.ndarray],
    contigs: dict[str, Contig],
) -> dict[str, int]:
    """Baseline copy number per contig from median X/Y copy ratio."""
    ploidy = {name: 2 for name in ratio_by_contig}
    x_ratio = y_ratio = None
    for name in ratio_by_contig:
        kind = contigs[name].kind
        if kind in ("X", "Y"):
            vals = ratio_by_contig[name][~mask_by_contig[name]]
            vals = vals[vals > 0]
            med = float(np.median(vals)) if len(vals) else 0.0
            if kind == "X":
                x_ratio = med
            else:
                y_ratio = med
    is_male = (x_ratio is not None and x_ratio < 0.75) or (
        y_ratio is not None and y_ratio > 0.25
    )
    for name in ratio_by_contig:
        kind = contigs[name].kind
        if kind == "X":
            ploidy[name] = 1 if is_male else 2
        elif kind == "Y":
            ploidy[name] = 1 if is_male else 0
    logger.info(
        "Sex inference: X ratio %.2f, Y ratio %.2f -> %s",
        -1 if x_ratio is None else x_ratio,
        -1 if y_ratio is None else y_ratio,
        "male" if is_male else "female",
    )
    return ploidy


def sex_karyotype(sample, bin_size, raw, mask, baf, pon_path) -> dict:
    """``classify`` on the in-memory depth/BAF of a call (karyotype.py)."""
    import zarr

    from .karyotype import ArraySource, classify, sex_chromosome_stats

    st = sex_chromosome_stats(
        ArraySource(sample, bin_size, raw, mask, baf), zarr.open(str(pon_path), mode="r")
    )
    return classify(st) if st else {"karyotype": "?", "note": "chrX non lisible"}


_HIDDEN_CTX = None   # (store path, contig lengths, fasta, BreakpointConfig), for forked workers


def _hidden_splits(name: str) -> list:
    """Junctions recovered by realigning one contig's clipped sequences (read
    from the run's evidence store: one contig in memory per worker)."""
    import pysam

    from .breakpoints.resolve import recover_junctions

    store, lengths, fasta, bp = _HIDDEN_CTX
    ev = contig_evidence(EvidenceStore(store, check_complete=False), name, lengths[name],
                         with_seq=True)
    with pysam.FastaFile(fasta) as fa:
        ref_arr = np.frombuffer(fa.fetch(name).upper().encode(), dtype=np.uint8)
    return recover_junctions(ev.sr, ev.sr_seq, ref_arr, bp)


def ref_track_attrs(extract) -> dict:
    """The store attributes that define the reference-allele tracks (ref/) a CRAM scan
    with this ExtractConfig writes."""
    return {
        "ref_span_stride": extract.ref_span_stride,
        "ref_span_anchor": extract.ref_span_anchor,
        "ref_span_min_mapq": extract.min_mapq_evidence,
        "ref_gap_stride": extract.ref_gap_stride,
        "ref_gap_z": extract.ref_gap_z,
        "ref_gap_mate_rule": extract.ref_gap_mate_rule,
    }


def _depth_allmq_from_store(src: EvidenceStore, n_bins: dict[str, int],
                            bin_size: int) -> tuple[dict[str, np.ndarray], dict]:
    """A re-call's all-MAPQ depth from its source store, in this call's bins: copied
    when the bins are the same; read starts (sources "cram", "scan-fallback") summed
    when this call's bin is a multiple of the source's (a CRAM-path store re-called on
    the fast path); otherwise none. ({contig: values}, attrs)."""
    from .extract.store import DEPTH_ALLMQ_ATTRS

    meta = {k: src.meta.get(k) for k in DEPTH_ALLMQ_ATTRS}
    source = meta["depth_allmq_source"]
    if source is None:
        return {}, {}
    factor = bin_size // src.bin_size if bin_size % src.bin_size == 0 else 0
    if factor != 1 and not (factor > 1 and source in ("cram", "scan-fallback")):
        logger.warning("depth_allmq of %s (%s, %d bp bins) not carried over to %d bp bins",
                       src.path, source, src.bin_size, bin_size)
        return {}, {}
    out = {}
    for name, n in n_bins.items():
        values = src.depth_allmq(name) if src.has_contig(name) else None
        if values is None or len(values) > n * factor:
            continue
        padded = np.zeros(n * factor, np.float32)
        padded[: len(values)] = values
        out[name] = padded.reshape(n, factor).sum(axis=1, dtype=np.float32)
    return out, meta


def _junction_source(path: str, lengths: dict[str, int]) -> tuple[EvidenceStore, InsertModel]:
    """An evidence store holding junction evidence (a CRAM run's), and its insert model."""
    src = EvidenceStore(path)
    if not any(src.has_contig(n) and src.has_junction_evidence(n) for n in lengths):
        raise ValueError(f"{path}: no junction evidence (store built without a CRAM scan)")
    m = src.meta
    # the read length of the source's scan (schema 0.8); 150 for older stores
    insert = InsertModel(mu=float(m["insert_mu"]), sigma=float(m["insert_sigma"]),
                         n_pairs=int(m.get("insert_n_pairs", 0)),
                         read_length=src.read_length or 150.0)
    return src, insert


def contig_evidence(src: EvidenceStore, name: str, length: int, with_seq: bool = False,
                    full: bool = False):
    """One contig's junction evidence (a ContigEvidence without the depth)
    read back from an evidence store. The store keeps each table sorted by
    position (stable): the order every consumer sorts the scan's tables to.
    ``with_seq``: the clip sequences too, packed. ``full``: the optional
    evidence of schema 0.8 too, when the store has it (what a re-call copies;
    the calling itself reads none of it)."""
    from .extract.scan import ContigEvidence
    from .extract.store import PackedSeqs

    ev = ContigEvidence(contig=name, depth=np.zeros(0, np.float32))
    if src.has_contig(name) and src.has_junction_evidence(name):
        ev.pe = src.pe(name, 0, length + 1, extra=full)
        ev.sr = src.sr(name, 0, length + 1)
        if with_seq:
            ev.sr_seq = src.sr_seqs(name, 0, length + 1)
        ev.cig = src.cig(name, 0, length + 1, extra=full)
        ev.ins = src.ins(name) or {}
        if full:
            ev.oea = src.oea(name, 0, length + 1)
            ev.cig_ins = src.cig_ins(name, 0, length + 1)
            ev.cig_ins_seq = src.cig_ins_seqs(name, 0, length + 1)
            ev.sa = src.sa(name, 0, length + 1)
            span, gap = src.ref_span(name), src.ref_gap(name)
            if span is not None and gap is not None:
                ev.ref = {"span": span["count"], "gap": gap["count"]}
    else:
        ev.pe = {k: np.array([], np.uint32) for k in ("pos1", "pos2", "mate_tid", "orient", "mapq")}
        ev.sr = {k: np.array([], np.uint32) for k in ("pos", "side", "mapq", "cliplen")}
        ev.cig = {k: np.array([], np.uint32) for k in ("pos", "svlen")}
        if with_seq:
            ev.sr_seq = PackedSeqs(np.zeros(1, np.uint64), np.zeros(0, np.uint8))
    return ev


def _n_clips(src: EvidenceStore, name: str) -> int:
    try:
        return int(src.root[name]["sr"]["pos"].shape[0])
    except KeyError:
        return 0


def evidence_from_store(path: str, lengths: dict[str, int]):
    """(InsertModel, {contig: ContigEvidence}) read back from an evidence store
    written by a CRAM scan: what `scan_cram` returns, without the depth (every
    contig at once: `run_call` reads one at a time with `contig_evidence`)."""
    src, insert = _junction_source(path, lengths)
    out = {}
    for name, length in lengths.items():
        ev = contig_evidence(src, name, length, with_seq=True, full=True)
        ev.sr_seq = list(ev.sr_seq)
        out[name] = ev
    return insert, out


def run_call(
    sample: str,
    out_dir: str | Path,
    config: Config,
    resources_dir: str | Path,
    cram: str | None = None,
    depth_bedgraph: str | None = None,
    vaf_bedgraph: str | None = None,
    snv_vcf: str | None = None,
    pon_path: str | None = None,
    only_contigs: list[str] | None = None,
    threads: int | None = None,
    command: str = "",
    evidence_store: str | None = None,
    depth_allmq_bedgraph: str | None = None,
) -> tuple[Path, Path]:
    """Run single-sample calling; returns (vcf_path, store_path).

    ``depth_allmq_bedgraph`` (fast path): the all-MAPQ depth (``depth_allmq``) from a
    second mosdepth bedgraph (``-Q 0``, the bins of ``depth_bedgraph``); without it the
    scan counts all-MAPQ read starts per bin instead (a re-call: the source store's).

    ``evidence_store``: take the junction evidence (discordant pairs, split
    reads and their clipped sequences, CIGAR deletions, insert-size track,
    insert model) from an existing evidence store instead of scanning the
    CRAM; depth comes from ``depth_bedgraph`` as on the fast path. A re-call
    then takes minutes instead of the CRAM scan, and gives the same calls as a
    CRAM run of the same code (the store holds everything the scan returns).

    ``threads``: worker processes of the CRAM scan and of the hidden-split
    realignment (None: 8, at most the CPUs this process may use)."""
    from .parallel import default_jobs

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    threads = min(8, default_jobs()) if threads is None else max(1, threads)
    fasta = config.reference.fasta
    if not fasta:
        raise ValueError("reference.fasta is not configured")
    if not depth_bedgraph and not cram:
        raise ValueError("Provide a CRAM (self-contained) and/or a depth bedgraph (fast path)")
    if evidence_store and (cram or not depth_bedgraph):
        raise ValueError("--evidence-store replaces the CRAM scan: give a depth bedgraph, no CRAM")
    if depth_allmq_bedgraph and not depth_bedgraph:
        raise ValueError("--depth-allmq-bedgraph goes with --depth-bedgraph (fast path, the same "
                         "bins); on the CRAM path the scan counts the all-MAPQ depth")

    all_contigs = read_fai(fasta)
    by_name = {c.name: c for c in all_contigs}
    call_names = [
        n for n in config.reference.call_contigs
        if n in by_name and (only_contigs is None or n in only_contigs)
    ]
    if not call_names:
        raise ValueError("No callable contigs selected")

    lengths = {n: by_name[n].length for n in call_names}
    bin_size = config.extract.fast_bin_size if depth_bedgraph else config.extract.bin_size
    store_path = out_dir / f"{sample}.evidence.zarr"
    source = None
    insert = InsertModel(mu=0.0, sigma=0.0, n_pairs=0)
    if evidence_store:
        if Path(evidence_store).resolve() == store_path.resolve():
            raise ValueError("--evidence-store is the store this call writes: use another --out-dir")
        source, insert = _junction_source(evidence_store, lengths)
        logger.info("%s: junction evidence from %s (%d pairs in the insert model)",
                    sample, evidence_store, insert.n_pairs)
    # the store's root group exists before the scan: each scan worker writes
    # its own contig's junction evidence there (the parent never holds them all)
    writer = EvidenceStoreWriter(store_path, sample, reference_id(fasta), bin_size)

    # ---- CRAM scan (PE/SR evidence, and depth on the self-contained path)
    scan_results = None
    if cram:
        from .extract.scan import scan_cram

        # with a depth bedgraph the read-start depth would be discarded
        insert, scan_results = scan_cram(
            cram, fasta, lengths, config.extract, threads=threads,
            count_depth=not depth_bedgraph, store=str(store_path),
            count_allmq=not depth_allmq_bedgraph,
        )

    bins = GenomeBins([by_name[n] for n in call_names], bin_size)
    tracks = ReferenceTracks(
        build_tracks(fasta, [by_name[n] for n in call_names], bin_size, resources_dir)
    )
    if config.reference.mappability_bedgraph:   # cached once per installation
        build_mappability(
            fasta, [by_name[n] for n in call_names], bin_size, resources_dir,
            config.reference.mappability_bedgraph,
        )
    exclude = read_bed(config.reference.exclude_bed) if config.reference.exclude_bed else None

    # ---- depth + masks
    raw, mask = {}, {}
    for name in call_names:
        n_bins = bins.n_bins[name]
        if depth_bedgraph:
            raw[name] = depth_mod.read_depth_bedgraph(depth_bedgraph, name, n_bins, bin_size)
        else:
            raw[name] = scan_results[name].depth
        mask[name] = build_bin_mask(n_bins, bin_size, name, tracks.nfrac(name), exclude)
    # ---- all-MAPQ depth (schema 0.8): a mosdepth -Q 0 bedgraph (median coverage, fast
    # path); else the scan's read starts at every MAPQ, in the depth's bins on the CRAM
    # path, in fast_bin_size bins on the fast path (its fallback); a re-call: the
    # source store's
    depth_allmq: dict[str, np.ndarray] = {}
    depth_allmq_meta: dict = {}
    if depth_allmq_bedgraph:
        depth_allmq = {
            n: depth_mod.read_depth_bedgraph(depth_allmq_bedgraph, n, bins.n_bins[n], bin_size)
            for n in call_names
        }
        depth_allmq_meta = {"depth_allmq_source": f"bedgraph:{Path(depth_allmq_bedgraph).name}",
                            "depth_allmq_min_mapq": 0}
    elif scan_results is not None:
        depth_allmq = {n: scan_results[n].depth_allmq for n in call_names}
        depth_allmq_meta = {"depth_allmq_source": "scan-fallback" if depth_bedgraph else "cram",
                            "depth_allmq_min_mapq": 0}
    elif source is not None:
        depth_allmq, depth_allmq_meta = _depth_allmq_from_store(source, bins.n_bins, bin_size)
    # ---- reference-allele tracks (schema 0.8): written by the scan workers, or copied
    # with the junction evidence of the source store
    if cram:
        ref_meta = ref_track_attrs(config.extract)
    else:
        ref_meta = (source.ref_tracks_meta() if source is not None else None) or {}

    autosomes = [n for n in call_names if by_name[n].kind == "autosome"]
    if not autosomes:  # single-contig smoke runs on chrX etc.
        autosomes = call_names
    gc_model = depth_mod.fit_gc_model(
        raw, {n: tracks.gc(n) for n in call_names}, mask, autosomes
    )
    corr = {n: depth_mod.correct_depth(raw[n], tracks.gc(n), gc_model) for n in call_names}
    stats = depth_mod.sample_depth_stats(corr, mask, autosomes)
    mean_depth = stats["mean_depth"]
    if mean_depth <= 0:
        raise ValueError(f"{sample}: zero usable depth")
    ratio = {n: corr[n] / mean_depth for n in call_names}
    # ---- BAF
    baf: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for name in call_names:
        if vaf_bedgraph:
            baf[name] = baf_mod.read_vaf_bedgraph(vaf_bedgraph, name)
        elif snv_vcf:
            baf[name] = baf_mod.read_vaf_vcf(snv_vcf, name, config.extract.baf_min_dp)
        else:
            baf[name] = (
                np.array([], np.uint32), np.array([], np.float32), np.array([], np.uint16)
            )

    ploidy = estimate_sex_ploidy(ratio, mask, by_name)
    karyo = None
    if pon_path and "chrX" in ratio:
        # the X/Y baseline from the measured karyotype (copy number on the
        # panel's sex-informative bins, X heterozygosity, BAF): the threshold
        # inference above reads an XXY as a man (chrX then called as 172
        # fragmented DUPs, a DEL of one X invisible), an XXX as a woman (242)
        karyo = sex_karyotype(sample, bin_size, raw, mask, baf, pon_path)
        sp = sex_ploidy(karyo["karyotype"])
        if sp is not None:
            for name in ratio:
                if by_name[name].kind in ("X", "Y"):
                    ploidy[name] = sp["chrX" if by_name[name].kind == "X" else "chrY"]
        logger.info("%s: karyotype %s%s -> chrX %s, chrY %s", sample, karyo["karyotype"],
                    f' ({karyo["note"]})' if karyo["note"] else "",
                    ploidy.get("chrX"), ploidy.get("chrY"))
    # whole autosomes at 1 or 3 copies (BAF-confirmed): their own baseline
    aneu = autosomal_aneuploidies(
        ratio, mask, baf, bin_size, [n for n in autosomes if by_name[n].kind == "autosome"]
    )
    for name, k in aneu.items():
        ploidy[name] = k
        logger.info("%s: %s at %d copies (whole chromosome) -> baseline %d", sample, name, k, k)

    # ---- wave QC (megabase-scale coverage oscillations surviving GC
    #      correction), on the depth as sequenced: every threshold built on
    #      wave_score (QC alerts, sub-threshold tier, row bounds) is calibrated
    #      on it. With a PoN the corrected depth is scored too (wave_score_pon):
    #      on PMS a founder panel took the median from 0.088 to 0.020.
    from .qc import CLIP_RATE_WARN, clip_rate, sample_wave_score

    wave_score, wave_by_contig = sample_wave_score(ratio, mask, bin_size)
    if wave_score is not None:
        logger.info("%s: wave score %.3f", sample, wave_score)
    wave_score_pon = None
    wave_by_contig_pon: dict[str, float] = {}
    wave_coeffs: np.ndarray | None = None
    extra_sd: dict[str, np.ndarray | None] = {}
    refminor: dict[str, np.ndarray | None] = {}
    # the GC-corrected depth before the PoN (store array depth_gc): depth_corr is
    # overwritten with the normalised depth below, and a panel built from it would
    # divide by a panel twice
    corr_gc: dict[str, np.ndarray] = {}
    wave_qc_row: dict | None = None

    # ---- panel-of-normals normalization (divides out residual systematic bias
    #      and masks population-variable bins)
    if pon_path:
        from .cohort.pon import PanelOfNormals, effective_pon_mode
        from .cohort.wave import WaveBasis

        pon = PanelOfNormals(pon_path)
        if pon.bin_size != bin_size:
            raise ValueError(
                f"PoN bin size {pon.bin_size} != run bin size {bin_size}"
            )
        n_new_masked = 0
        variance = effective_pon_mode(config.segment.pon_mode, pon) == "variance"
        # coverage waves (cohort/wave.py): the genome's coefficients on the panel's
        # wave basis, fitted on its euploid autosomes, and the fitted wave divided
        # out of every contig before the panel's per-bin normalisation
        basis = WaveBasis.of(pon) if config.segment.pon_wave_k > 0 else None
        if basis is not None:
            wave_coeffs = basis.coefficients(
                ratio, mask, k=config.segment.pon_wave_k,
                exclude=tuple(n for n in call_names if ploidy.get(n, 2) != 2),
            )
            corr_gc = dict(corr)
            for name in call_names:
                ratio[name] = ratio[name] / basis.factor(name, wave_coeffs, len(ratio[name]))
            logger.info("%s: wave basis, %d components (|coefficients| max %.2f)",
                        sample, len(wave_coeffs),
                        float(np.abs(wave_coeffs).max()) if len(wave_coeffs) else 0.0)
        for name in call_names:
            before = int(mask[name].sum())
            sex, level = pon_profile(by_name[name].kind, ploidy.get(name, 2))
            if variance:
                ratio[name], mask[name], extra_sd[name], refminor[name] = pon.normalize_variance(
                    name, ratio[name], mask[name], sex=sex, level=level,
                    min_modal_frac=config.segment.pon_min_modal_frac,
                    min_consistent=config.segment.pon_min_consistent,
                    refminor=config.segment.pon_refminor,
                    spread_excess=config.segment.pon_spread_excess,
                )
            else:
                ratio[name], mask[name] = pon.normalize(
                    name, ratio[name], mask[name], sex=sex, level=level,
                    robust=config.segment.pon_svd_robust,
                )
            corr_gc.setdefault(name, corr[name])
            corr[name] = (ratio[name] * mean_depth).astype(np.float32)
            n_new_masked += int(mask[name].sum()) - before
        logger.info("PoN: applied (chrX %s), %d additional bins masked",
                    pon_profile("X", ploidy.get("chrX", 2))[0], n_new_masked)
        wave_score_pon, wave_by_contig_pon = sample_wave_score(ratio, mask, bin_size)
        if wave_score_pon is not None:
            logger.info("%s: wave score after PoN %.3f", sample, wave_score_pon)
        # what the wave follows (regional GC, replication timing) and how much the
        # basis took out at 100 kb (wave_qc.py); a QC summary, never a reason to fail
        try:
            from .wave_qc import read_timing, wave_qc

            timing_path = config.reference.replication_timing
            wave_qc_row, _ = wave_qc(
                sample, {n: corr_gc[n] / mean_depth for n in call_names}, mask, ploidy, pon,
                {n: tracks.gc(n) for n in call_names}, {n: tracks.nfrac(n) for n in call_names},
                read_timing(timing_path) if timing_path else None, bin_size,
                coeffs=wave_coeffs, k=config.segment.pon_wave_k,
                wave_score=wave_score, wave_score_corrected=wave_score_pon,
            )
            logger.info("%s: wave QC cause %s", sample, wave_qc_row["cause"])
        except Exception as exc:  # noqa: BLE001
            logger.warning("%s: wave QC skipped (%s)", sample, exc)

    # ---- evidence store
    writer.set_meta(
        mean_depth=mean_depth,
        depth_mad=stats["depth_mad"],
        ploidy={k: int(v) for k, v in ploidy.items()},
        karyotype=karyo["karyotype"] if karyo else None,
        karyotype_note=karyo["note"] if karyo else None,
        aneuploidies={k: int(v) for k, v in aneu.items()} or None,
        depth_source="bedgraph" if depth_bedgraph else "cram",
        insert_mu=insert.mu,
        insert_sigma=insert.sigma,
        insert_n_pairs=insert.n_pairs,
        # median read length of the insert-size fit (a re-call: the source's)
        read_length=(insert.read_length if cram else
                     source.read_length if source is not None else None),
        wave_score=wave_score,
        wave_by_contig={k: round(v, 4) for k, v in wave_by_contig.items()},
        wave_score_pon=wave_score_pon,
        wave_by_contig_pon={k: round(v, 4) for k, v in wave_by_contig_pon.items()} or None,
        # coefficients on the panel's wave basis (None: no basis, or not applied)
        wave_coeffs=([round(float(v), 4) for v in wave_coeffs]
                     if wave_coeffs is not None else None),
        # svengers wave-qc row (scores, 100 kb noise, GC / replication timing fit, cause)
        wave_qc=({k: (None if isinstance(v, float) and not np.isfinite(v)
                      else round(v, 4) if isinstance(v, float) else v)
                  for k, v in wave_qc_row.items()} if wave_qc_row else None),
        pon=str(pon_path) if pon_path else None,
        pon_mode=("variance" if variance else "mask") if pon_path else None,
        evidence_source=str(evidence_store) if evidence_store else None,
        baf_source=("vaf-bedgraph" if vaf_bedgraph else
                    f"vcf:{Path(snv_vcf).name} PASS DP>={config.extract.baf_min_dp}"
                    if snv_vcf else None),
        **ref_meta,
        **depth_allmq_meta,
    )
    for name in call_names:
        writer.write_depth(name, raw[name], corr[name], mask[name])
        if name in depth_allmq:
            writer.write_depth_allmq(name, depth_allmq[name])
        if name in corr_gc:
            writer.write_depth_gc(name, corr_gc[name])
        if extra_sd.get(name) is not None:
            writer.write_pon_sd(name, extra_sd[name])
        if refminor.get(name) is not None:
            writer.write_refminor(name, refminor[name])
        pos, vaf, dp = baf[name]
        if len(pos):
            writer.write_baf(name, pos, vaf, dp)
        if source is not None:   # (the CRAM scan workers wrote theirs already)
            from .extract.scan import write_contig_evidence

            write_contig_evidence(
                writer, contig_evidence(source, name, lengths[name], with_seq=True, full=True)
            )
    # from here the junction evidence is read back from the run's own store,
    # one contig at a time
    run_store = (EvidenceStore(store_path, check_complete=False)
                 if (cram or evidence_store) else None)

    # ---- segmentation, junctions, reconciliation, genotyping
    # sequence coverage estimate (for the junction-support Poisson rate)
    if depth_bedgraph:
        coverage = mean_depth  # bedgraph values are per-base coverage
    else:
        # read-start counts per bin -> coverage = counts * readlen / bin_size
        coverage = mean_depth * (insert.read_length or 150.0) / bin_size
    # junction density (qc.clip_rate): every clip is in the store by now
    writer.set_meta(coverage=coverage)
    rate = clip_rate(writer.root)
    writer.set_meta(clip_rate=round(rate, 1) if rate is not None else None)
    if rate is not None and rate >= CLIP_RATE_WARN:
        logger.warning("%s: junction-dense library, %.0f clips per Mb per 1x coverage "
                       "(>= %.0f; dataset_paper median 138): ~30 GB of memory", sample, rate,
                       CLIP_RATE_WARN)
    # deletion-like pairs count beyond a per-library fragment bound (del_pair_bound),
    # kept with the evidence: the cohort genotyper counts the same pairs
    pe_bound = None
    if run_store is not None and insert.n_pairs:
        from .breakpoints.cluster import store_del_pair_bound

        pe_bound = round(store_del_pair_bound(run_store, insert, config.breakpoint), 1)
        writer.set_meta(pe_del_bound=pe_bound)
        logger.info("%s: deletion-like pairs counted beyond a %.0f bp fragment (mu + %.2f sigma)",
                    sample, pe_bound, (pe_bound - insert.mu) / insert.sigma if insert.sigma else 0.0)
    genotyper = Genotyper(config.genotype, config.segment.max_cn)
    slider = Slider(fasta) if config.genotype.ref_channel else None
    # hidden split reads: clip realignment dominates the time once the CRAM
    # scan is done (~2 min per chromosome), contigs in parallel
    hidden: dict[str, list] = {}
    if run_store is not None and insert.n_pairs and config.breakpoint.hidden_splits:
        from .parallel import pmap

        global _HIDDEN_CTX
        todo = [n for n in call_names if ploidy[n] != 0 and _n_clips(run_store, n)]
        todo.sort(key=lambda n: -by_name[n].length)   # longest first: no lone straggler
        _HIDDEN_CTX = (str(store_path), lengths, fasta, config.breakpoint)
        try:
            hidden = dict(zip(todo, pmap(_hidden_splits, todo, threads),
                              strict=True))
        finally:
            _HIDDEN_CTX = None
    calls: list[CNVCall] = []
    # the PARs of chrX at their own copies (sexes.par_view: a man's are diploid)
    x_copies = ploidy.get("chrX", ploidy.get("X", -1))
    y_copies = ploidy.get("chrY", ploidy.get("Y", -1))
    for name in call_names:
        if ploidy[name] == 0:
            continue  # chrY in females
        par = par_view(name, ploidy[name], x_copies, y_copies, bool(pon_path))
        ratio_c, base_track = apply_par(ratio[name], par, bin_size, ploidy[name])
        pos, vaf, _dp = baf[name]
        baf_emit = None
        if len(pos) and config.segment.baf_weight > 0:
            baf_emit = hmm.baf_log_emissions(
                pos, vaf, bins.n_bins[name], bin_size, config.segment.max_cn
            )
        segments, _path = hmm.segment_contig(
            ratio_c, mask[name], ploidy[name],
            config.segment.max_cn, config.segment.transition,
            baf_emit=baf_emit, baf_weight=config.segment.baf_weight,
            bridge_max_gap_bins=config.segment.bridge_max_gap_bins,
            bridge_max_gap_frac=config.segment.bridge_max_gap_frac,
            bridge_max_ratio_diff=config.segment.bridge_max_ratio_diff,
            extra_sd=extra_sd.get(name),
            baseline_track=base_track,
        )
        junctions = []
        ev = None
        if run_store is not None and insert.n_pairs:
            from .breakpoints.cluster import cluster_cigar_dels
            from .breakpoints.resolve import merge_junction_sets

            ev = contig_evidence(run_store, name, lengths[name])
            junctions = make_junctions(ev.pe, ev.sr, insert, config.breakpoint, min_fragment=pe_bound)
            cig_junctions = cluster_cigar_dels(ev.cig, config.breakpoint)
            junctions = merge_junction_sets(junctions, cig_junctions)
            logger.info(
                "%s %s: %d CIGAR-deletion junctions", sample, name, len(cig_junctions)
            )
            if config.breakpoint.hidden_splits and len(ev.sr["pos"]):
                recovered = hidden[name]
                junctions = merge_junction_sets(junctions, recovered)
                logger.info(
                    "%s %s: %d hidden-split junctions recovered (%d DUP)",
                    sample, name, len(recovered),
                    sum(1 for j in recovered if j.svtype == "DUP"),
                )

        contig_calls = reconcile(
            name, segments, junctions, bin_size, ploidy[name], config
        )
        data = ContigData(
            ratio=ratio_c, mask=mask[name],
            baf_pos=pos, baf_vaf=vaf,
            bin_size=bin_size, ploidy=ploidy[name],
            mean_depth=coverage,
            sigma0=hmm.fit_sigma0(ratio_c, mask[name], ploidy[name]),
            extra_sd=extra_sd.get(name),
            par=par,
            pair_min_size=(max(int(config.genotype.ref_pair_min_sigma * insert.sigma),
                               config.genotype.ref_pair_min_bp)
                           if insert.sigma else 2**62),
        )
        # reference reads / pairs at each call's breakpoints (store schema 0.8):
        # the beta-binomial junction term, the same counts the cohort genotyper reads
        ref_span = ref_gap = junc = None
        if slider is not None and run_store is not None:
            ref_span, ref_gap = store_tracks(run_store, name)
            if ref_span is not None and ev is not None:
                junc = junction_arrays(ev.sr, ev.cig)
        for call in contig_calls:
            if call.source != "INSERT":  # INSERT calls are pre-genotyped by the detector
                if ref_span is not None:
                    annotate(call, ref_span, ref_gap, junc, slider,
                             config.genotype.ref_max_slide)
                genotyper.genotype(call, data)

        # sub-insert DELs from the local insert-size shift (no clean junction)
        if ev is not None and ev.ins:
            from .breakpoints.insert_shift import (
                dedupe_against,
                detect_insert_shift_dels,
            )

            ins_calls = detect_insert_shift_dels(
                name, ev.ins["sum"], ev.ins["n"],
                config.extract.insert_bin_size, insert, config.breakpoint,
            )
            ins_calls = dedupe_against(ins_calls, contig_calls)
            logger.info("%s %s: %d insert-shift DEL candidates", sample, name, len(ins_calls))
            contig_calls.extend(ins_calls)
            contig_calls.sort(key=lambda c: (c.start, c.end))
        calls.extend(contig_calls)
        logger.info(
            "%s %s: %d segments, %d junctions -> %d candidates",
            sample, name, len(segments), len(junctions), len(contig_calls),
        )

    vcf_path = out_dir / f"{sample}{RAW_CALLS_SUFFIXES[0]}"
    write_vcf(calls, [by_name[n] for n in call_names], sample, vcf_path, command,
              karyotype=karyo["karyotype"] if karyo else None, aneuploidies=aneu, fasta=fasta)
    logger.info("%s: %d calls -> %s", sample, len(calls), vcf_path)
    # the last step: the store and the VCF are both written
    writer.set_meta(complete=True)
    return vcf_path, store_path
