"""VCF 4.3 output (symbolic <DEL>/<DUP> records) via pysam, and the one
conversion between VCF and internal coordinates.

Headers written from scratch (``new_header``) say ``VCFv4.3`` (pysam's
default is 4.2) and declare SVLEN and HOMLEN ``Number=.`` as the 4.3 spec does
(``Number=1`` before 3.0: ``info_one`` reads both). REF is the reference base at
POS (``ref_base``; ``N`` without a reference or at an IUPAC code).

Internally an event is 0-based half-open ``[start, end)``: the affected
bases. In the VCF (4.3 spec for symbolic alleles), POS is the padding base
before the event and END its last base, so POS = ``start`` and END = ``end``
in 1-based terms (pysam: ``rec.start = start - 1``, ``rec.stop = end``) and
SVLEN = +/-(end - start). Files carry ``##svengers_coords=padded``
(``##vedette_coords=padded`` before v2.0, when SVengers was Vedette); Vedette
files without it (before v1.4.0) wrote POS = start + 1 and END = end + 1
(htslib sets END = POS + |SVLEN|), and are read with that convention.
"""

from __future__ import annotations

import math
from pathlib import Path

import pysam

from . import __version__
from .legacy import NAMES
from .reference import Contig
from .sexes import region_copies, written_gt
from .variants import CNVCall

FILTER_DEFS = [
    ("MinSize", "Call smaller than the minimum reported size"),
    ("MaxN", "Call overlaps excluded/N regions above threshold"),
    ("LowMap", "Call lies in low-mappability/segdup context without split-read support"),
    ("NoEvidence", "Insufficient supporting evidence"),
    ("PopStdev", "Depth-only call in a population high-variance region"),
    ("LowSQ", "Calibrated quality below threshold"),
    ("CohortArtifact", "Recurrent cohort artifact locus"),
    ("LowPosterior", "Depth-only call with CN posterior below threshold"),
]

INFO_DEFS = [
    ("SVTYPE", "1", "String", "Type of structural variant"),
    ("END", "1", "Integer", "End position of the variant"),
    ("SVLEN", ".", "Integer", "Signed length of the variant"),
    ("CIPOS", "2", "Integer", "Confidence interval around POS (imprecise calls; precise ones: "
                              "the micro-homology the junction can slide over)"),
    ("CIEND", "2", "Integer", "Confidence interval around END (as CIPOS)"),
    ("SOURCE", "1", "String", "Evidence source: DEPTH, JUNCTION or BOTH"),
    ("NBINS", "1", "Integer", "Number of depth bins spanned"),
    ("MASKFRAC", "1", "Float", "Fraction of spanned bins that are masked"),
    ("IMPRECISE", "0", "Flag", "Breakpoints not base-pair resolved"),
    ("HOMLEN", ".", "Integer", "Reference micro-homology length at the junction"),
]

FORMAT_DEFS = [
    ("GT", "1", "String", "Genotype"),
    ("GQ", "1", "Integer", "Genotype quality (phred)"),
    ("SQ", "1", "Float", "Calibrated variant quality from the SVengers filter (phred)"),
    ("CN", "1", "Integer", "Most likely integer copy number"),
    ("CNQ", "1", "Float", "Copy-number posterior probability"),
    ("RD", "1", "Float", "Mean GC-corrected copy ratio over the call"),
    ("PE", "1", "Integer", "Supporting discordant pairs"),
    ("SR", "1", "Integer", "Supporting split/clipped reads"),
    ("CG", "1", "Integer", "Reads carrying the event as a CIGAR deletion"),
    ("IZ", "1", "Float", "Insert-size-shift z-score (INSERT-source calls)"),
    ("IP", "1", "Integer", "Spanning proper pairs behind the insert-shift estimate"),
    ("BAFN", "1", "Integer", "Informative het sites within the call"),
    ("RR", "1", "Integer", "Reference reads spanning the two breakpoints (store ref/span)"),
    ("RP", "1", "Integer", "Reference pairs spanning the two breakpoints (store ref/gap)"),
    ("BAFDEV", "1", "Float", "Mean absolute deviation of het VAF from 0.5"),
]


VCF_VERSION = "VCFv4.3"


def new_header() -> pysam.VariantHeader:
    """An empty ``VCFv4.3`` header. pysam starts every header with htslib's
    ``##fileformat=VCFv4.2`` and the PASS filter, and a second fileformat line
    added after them is not read: both are removed and written again, in order
    (PASS keeps filter id 0)."""
    header = pysam.VariantHeader()
    for rec in list(header.records):
        rec.remove()
    header.add_line(f"##fileformat={VCF_VERSION}")
    header.add_line('##FILTER=<ID=PASS,Description="All filters passed">')
    return header


_ACGT = frozenset("ACGT")


def ref_base(fasta: pysam.FastaFile | None, contig: str, pos: int) -> str:
    """The reference base at the 1-based ``pos`` (a record's POS), upper case;
    ``N`` without a reference, off the contig, or at an IUPAC code (VCF REF is
    one of A, C, G, T, N)."""
    if fasta is None or pos < 1:
        return "N"
    try:
        base = fasta.fetch(contig, pos - 1, pos).upper()
    except (KeyError, ValueError):
        return "N"
    return base if base in _ACGT else "N"


def info_one(rec: pysam.VariantRecord, key: str, default=None):
    """An INFO value as one value: SVLEN and HOMLEN are ``Number=.`` since 3.0
    (pysam returns a tuple), ``Number=1`` before; ``default`` when absent or
    undeclared."""
    try:
        value = rec.info.get(key)
    except (KeyError, ValueError):
        return default
    if isinstance(value, tuple):
        value = value[0] if value else None
    return default if value is None else value


def make_header(contigs: list[Contig], sample: str, command: str = "") -> pysam.VariantHeader:
    header = new_header()
    header.add_line(f"##source=svengers-{__version__}")
    add_coords_line(header)
    if command:
        header.add_line(f"##svengers_command={command}")
    for c in contigs:
        header.contigs.add(c.name, length=c.length)
    header.add_line('##ALT=<ID=DEL,Description="Deletion">')
    header.add_line('##ALT=<ID=DUP,Description="Duplication">')
    for name, desc in FILTER_DEFS:
        header.filters.add(name, None, None, desc)
    for name, number, vtype, desc in INFO_DEFS:
        header.info.add(name, number, vtype, desc)
    for name, number, vtype, desc in FORMAT_DEFS:
        header.formats.add(name, number, vtype, desc)
    header.add_sample(sample)
    return header


COORDS_KEY = "svengers_coords"
COORDS_VALUE = "padded"
# the key written before v2.0 (vedette_coords) marks the same convention
COORDS_KEYS = tuple(f"{n}_coords" for n in NAMES)


def add_coords_line(header: pysam.VariantHeader) -> None:
    """Mark a header as written with the VCF-spec coordinates (module doc)."""
    if not any(r.key in COORDS_KEYS for r in header.records):
        header.add_line(f"##{COORDS_KEY}={COORDS_VALUE}")


def spec_coords(header: pysam.VariantHeader) -> bool:
    """False only for a Vedette file written before v1.4.0 (``##source=vedette``
    without the coordinates line); any other VCF (truth sets, other callers)
    follows the spec. Both names are recognised, old and new
    (``svengers_coords`` / ``vedette_coords``, ``source=svengers*`` /
    ``source=vedette*``)."""
    records = list(header.records)
    if any(r.key in COORDS_KEYS for r in records):
        return True
    return not any(r.key == "source" and str(r.value).startswith(NAMES) for r in records)


def span(rec: pysam.VariantRecord, spec: bool = True) -> tuple[int, int]:
    """Internal 0-based half-open ``[start, end)`` of an SV record.

    Spec: POS is the padding base (``rec.start + 1``) and END the last base
    (``rec.stop``); this also holds for sequence-resolved deletions (REF =
    padding + deleted bases). Legacy (pre-1.4 Vedette) files: ``[rec.start, rec.stop - 1)``.
    """
    if spec:
        return rec.start + 1, max(rec.stop, rec.start + 2)
    return rec.start, max(rec.stop - 1, rec.start + 1)


def sv_record(out, contig: str, start: int, end: int, svtype: str, rec_id: str | None = None,
              svlen: int = 0, fasta: pysam.FastaFile | None = None):
    """New symbolic record for the internal span ``[start, end)``, with SVTYPE
    and SVLEN set (``out``: a VariantFile or VariantHeader). An event at the
    very contig start has no padding base: it is written from base 1. An
    insertion is a point (its bases come before ``start``): END = POS and
    SVLEN = ``svlen``, the inserted length. REF: the base at POS in ``fasta``
    (``N`` without it)."""
    start = max(start, 1)
    ref = ref_base(fasta, contig, start)
    if svtype == "INS":
        rec = out.new_record(contig=contig, start=start - 1, stop=start, alleles=(ref, "<INS>"), id=rec_id)
        rec.info["SVTYPE"] = svtype
        rec.info["SVLEN"] = svlen
        return rec
    end = max(end, start + 1)
    rec = out.new_record(
        contig=contig, start=start - 1, stop=end, alleles=(ref, f"<{svtype}>"), id=rec_id,
    )
    rec.info["SVTYPE"] = svtype
    # htslib recomputes END = POS + |SVLEN| from SVLEN: equal to ``end`` here
    rec.info["SVLEN"] = (end - start) * (1 if svtype in ("DUP", "INV") else -1)
    return rec


def clamp_end(start: int, end: int, length: int | None) -> int:
    """Half-open end bounded by the contig, so the written END stays on it.

    A depth segment's last 1 kb bin overhangs the contig end (dataset_paper:
    24 cohort sites up to 1 kb past chrX/chr12/...).
    """
    if length is not None:
        end = min(end, length)
    return max(end, start + 1)


def _fmt_gt(gt: tuple[int, ...]) -> tuple:
    return (None, None) if gt == (-1, -1) else gt


def write_vcf(
    calls: list[CNVCall],
    contigs: list[Contig],
    sample: str,
    path: str | Path,
    command: str = "",
    karyotype: str | None = None,
    aneuploidies: dict[str, int] | None = None,
    fasta: str | Path | None = None,
) -> None:
    """A sample's calls VCF; ``fasta``: the reference, for REF (``N`` without it)."""
    header = make_header(contigs, sample, command)
    if karyotype:
        # the sex-chromosome karyotype that set the chrX/chrY baseline: an
        # extra or missing X/Y is not called as fragments against XX/XY
        header.add_line(f"##svengers_karyotype={karyotype}")
    if aneuploidies:
        # whole autosomes called against their own copy number (trisomy: 3)
        header.add_line("##svengers_aneuploidy=" + ",".join(f"{c}:{k}" for c, k in aneuploidies.items()))
    order = {c.name: i for i, c in enumerate(contigs)}
    lengths = {c.name: c.length for c in contigs}
    calls = sorted(calls, key=lambda c: (order.get(c.contig, 1_000_000), c.start))

    path = str(path)
    mode = "wz" if path.endswith(".gz") else "w"
    fa = pysam.FastaFile(str(fasta)) if fasta else None
    with pysam.VariantFile(path, mode, header=header) as out:
        for i, call in enumerate(calls):
            end = clamp_end(call.start, call.end, lengths.get(call.contig))
            rec = sv_record(out, call.contig, call.start, end, call.svtype,
                            f"svengers_{call.svtype}_{i + 1}", fasta=fa)
            rec.info["SOURCE"] = call.source
            rec.info["NBINS"] = call.n_bins
            rec.info["MASKFRAC"] = round(call.masked_frac, 4)
            if not call.precise:
                rec.info["IMPRECISE"] = True
            # a precise junction within a micro-homology slides over it
            # (breakpoints.resolve): its CIPOS/CIEND are not (0, 0)
            if not call.precise or tuple(call.cipos) != (0, 0) or tuple(call.ciend) != (0, 0):
                rec.info["CIPOS"] = call.cipos
                rec.info["CIEND"] = call.ciend
            for key, value in call.info_extra.items():
                rec.info[key] = value
            for f in call.filters or ["PASS"]:
                rec.filter.add(f)

            fmt = rec.samples[sample]
            fmt["GT"] = _fmt_gt(call.gt)
            fmt["GQ"] = int(call.gq)
            if not math.isnan(call.sq):
                fmt["SQ"] = round(float(call.sq), 2)
            if call.cn >= 0:
                fmt["CN"] = call.cn
                fmt["CNQ"] = round(call.cn_posterior, 4)
            if not math.isnan(call.mean_ratio):
                fmt["RD"] = round(call.mean_ratio, 4)
            fmt["PE"] = call.pe_support
            fmt["SR"] = call.sr_support
            fmt["CG"] = call.cig_support
            if call.ins_z > 0:
                fmt["IZ"] = round(call.ins_z, 2)
                fmt["IP"] = call.ins_pairs
            fmt["BAFN"] = call.baf_n
            if not math.isnan(call.ref_reads):
                fmt["RR"] = int(round(call.ref_reads))
                fmt["RP"] = int(round(call.ref_pairs))
            if not math.isnan(call.baf_dev):
                fmt["BAFDEV"] = round(call.baf_dev, 4)
            out.write(rec)
    if fa is not None:
        fa.close()
    if mode == "wz":
        pysam.tabix_index(path, preset="vcf", force=True)


BND_FILTERS = [
    ("Subtelomeric", "A junction end within 500 kb of a contig end"),
    ("LowSupport", "Fewer than BND_PASS_PE discordant pairs"),
    ("NoisyGenome", "Same-strand junction of a genome with more than "
                    "BND_NOISY_SAME_STRAND kept same-strand junctions, or "
                    "inter-chromosomal junction of a genome with more than "
                    "BND_NOISY_TRA of them with BND_PASS_PE pairs or more and split "
                    "reads at both ends"),
    ("Common", "Same-strand junction in 1 % of the run or more, with 12 pairs or "
               "more: a common inversion"),
]
# On 100 dataset_paper trios, kept junctions found in the child and in neither
# parent (de novo ones being very rare: noise) per trio: inter-chromosomal
# ~180 with 4-7 pairs, 2.9 with 8-11, 0.2 with 12 or more (inherited: 2.4).
# Same-strand junctions with split reads at both ends and 12 pairs or more,
# on 637 dataset_paper and 94 PMS trios: 1.32 and 1.35 per child are in a
# parent, 0.031 and 0.074 in the child alone (unrelated parents match 36 %
# of them: population inversions, not chance). Their noise is in a few
# genomes: a median genome has 7 kept same-strand junctions (PMS 11), 67 of
# 2,670 have more than 500, and children above it 46 child-only ones each.
# Inter-chromosomal junctions with split reads at both ends and 12 pairs or
# more (v2.1.4 production): a median genome has 1, the most of 2,984 others
# 47, and five genomes of one sequencing batch 136 to 253; in their three
# children 11 of 635 are in a parent, against 829 of 889 in the 646 others.
# Flagging them in every genome above BND_NOISY_SAME_STRAND instead would also
# take 56 from 19 other children, 49 of them in a parent.
BND_PASS_PE = 12
BND_NOISY_SAME_STRAND = 500
BND_NOISY_TRA = 100


def noisy_genome(bnds: list) -> bool:
    """Too many same-strand junctions to trust one (chimeric library)."""
    return sum(1 for b in bnds if b.kind != "TRA" and b.flag == "") > BND_NOISY_SAME_STRAND


def noisy_tra_genome(bnds: list) -> bool:
    """Too many well-supported inter-chromosomal junctions to trust one."""
    return sum(1 for b in bnds if b.kind == "TRA" and b.flag == "" and b.pe >= BND_PASS_PE
               and {b.side_a, b.side_b} <= {"L", "R"}) > BND_NOISY_TRA


def bnd_filter(b, noisy: bool = False, noisy_tra: bool = False) -> str:
    """FILTER of a junction written as a standalone call; `noisy`: the
    genome's same-strand junctions are noise (`noisy_genome`), `noisy_tra`:
    its inter-chromosomal ones are (`noisy_tra_genome`). A junction at a
    loss's breakpoint is read with any support by `svengers bnd`: there, a
    chance junction within 10 kb is ~1 in 1,000."""
    if b.flag == "subtelomeric":
        return "Subtelomeric"
    if b.flag == "common":
        return "Common"
    if (noisy_tra if b.kind == "TRA" else noisy):
        return "NoisyGenome"
    return "PASS" if b.pe >= BND_PASS_PE else "LowSupport"


def breakend_alt(ref: str, side: str, mate_contig: str, mate_pos: int, mate_side: str) -> str:
    """VCF breakend ALT of a junction end. `side` "R": the sequence left of
    the breakend is joined (reads clipped on its right), "L": the sequence
    right of it; `mate_pos` is the mate's 1-based breakend base."""
    b = "[" if mate_side == "L" else "]"
    mate = f"{b}{mate_contig}:{mate_pos}{b}"
    return f"{ref}{mate}" if side == "R" else f"{mate}{ref}"


def breakend_pos(pos: int, side: str) -> int:
    """1-based base of a breakend at the store's clip position: a right clip
    starts at ``pos`` (the last kept base is ``pos``, 1-based), a left clip's
    first aligned base is ``pos`` (0-based)."""
    return pos if side == "R" else pos + 1


def write_bnd_vcf(bnds: list, contigs: list[Contig], sample: str, path: str | Path,
                  fasta: str | Path, command: str = "", ploidy: dict | None = None) -> int:
    """Junctions of `svengers bnd` (bnd.Bnd) as VCF breakend pairs (two records
    per junction, MATEID / EVENT). Junctions whose ends have no split-read
    pileup have no orientation (pairs are stored without strands) and are
    left to the TSV. Returns the number of junctions written.

    GT: the sample carries the junction, ``0/1`` (its zygosity is not
    estimated), ``1`` where it has one copy (``ploidy``: the store's contig ->
    copies; a man's chrX outside the PARs and his chrY). Before 3.0, ``./.``,
    which tools read as no call."""
    header = make_header(contigs, sample, command)
    for name, desc in BND_FILTERS:
        header.filters.add(name, None, None, desc)
    header.info.add("MATEID", ".", "String", "ID of the mate breakend")
    header.info.add("EVENT", "1", "String", "ID of the junction")
    header.info.add("KIND", "1", "String",
                    "TRA: between contigs; INV: same-strand pairs on both sides; FOLD: on one side")
    order = {c.name: i for i, c in enumerate(contigs)}
    noisy, noisy_tra = noisy_genome(bnds), noisy_tra_genome(bnds)
    ref = pysam.FastaFile(str(fasta))
    recs = []
    placed = [b for b in bnds if {b.side_a, b.side_b} <= {"L", "R"}]
    for i, b in enumerate(placed, 1):
        ends = ((b.contig_a, b.pos_a, b.side_a, b.sr_a), (b.contig_b, b.pos_b, b.side_b, b.sr_b))
        for k, ((c, p, sd, sr), (mc, mp, msd, _)) in enumerate((ends, ends[::-1]), 1):
            pos1 = breakend_pos(p, sd)
            base = ref_base(ref, c, pos1)
            recs.append((order.get(c, 1_000_000), pos1, c, base,
                         breakend_alt(base, sd, mc, breakend_pos(mp, msd), msd),
                         f"svengers_BND_{i}_{k}", f"svengers_BND_{i}_{3 - k}", f"svengers_BND_{i}",
                         b, sr))
    recs.sort(key=lambda r: (r[0], r[1]))
    path = str(path)
    mode = "wz" if path.endswith(".gz") else "w"
    with pysam.VariantFile(path, mode, header=header) as out:
        for _, pos1, c, base, alt, rid, mate, event, b, sr in recs:
            rec = out.new_record(contig=c, start=pos1 - 1, stop=pos1, alleles=(base, alt), id=rid)
            rec.info["SVTYPE"] = "BND"
            rec.info["MATEID"] = mate
            rec.info["EVENT"] = event
            rec.info["KIND"] = b.kind
            rec.filter.add(bnd_filter(b, noisy, noisy_tra))
            fmt = rec.samples[sample]
            fmt["GT"] = written_gt((0, 1), region_copies(ploidy or {}, c, pos1 - 1, pos1))
            fmt["PE"] = b.pe
            fmt["SR"] = sr
            out.write(rec)
    if mode == "wz":
        pysam.tabix_index(path, preset="vcf", force=True)
    return len(placed)
