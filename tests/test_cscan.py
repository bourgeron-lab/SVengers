"""The compiled scan helpers (svengers/extract/_cscan.pyx) against their pure-Python
equivalents, on synthetic BAM and CRAM files built with pysam."""

import importlib
import random

import pysam
import pytest

from svengers.extract import cscan

CONTIG = "chr1"
CONTIG_LEN = 20_000
SEED = 11

# CIGARs the helpers must read: soft clips at either or both ends, hard clips outside
# them (a soft clip behind a hard clip is not a leading operation), indels, skips
CIGARS = [
    "100M", "12S88M", "88M12S", "5S85M10S", "5H10S85M", "85M10S5H", "5H90M5H", "3H97M",
    "40M200D60M", "50M2I48M", "30M500N70M", "1S99M", "99M1S", "20S30M2D30M20S",
    "10=1X89=", "60M3D20M1I19M",
]

FLAG_CHOICES = [
    0x1 | 0x2 | 0x20 | 0x40,             # proper pair, read 1
    0x1 | 0x2 | 0x10 | 0x80,             # proper pair, reverse read 2
    0x1 | 0x40,                          # paired, not proper
    0x1 | 0x10 | 0x20 | 0x80,
    0x1 | 0x8 | 0x40,                    # mate unmapped
    0x1 | 0x2 | 0x40 | 0x400,            # duplicate
    0x1 | 0x2 | 0x40 | 0x200,            # QC fail
    0x1 | 0x2 | 0x40 | 0x100,            # secondary
    0x1 | 0x2 | 0x40 | 0x800,            # supplementary
    0x1 | 0x2 | 0x10 | 0x80 | 0x800,
    0,                                   # single end
    0x10,
]


def _qlen(cigar: str) -> int:
    n, total = "", 0
    for c in cigar:
        if c.isdigit():
            n += c
        else:
            if c in "MIS=X":
                total += int(n)
            n = ""
    return total


def _reference(rng: random.Random) -> str:
    return "".join(rng.choice("ACGT") for _ in range(CONTIG_LEN))


def _records(header: pysam.AlignmentHeader, ref: str, rng: random.Random):
    """~3,000 mapped records over the contig, plus unmapped reads placed at their
    mate's position (no CIGAR) and a few unplaced ones (fetched by no region)."""
    recs = []
    for i in range(3_000):
        cigar = rng.choice(CIGARS)
        flag = rng.choice(FLAG_CHOICES)
        pos = rng.randrange(0, CONTIG_LEN - 1_000)
        recs.append((pos, i, flag, cigar))
    for i in range(3_000, 3_200):  # unmapped, placed with its mate
        recs.append((rng.randrange(0, CONTIG_LEN - 1_000), i, 0x1 | 0x4 | 0x80, None))
    recs.sort()
    out = []
    for pos, i, flag, cigar in recs:
        a = pysam.AlignedSegment(header)
        a.query_name = f"read{i}"
        a.flag = flag
        a.reference_id = 0
        a.reference_start = pos
        n = _qlen(cigar) if cigar else 100
        a.query_sequence = "".join(rng.choice("ACGT") for _ in range(n))
        a.query_qualities = pysam.qualitystring_to_array("I" * n)
        if cigar:
            a.cigarstring = cigar
            a.mapping_quality = rng.choice([0, 5, 20, 60])
        else:
            a.mapping_quality = 0
        if flag & 0x1:
            a.next_reference_id = 0
            a.next_reference_start = min(pos + rng.randrange(0, 600), CONTIG_LEN - 1)
        out.append(a)
    for i in range(5):  # unplaced unmapped reads, at the end of the file
        a = pysam.AlignedSegment(header)
        a.query_name = f"unplaced{i}"
        a.flag = 0x4
        a.reference_id = -1
        a.reference_start = -1
        a.query_sequence = "ACGT" * 25
        a.query_qualities = pysam.qualitystring_to_array("I" * 100)
        out.append(a)
    return out


@pytest.fixture(scope="module")
def alignments(tmp_path_factory):
    """The same records written as an indexed BAM and an indexed CRAM."""
    d = tmp_path_factory.mktemp("cscan")
    rng = random.Random(SEED)
    ref = _reference(rng)
    fasta = d / "ref.fa"
    fasta.write_text(f">{CONTIG}\n" + "\n".join(ref[i:i + 60] for i in range(0, len(ref), 60)) + "\n")
    pysam.faidx(str(fasta))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": CONTIG, "LN": CONTIG_LEN}]}
    )
    records = _records(header, ref, rng)
    paths = {}
    for kind, mode in (("bam", "wb"), ("cram", "wc")):
        path = d / f"reads.{kind}"
        with pysam.AlignmentFile(
            str(path), mode, header=header, reference_filename=str(fasta)
        ) as out:
            for a in records:
                out.write(a)
        pysam.index(str(path))
        paths[kind] = str(path)
    return paths, str(fasta)


def _clip_lengths_py(rec: pysam.AlignedSegment) -> tuple[int, int]:
    """What scan_contig reads (svengers/extract/scan.py): the first and the last CIGAR
    operation, a soft clip (op 4) giving its length."""
    cigar = rec.cigartuples
    if not cigar:
        return 0, 0
    op0, len0 = cigar[0]
    opn, lenn = cigar[-1]
    return (len0 if op0 == 4 else 0), (lenn if opn == 4 else 0)


def _count_flags_py(af: pysam.AlignmentFile, contig, start=None, stop=None) -> dict:
    counts = dict.fromkeys(
        ("records", *cscan.FLAG_NAMES, "n_reads", "evidence", "left_soft_clip",
         "right_soft_clip"),
        0,
    )
    for rec in af.fetch(contig, start, stop):
        flag = rec.flag
        counts["records"] += 1
        for bit, name in enumerate(cscan.FLAG_NAMES):
            if flag & (1 << bit):
                counts[name] += 1
        if flag & (0x4 | 0x100 | 0x200 | 0x400):
            continue
        counts["n_reads"] += 1
        if flag & 0x800:
            continue
        counts["evidence"] += 1
        left, right = _clip_lengths_py(rec)
        counts["left_soft_clip"] += left > 0
        counts["right_soft_clip"] += right > 0
    return counts


def _open(path: str, fasta: str) -> pysam.AlignmentFile:
    return pysam.AlignmentFile(path, "r", reference_filename=fasta)


def test_built_against_the_installed_pysam():
    assert cscan.PYSAM_BUILD_VERSION == pysam.__version__


@pytest.mark.parametrize(
    "cigar, expected",
    [
        ("100M", (0, 0)),
        ("12S88M", (12, 0)),
        ("88M12S", (0, 12)),
        ("5S85M10S", (5, 10)),
        ("5H10S85M", (0, 0)),    # hard clip outermost: not a leading soft clip
        ("85M10S5H", (0, 0)),
        ("5H90M5H", (0, 0)),
        ("20S30M2D30M20S", (20, 20)),
        ("40M200D60M", (0, 0)),
    ],
)
def test_clip_lengths_cases(cigar, expected):
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": CONTIG, "LN": CONTIG_LEN}]})
    a = pysam.AlignedSegment(header)
    a.reference_id = 0
    a.reference_start = 100
    a.query_sequence = "A" * _qlen(cigar)
    a.cigarstring = cigar
    assert cscan.clip_lengths(a) == expected == _clip_lengths_py(a)


def test_clip_lengths_without_cigar():
    a = pysam.AlignedSegment()
    a.flag = 0x4
    assert a.cigartuples is None
    assert cscan.clip_lengths(a) == (0, 0) == _clip_lengths_py(a)
    with pytest.raises(TypeError):
        cscan.clip_lengths(None)


@pytest.mark.parametrize("kind", ["bam", "cram"])
def test_clip_lengths_match_python_on_every_record(alignments, kind):
    paths, fasta = alignments
    n = 0
    with _open(paths[kind], fasta) as af:
        for rec in af.fetch(until_eof=True):
            assert cscan.clip_lengths(rec) == _clip_lengths_py(rec), rec.to_string()
            n += 1
    assert n == 3_205


@pytest.mark.parametrize("kind", ["bam", "cram"])
@pytest.mark.parametrize(
    "region", [(None, None), (0, 5_000), (4_321, 12_345), (19_500, 20_000)]
)
def test_count_flags_match_python(alignments, kind, region):
    paths, fasta = alignments
    with _open(paths[kind], fasta) as af:
        compiled = cscan.count_flags(af, CONTIG, *region)
    with _open(paths[kind], fasta) as af:
        reference = _count_flags_py(af, CONTIG, *region)
    assert compiled == reference
    if region == (None, None):
        # every placed record, all categories present in the synthetic file
        assert compiled["records"] == 3_200
        assert compiled["unmapped"] == 200
        for name in ("secondary", "duplicate", "qcfail", "supplementary", "mate_unmapped"):
            assert compiled[name] > 0
        assert 0 < compiled["evidence"] < compiled["n_reads"] < compiled["records"]
        assert compiled["left_soft_clip"] > 0 and compiled["right_soft_clip"] > 0


def test_count_flags_n_reads_is_the_scan_count(alignments):
    """n_reads is scan_contig's n_reads, on the same CRAM."""
    from svengers.config import ExtractConfig
    from svengers.extract.scan import InsertModel, scan_contig

    paths, fasta = alignments
    ev = scan_contig(
        paths["cram"], fasta, CONTIG, CONTIG_LEN, InsertModel(400.0, 50.0, 10_000),
        ExtractConfig(),
    )
    with _open(paths["cram"], fasta) as af:
        assert cscan.count_flags(af, CONTIG)["n_reads"] == ev.n_reads


def test_count_flags_rejects_a_bad_region(alignments):
    paths, fasta = alignments
    with _open(paths["bam"], fasta) as af, pytest.raises(ValueError):
        cscan.count_flags(af, "chrUnknown")


def test_import_refuses_another_pysam(monkeypatch):
    monkeypatch.setattr(pysam, "__version__", "0.0.0")
    with pytest.raises(ImportError, match="compiled against pysam"):
        importlib.reload(cscan)
    monkeypatch.undo()
    importlib.reload(cscan)
