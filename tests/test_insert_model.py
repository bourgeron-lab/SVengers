"""The insert-size model is sampled across the genome, and a re-call from an evidence store
reads the read length the CRAM scan measured (plan item 2.6b)."""

from __future__ import annotations

import numpy as np
import pysam

from svengers.config import ExtractConfig
from svengers.extract.scan import _fit_windows, fit_insert_model, scan_contig, write_contig_evidence
from svengers.extract.store import EvidenceStoreWriter, InsertModel

CONTIGS = {"chr1": 150_000, "chr2": 50_000, "chr3": 20_000}
P, PROPER, R1, MREV = 0x1, 0x2, 0x40, 0x20


def _fasta(tmp_path):
    rng = np.random.default_rng(7)
    fa = tmp_path / "ref.fa"
    with open(fa, "w") as fh:
        for name, length in CONTIGS.items():
            fh.write(f">{name}\n{''.join(rng.choice(list('ACGT'), length))}\n")
    pysam.faidx(str(fa))
    return str(fa)


def _bam(tmp_path, pairs):
    """Leftmost reads of proper FR pairs, (contig, pos, tlen), 100 bp."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"},
         "SQ": [{"SN": n, "LN": length} for n, length in CONTIGS.items()]}
    )
    tids = {n: i for i, n in enumerate(CONTIGS)}
    path = tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (contig, pos, tlen) in enumerate(sorted(pairs, key=lambda x: (tids[x[0]], x[1]))):
            a = pysam.AlignedSegment(header)
            a.query_name = f"p{i}"
            a.flag = P | PROPER | R1 | MREV
            a.reference_id = a.next_reference_id = tids[contig]
            a.reference_start = pos
            a.next_reference_start = pos + tlen - 100
            a.template_length = tlen
            a.mapping_quality = 60
            a.cigarstring = "100M"
            a.query_sequence = "ACGT" * 25
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(a)
    pysam.index(str(path))
    return str(path)


def test_fit_windows_tile_the_genome():
    w = _fit_windows(CONTIGS, 4)
    assert w == [("chr1", 0, 55_000), ("chr1", 55_000, 110_000), ("chr1", 110_000, 150_000),
                 ("chr2", 15_000, 50_000)]
    # more windows than bases: every base once, none empty
    tiny = _fit_windows({"a": 3, "b": 2}, 10)
    assert [(c, s, e) for c, s, e in tiny] == [("a", 0, 1), ("a", 1, 2), ("a", 2, 3),
                                               ("b", 0, 1), ("b", 1, 2)]


def test_insert_model_is_sampled_across_the_genome(tmp_path):
    """The first 30 kb of chr1 hold 15,000 short fragments (300 bp), the rest of the
    genome longer ones (500 bp). Fitted on the first pairs of the file (before 3.0) the
    model saw only the short ones; sampled in windows it sees mostly the long ones,
    each window giving at most its share of the pairs."""
    pairs = [("chr1", pos, 300) for pos in range(0, 30_000, 2)]
    pairs += [("chr1", pos, 500) for pos in range(30_000, 149_000, 10)]
    pairs += [("chr2", pos, 500) for pos in range(0, 49_000, 10)]
    bam = _bam(tmp_path, pairs)
    cfg = ExtractConfig(insert_fit_pairs=12_000, insert_fit_windows=4)
    model = fit_insert_model(bam, _fasta(tmp_path), CONTIGS, cfg)
    assert model.mu == 500.0
    assert model.n_pairs == 12_000          # 3,000 per window
    assert model.read_length == 100.0
    # one window: the old behaviour, the start of the genome
    one = fit_insert_model(bam, _fasta(tmp_path), CONTIGS,
                           ExtractConfig(insert_fit_pairs=12_000, insert_fit_windows=1))
    assert one.mu == 300.0


def test_a_recall_reads_the_stored_read_length(tmp_path):
    """`call --evidence-store` builds its insert model from the store, read length included
    (schema 0.8); a store without one (older schema) falls back to 150."""
    from svengers.call import _junction_source

    bam = _bam(tmp_path, [("chr1", 1_000, 2_000)])
    ev = scan_contig(bam, _fasta(tmp_path), "chr1", CONTIGS["chr1"],
                     InsertModel(mu=400.0, sigma=40.0, n_pairs=1, read_length=100.0),
                     ExtractConfig())
    for name, rl, expected in (("new", 101.0, 101.0), ("old", None, 150.0)):
        path = tmp_path / f"{name}.evidence.zarr"
        w = EvidenceStoreWriter(path, "S", "ref", 100)
        write_contig_evidence(w, ev)
        w.set_meta(insert_mu=400.0, insert_sigma=40.0, insert_n_pairs=1, read_length=rl)
        _src, insert = _junction_source(str(path), {"chr1": CONTIGS["chr1"]})
        assert insert.read_length == expected
        assert (insert.mu, insert.sigma) == (400.0, 40.0)
