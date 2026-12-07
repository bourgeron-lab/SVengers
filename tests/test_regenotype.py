"""Re-genotyping a sample's calls from its store after the BAF is rewritten."""

import numpy as np
import pysam

from svengers.extract.store import EvidenceStoreWriter
from svengers.genotype.regenotype import regenotype_calls


def _store(path, vaf):
    w = EvidenceStoreWriter(path, sample="S1", reference_id="x", bin_size=1000)
    w.set_meta(mean_depth=30.0, coverage=30.0, ploidy={"chr1": 2})
    depth = np.full(2000, 30.0, np.float32)
    depth[500:600] = 15.0                                   # a heterozygous deletion
    w.write_depth("chr1", depth, depth, np.zeros(2000, bool))
    pos = np.arange(100_000, 1_000_000, 5_000, dtype=np.uint32)
    w.write_baf("chr1", pos, vaf(pos).astype(np.float32), np.full(len(pos), 30, np.uint16))


def _calls(path):
    hdr = pysam.VariantHeader()
    hdr.add_line("##svengers_coords=padded")
    hdr.contigs.add("chr1", length=2_000_000)
    hdr.add_line('##ALT=<ID=DEL,Description="Deletion">')
    for k, n, t in (("SVTYPE", "1", "String"), ("END", "1", "Integer"), ("SOURCE", "1", "String")):
        hdr.info.add(k, n, t, k)
    for k, t in (("GT", "String"), ("GQ", "Integer"), ("CN", "Integer"), ("CNQ", "Float"),
                 ("RD", "Float"), ("PE", "Integer"), ("SR", "Integer"), ("CG", "Integer"),
                 ("BAFN", "Integer"), ("BAFDEV", "Float")):
        hdr.formats.add(k, "1", t, k)
    hdr.add_sample("S1")
    with pysam.VariantFile(str(path), "wz", header=hdr) as vf:
        rec = vf.new_record(contig="chr1", start=499_999, stop=600_000, alleles=("N", "<DEL>"),
                            id="svengers_DEL_1")
        rec.info["SVTYPE"], rec.info["SOURCE"] = "DEL", "DEPTH"
        s = rec.samples["S1"]
        s["GT"], s["GQ"], s["PE"], s["SR"], s["CG"] = (0, 1), 7, 0, 0, 0
        s["BAFN"], s["BAFDEV"] = 2, 0.05                    # stale: an old, sparse BAF
        vf.write(rec)


def test_regenotype_takes_the_rewritten_baf(tmp_path):
    """A heterozygous deletion has no heterozygous site: with a BAF that has
    them elsewhere and none inside, BAFN is 0 there; GT/GQ/CN come from depth
    and BAF as at calling time, the junction support is kept."""
    store = tmp_path / "S1.evidence.zarr"
    # hets outside the deletion, hom-alt inside (loss of heterozygosity)
    _store(store, lambda pos: np.where((pos >= 500_000) & (pos < 600_000), 1.0, 0.5))
    vcf, out = tmp_path / "S1.svengers.vcf.gz", tmp_path / "S1.regeno.vcf.gz"
    _calls(vcf)
    c = regenotype_calls(vcf, store, out)
    assert (c["calls"], c["regenotyped"], c["unchanged"]) == (1, 1, 0)
    rec = next(iter(pysam.VariantFile(str(out))))
    s = rec.samples[0]
    assert s["BAFN"] == 0 and s.get("BAFDEV") is None
    assert s["CN"] == 1 and tuple(s["GT"]) == (0, 1) and s["GQ"] > 7
    assert abs(s["RD"] - 0.5) < 0.01 and s["PE"] == 0
    assert "##svengers_regenotyped=" in str(pysam.VariantFile(str(out)).header)


def test_cohort_genotype_reads_the_original_baf(tmp_path):
    """`svengers baf` keeps the store's original BAF as baf_track. The cohort
    genotyper reads it unless genotype.rewritten_baf is set (the rewritten
    BAF has spurious hets in paralogous loci, each one a mismap penalty under
    a deletion); regenotype reads the rewritten one, its purpose."""
    import dataclasses

    import zarr

    from svengers.cohort.genotyper import StoreGenotyper
    from svengers.config import Config
    from svengers.extract.store import EvidenceStore, write_baf_group

    path = tmp_path / "S1.evidence.zarr"
    _store(path, lambda pos: np.where((pos >= 500_000) & (pos < 600_000), 1.0, 0.5))
    (path / "chr1" / "baf").rename(path / "chr1" / "baf_track")
    pos = np.arange(100_000, 1_000_000, 5_000, dtype=np.uint32)          # hets everywhere
    write_baf_group(zarr.open_group(str(path), mode="r+")["chr1"], pos,
                    np.full(len(pos), 0.5, np.float32), np.full(len(pos), 30, np.uint16))
    store = EvidenceStore(path)

    def baf_n(config, **kw):
        return StoreGenotyper(store, config, **kw).genotype_site(
            "s1", "chr1", 500_000, 600_000, "DEL")["baf_n"]

    cfg = Config()
    assert baf_n(cfg) == 0
    rewritten = dataclasses.replace(cfg, genotype=dataclasses.replace(cfg.genotype, rewritten_baf=True))
    assert baf_n(rewritten) == 20
    assert baf_n(cfg, rewritten_baf=True) == 20
    # a store never rewritten has no baf_track: the same BAF either way
    plain = tmp_path / "S2.evidence.zarr"
    _store(plain, lambda pos: np.full(len(pos), 0.5))
    assert StoreGenotyper(EvidenceStore(plain), cfg).genotype_site(
        "s1", "chr1", 500_000, 600_000, "DEL")["baf_n"] == 20


def test_cohort_genotyper_reads_a_mans_par_at_two_copies(tmp_path):
    """A store normalised on the panel's male profile keeps a man's PAR at 0.5: the
    cohort genotyper reads it at two copies (x 2), so a heterozygous deletion there
    is 0/1 and the rest of the PAR 0/0; outside it, his one X."""
    from svengers.cohort.genotyper import StoreGenotyper
    from svengers.config import Config
    from svengers.extract.store import EvidenceStore

    path = tmp_path / "M.evidence.zarr"
    w = EvidenceStoreWriter(path, sample="M", reference_id="x", bin_size=1000)
    w.set_meta(mean_depth=30.0, coverage=30.0, ploidy={"chrX": 1, "chrY": 1}, pon="panel.zarr")
    depth = np.full(4000, 15.0, np.float32)                 # 0.5: the male profile's level
    depth[1000:1100] = 7.5                                  # het DEL in PAR1
    depth[3200:3300] = 0.0                                  # the X deleted
    w.write_depth("chrX", depth, depth, np.zeros(4000, bool))
    gtr = StoreGenotyper(EvidenceStore(path), Config())
    assert (gtr.ploidy_x, gtr.ploidy_y, gtr.ploidy_par) == (1, 1, 2)

    def gt(start, end):
        return gtr.genotype_site("s", "chrX", start, end, "DEL")["gt"]

    assert gt(1_000_000, 1_100_000) == "0/1"
    assert gt(2_000_000, 2_100_000) == "0/0"
    assert gt(3_200_000, 3_300_000) == "1/1"                # haploid, written 1/1


def test_cohort_genotyper_counts_a_duplications_own_clip_sides(tmp_path):
    """A tandem duplication joins its end back to its start: its reads are
    clipped on the left at the start and on the right at the end, the sides
    make_junctions takes. The cohort genotyper counted the deletion's sides at
    every site, so a carrier with split reads only (no pair: a small DUP) read
    SR 0 (review C5)."""
    from svengers.cohort.genotyper import StoreGenotyper
    from svengers.config import Config
    from svengers.extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP, EvidenceStore

    start, end = 500_000, 500_400              # a 400 bp tandem duplication
    path = tmp_path / "D.evidence.zarr"
    w = EvidenceStoreWriter(path, sample="D", reference_id="x", bin_size=1000)
    w.set_meta(mean_depth=30.0, coverage=30.0, ploidy={"chr1": 2})
    depth = np.full(2000, 30.0, np.float32)
    w.write_depth("chr1", depth, depth, np.zeros(2000, bool))
    w.write_pe("chr1", np.array([], np.int64), np.array([], np.int64), np.array([], np.int64),
               np.array([], np.uint8), np.array([], np.uint8))
    n, stray = 8, 2                             # the junction's clips, and the other sides
    pos = [start] * n + [end] * n + [start] * stray + [end] * stray
    side = ([SR_LEFT_CLIP] * n + [SR_RIGHT_CLIP] * n
            + [SR_RIGHT_CLIP] * stray + [SR_LEFT_CLIP] * stray)
    w.write_sr("chr1", np.array(pos, np.int64), np.array(side, np.uint8),
               np.full(len(pos), 60), np.full(len(pos), 30))
    w.write_cig("chr1", np.array([], np.uint32), np.array([], np.uint32))
    gtr = StoreGenotyper(EvidenceStore(path), Config())

    dup = gtr.genotype_site("s", "chr1", start, end, "DUP")
    assert dup["sr"] == 2 * n                  # was 2 * stray: the deletion's sides
    assert dup["gt"] == "0/1"
    # a deletion at the same breakpoints still counts its own sides
    assert gtr.genotype_site("s", "chr1", start, end, "DEL")["sr"] == 2 * stray
