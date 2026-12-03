"""Clips verified across a deletion (svengers.genotype.clipverify), the srv table column
and cohort-filter's UnverifiedJunction."""

import numpy as np

from svengers.cohort.genotyper import StoreGenotyper
from svengers.extract.store import SR_LEFT_CLIP, SR_RIGHT_CLIP
from svengers.genotype.clipverify import CLIP_SLOP, count_verified, encode, is_verified

RNG = np.random.default_rng(7)
REF_TEXT = "".join(RNG.choice(list("ACGT"), 20_000))
REF = encode(REF_TEXT)
S, E = 5_000, 5_400            # a 400 bp deletion [S, E)


def _mutate(seq: str, n: int) -> str:
    out = list(seq)
    for k in range(n):
        i = 2 + 4 * k
        out[i] = "A" if out[i] != "A" else "C"
    return "".join(out)


def test_right_and_left_clips_across_the_deletion():
    # right clip at the start: the clipped bases are the reference after the end
    assert is_verified(REF, S, True, encode(REF_TEXT[E:E + 40]), E - S)
    # left clip at the end: the clipped bases are the reference before the start
    assert is_verified(REF, E, False, encode(REF_TEXT[S - 40:S]), E - S)
    # a breakpoint a few bp off (another representation of the event) still verifies
    assert is_verified(REF, S + 6, True, encode(REF_TEXT[E + 6:E + 46]), E - S)
    # two mismatches pass, three do not
    assert is_verified(REF, S, True, encode(_mutate(REF_TEXT[E:E + 40], 2)), E - S)
    assert not is_verified(REF, S, True, encode(_mutate(REF_TEXT[E:E + 40], 3)), E - S)
    # noise, and the right sequence on the wrong side of the deletion
    assert not is_verified(REF, S, True, encode("".join(RNG.choice(list("ACGT"), 40))), E - S)
    assert not is_verified(REF, S, True, encode(REF_TEXT[S:S + 40]), E - S)
    # too far from the expected place, too short, all N
    off = CLIP_SLOP + 30
    assert not is_verified(REF, S, True, encode(REF_TEXT[E + off:E + off + 40]), E - S)
    assert not is_verified(REF, S, True, encode(REF_TEXT[E:E + 12]), E - S)
    assert not is_verified(REF, S, True, encode("N" * 40), E - S)


def _clips(rows):
    """(pos, side, offsets, blob) of clip rows (pos, side, sequence), sorted by pos."""
    rows = sorted(rows)
    pos = np.array([r[0] for r in rows], np.int64)
    side = np.array([r[1] for r in rows], np.uint8)
    seqs = [r[2].encode() for r in rows]
    off = np.zeros(len(seqs) + 1, np.int64)
    np.cumsum([len(x) for x in seqs], out=off[1:])
    return pos, side, off, np.frombuffer(b"".join(seqs), np.uint8)


def test_count_verified_counts_the_genotyper_clips_only():
    noise = "".join(RNG.choice(list("ACGT"), 30))
    pos, side, off, blob = _clips([
        (S + 2, SR_RIGHT_CLIP, REF_TEXT[E + 2:E + 32]),   # verified
        (S - 40, SR_RIGHT_CLIP, REF_TEXT[E - 40:E - 10]), # verified (within the 100 bp window)
        (S + 1, SR_RIGHT_CLIP, noise),                    # counted, not verified
        (S, SR_LEFT_CLIP, REF_TEXT[S - 30:S]),            # a left clip at the start: not counted
        (E, SR_LEFT_CLIP, REF_TEXT[S - 30:S]),            # verified
        (E + 300, SR_LEFT_CLIP, REF_TEXT[S - 30:S]),      # outside the window
    ])
    assert count_verified(REF, pos, side, off, blob, S, E, 100, SR_RIGHT_CLIP) == 3


class _Ref:
    def get(self, contig):
        return REF if contig == "chr1" else None


def test_genotyper_measures_small_deletions_only(monkeypatch):
    pos, side, off, blob = _clips([(S, SR_RIGHT_CLIP, REF_TEXT[E:E + 30]),
                                   (E, SR_LEFT_CLIP, REF_TEXT[S - 30:S])])
    g = StoreGenotyper.__new__(StoreGenotyper)
    g._verify_max, g._refseq = 1000, _Ref()
    monkeypatch.setattr(g, "_junction_arrays", lambda c: {"sr_pos": pos, "sr_side": side})
    monkeypatch.setattr(g, "_clip_seqs", lambda c: (off, blob))
    assert g._verified_clips("chr1", S, E, "DEL", 2, True) == 2
    assert g._verified_clips("chr1", S, E, "DEL", 0, True) == 0       # nothing to check
    assert g._verified_clips("chr1", S, E, "DUP", 2, True) == -1      # DEL only
    assert g._verified_clips("chr1", S, S + 1000, "DEL", 2, True) == -1  # from 1 kb: no
    assert g._verified_clips("chr1", S, E, "DEL", 2, False) == -1     # no junction track
    assert g._verified_clips("chr2", S, E, "DEL", 2, True) == -1      # contig not in FASTA
    g._verify_max = 0                                                 # off (or no reference)
    assert g._verified_clips("chr1", S, E, "DEL", 2, True) == -1


def _row(sample, site, gt, sr, srv):
    return {"site_id": site, "contig": "chr1", "start": 0, "end": 0, "svtype": "DEL",
            "sample": sample, "gt": gt, "gq": 60, "cn": 2, "cnq": 0.9, "rd": 1.0, "pe": 0,
            "sr": sr, "cig": 0, "baf_n": 0, "baf_dev": "", "own": 0, "rq": 30, "pl": "",
            "srv": srv}


def test_table_column_round_trip_and_older_tables(tmp_path):
    from svengers.cohort.gtable import TableBuilder, open_table, save_table

    tb = TableBuilder(3)
    tb.set_row(0, _row("A", "s0", "0/1", 12, 7))
    tb.set_row(1, _row("A", "s1", "0/1", 12, ""))     # not measured
    tb.save(tmp_path / "a.gt.npz", "A", "d")
    assert open_table(tmp_path / "a.gt.npz")["srv"].tolist() == [7, 65535, 65535]
    old = {k: v for k, v in tb.cols.items() if k != "srv"}
    save_table(tmp_path / "old.gt.npz", old, "A", "d", 2)
    t = open_table(tmp_path / "old.gt.npz")
    assert not t.has("srv") and t["srv"].tolist() == [65535] * 3


def test_cohort_filter_flags_unverified_small_deletions(tmp_path):
    """Ten genomes, four carriers at each DEL site: 500 bp whose clips never verify
    -> UnverifiedJunction; 500 bp with half of them verified, 2 kb whose clips never
    verify, and 500 bp from tables without the column -> not flagged."""
    import pysam

    from svengers.cohort.gtable import SiteList, TableBuilder
    from svengers.cohort.metrics import run_cohort_filter
    from svengers.vcfout import add_coords_line, sv_record

    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=5_000_000)
    header.add_line('##ALT=<ID=DEL,Description="DEL">')
    add_coords_line(header)
    for key, num, typ in (("SVTYPE", "1", "String"), ("SVLEN", "1", "Integer"),
                          ("END", "1", "Integer"), ("NSAMPLES", "1", "Integer")):
        header.info.add(key, num, typ, key)
    spec = [("bad", 100_000, 100_500, 0), ("good", 200_000, 200_500, 5),
            ("large", 300_000, 302_000, 0), ("old", 400_000, 400_500, None)]
    sites = tmp_path / "sites.vcf.gz"
    with pysam.VariantFile(str(sites), "wz", header=header) as out:
        for sid, s, e, _ in spec:
            rec = sv_record(out, "chr1", s, e, "DEL", sid)
            rec.info["NSAMPLES"] = 4
            out.write(rec)
    pysam.tabix_index(str(sites), preset="vcf", force=True)
    digest = SiteList(sites, ids=False).digest
    paths = []
    for k in range(10):
        tb = TableBuilder(len(spec))
        for i, (sid, _s, _e, srv) in enumerate(spec):
            carrier = k < 4
            tb.set_row(i, _row(f"S{k}", sid, "0/1" if carrier else "0/0", 10 if carrier else 1,
                               "" if srv is None else (srv if carrier else 0)))
        p = tmp_path / f"S{k}.gt.npz"
        tb.save(p, f"S{k}", digest)
        paths.append(p)
    counts = run_cohort_filter(sites, paths, tmp_path / "c.vcf.gz", hwe_priors=False)
    with pysam.VariantFile(str(tmp_path / "c.vcf.gz")) as v:
        recs = {r.id: r for r in v}
    assert list(recs["bad"].filter.keys()) == ["UnverifiedJunction"]
    assert recs["bad"].info["JUNC_VCLIPS"] == 40 and recs["bad"].info["JUNC_VERIFIED"] == 0
    assert recs["good"].info["JUNC_VERIFIED"] == 0.5 and recs["good"].info["JUNC_VCARRIERS"] == 4
    assert "UnverifiedJunction" not in recs["good"].filter.keys()
    assert "UnverifiedJunction" not in recs["large"].filter.keys()
    assert "JUNC_VCLIPS" not in recs["large"].info
    assert "UnverifiedJunction" not in recs["old"].filter.keys()
    assert counts["unverified"] == 1
    # off
    counts = run_cohort_filter(sites, paths, tmp_path / "off.vcf.gz", hwe_priors=False,
                               trio={"verify_max_frac": 0})
    assert counts["unverified"] == 0
