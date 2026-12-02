import numpy as np
import pytest

from svengers.extract.store import PE_DEL, PE_DUP, EvidenceStore, EvidenceStoreWriter


@pytest.fixture()
def store(tmp_path):
    path = tmp_path / "S1.evidence.zarr"
    w = EvidenceStoreWriter(path, sample="S1", reference_id="deadbeef", bin_size=100)
    w.set_meta(mean_depth=30.0, insert_mu=350.0, insert_sigma=70.0, coverage=30.0)
    raw = np.arange(100, dtype=np.float32)
    corr = raw * 1.1
    mask = np.zeros(100, dtype=bool)
    mask[10:20] = True
    w.write_depth("chr1", raw, corr, mask)
    w.write_baf(
        "chr1",
        np.array([500, 1500, 2500], np.uint32),
        np.array([0.5, 0.33, 1.0], np.float32),
        np.array([30, 25, 40], np.uint16),
    )
    w.write_pe(
        "chr1",
        pos1=np.array([1000, 1050, 5000], np.uint32),
        pos2=np.array([4000, 4020, 9000], np.uint32),
        mate_tid=np.array([0, 0, 0], np.int32),
        orient=np.array([PE_DEL, PE_DEL, PE_DUP], np.uint8),
        mapq=np.array([60, 60, 40], np.uint8),
    )
    w.write_sr(
        "chr1",
        pos=np.array([1200, 1201, 4000], np.uint32),
        side=np.array([1, 1, 0], np.uint8),
        mapq=np.array([60, 55, 60], np.uint8),
        cliplen=np.array([30, 25, 40], np.uint16),
        seqs=[b"ACGT" * 8, b"TTTTT" * 5, b"GGGGCCCC" * 5],
    )
    return EvidenceStore(path)


def test_meta(store):
    assert store.sample == "S1"
    assert store.bin_size == 100
    assert store.insert_model().mu == 350.0


def test_depth_slicing(store):
    raw, corr, mask = store.depth("chr1", 1000, 2100)
    assert len(raw) == 11
    assert raw[0] == 10
    assert mask[0] and not mask[-1]  # bins 10-19 masked, bin 20 not
    full_raw, _, _ = store.depth("chr1")
    assert len(full_raw) == 100


def test_pe_range_query(store):
    pe = store.pe("chr1", 900, 1100)
    assert len(pe["pos1"]) == 2
    assert (pe["orient"] == PE_DEL).all()
    assert len(store.pe("chr1", 6000, 7000)["pos1"]) == 0


def test_sr_and_baf_queries(store):
    sr = store.sr("chr1", 1190, 1210)
    assert len(sr["pos"]) == 2
    baf = store.baf("chr1", 0, 2000)
    assert len(baf["pos"]) == 2
    assert baf["vaf"][0] == pytest.approx(0.5)


def test_sr_seq_roundtrip(store):
    sr = store.sr("chr1", 1190, 1210, with_seq=True)
    assert sr["seq"] == [b"ACGT" * 8, b"TTTTT" * 5]  # sorted with their positions
    sr2 = store.sr("chr1", 3900, 4100, with_seq=True)
    assert sr2["seq"] == [b"GGGGCCCC" * 5]


def test_missing_groups_return_empty(store):
    assert store.has_junction_evidence("chr1")
    assert len(store.baf("chr1", 90_000, 99_000)["pos"]) == 0


def test_junction_flag_false_without_pe(tmp_path):
    w = EvidenceStoreWriter(tmp_path / "S2.zarr", "S2", "ref", 1000)
    w.set_meta(mean_depth=30.0)
    w.write_depth("chr1", np.ones(10, np.float32), np.ones(10, np.float32), np.zeros(10, bool))
    s = EvidenceStore(tmp_path / "S2.zarr")
    assert not s.has_junction_evidence("chr1")


def _snv_vcf(path, records):
    """Single-sample bgzipped, indexed VCF: (contig, pos1, ref, alt, qual, filter, ad[, dp])."""
    import pysam

    hdr = pysam.VariantHeader()
    for c in ("chr1", "chr2"):
        hdr.contigs.add(c, length=1_000_000)
    hdr.add_line('##FILTER=<ID=RefCall,Description="reference call">')
    hdr.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    hdr.add_line('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">')
    hdr.add_line('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">')
    hdr.add_sample("S1")
    with pysam.VariantFile(str(path), "wz", header=hdr) as vf:
        for contig, pos, ref, alt, qual, filt, ad, *dp in records:
            rec = vf.new_record(contig=contig, start=pos - 1, alleles=(ref, alt), qual=qual)
            rec.filter.add(filt)
            rec.samples["S1"]["AD"] = ad
            if dp:
                rec.samples["S1"]["DP"] = dp[0]
            vf.write(rec)
    pysam.tabix_index(str(path), preset="vcf", force=True)


def test_baf_backfill_from_a_deepvariant_vcf(store, tmp_path):
    """DeepVariant 1.9 gives many true heterozygotes a QUAL below 30, which the
    GHFC track drops (an old 75x genome kept 1.6k of its 32k chr20 hets): the
    backfill keeps every PASS SNV with DP >= 10, whatever its QUAL, and drops
    RefCall records, indels and low-depth sites. The previous arrays stay as
    baf_track/; a VCF matching none of the store's contigs changes nothing."""
    from svengers.extract.baf import backfill_baf
    from svengers.extract.store import SCHEMA_VERSION

    vcf = tmp_path / "S1.vcf.gz"
    _snv_vcf(vcf, [
        ("chr1", 101, "A", "G", 45.0, "PASS", (14, 16)),     # het, QUAL >= 30
        ("chr1", 201, "C", "T", 12.0, "PASS", (11, 9)),      # het, QUAL < 30: kept
        ("chr1", 301, "G", "A", 0.0, "RefCall", (30, 6)),    # reference call
        ("chr1", 401, "T", "C", 35.0, "PASS", (3, 4)),       # depth 7 < 10
        ("chr1", 451, "T", "C", 35.0, "PASS", (5, 4), 12),   # AD 9, DP 12: kept
        ("chr1", 501, "A", "AT", 40.0, "PASS", (10, 10)),    # indel
        ("chr1", 601, "G", "C", 50.0, "PASS", (0, 25)),      # hom-alt
    ])
    n_sites, n_het, written = backfill_baf(store.path, str(vcf))
    assert (n_sites, n_het, written) == (4, 3, True)
    s = type(store)(store.path)
    b = s.baf("chr1", 0, 10_000)
    assert b["pos"].tolist() == [100, 200, 450, 600]
    assert b["vaf"].tolist() == pytest.approx([16 / 30, 9 / 20, 4 / 9, 1.0])
    assert b["dp"].tolist() == [30, 20, 12, 25]
    assert s.meta["schema_version"] == SCHEMA_VERSION and s.meta["baf_source"].startswith("vcf:")
    import zarr
    old = zarr.open_group(str(store.path / "chr1" / "baf_track"), mode="r")
    assert old["pos"][:].tolist() == [500, 1500, 2500]
    # done once; --force rewrites without touching baf_track
    assert backfill_baf(store.path, str(vcf)) == (0, 0, False)
    assert backfill_baf(store.path, str(vcf), force=True)[2]
    assert zarr.open_group(str(store.path / "chr1" / "baf_track"), mode="r")["pos"][:].tolist() == [500, 1500, 2500]

    other = tmp_path / "other.vcf.gz"
    _snv_vcf(other, [("chr2", 101, "A", "G", 45.0, "PASS", (14, 16))])
    with pytest.raises(ValueError):
        backfill_baf(store.path, str(other), force=True)
    assert type(store)(store.path).baf("chr1", 0, 10_000)["pos"].tolist() == [100, 200, 450, 600]


def test_evidence_from_store_gives_back_the_scan(store, tmp_path):
    """`call --evidence-store`: the junction evidence of a store, as the CRAM
    scan returned it (writing it again gives the same arrays); a contig the
    store lacks comes back empty; a store without any junction evidence (a
    bedgraph-only run) is refused."""
    from svengers.call import evidence_from_store
    from svengers.extract.store import EvidenceStoreWriter

    insert, ev = evidence_from_store(str(store.path), {"chr1": 10_000, "chr2": 5_000})
    assert (insert.mu, insert.sigma) == (350.0, 70.0)
    e = ev["chr1"]
    assert e.pe["pos1"].tolist() == [1000, 1050, 5000] and e.pe["orient"].tolist() == [PE_DEL, PE_DEL, PE_DUP]
    assert e.sr["pos"].tolist() == [1200, 1201, 4000] and e.sr_seq[2] == b"GGGGCCCC" * 5
    assert e.cig["pos"].tolist() == [] and e.ins == {}
    assert len(ev["chr2"].pe["pos1"]) == 0 and ev["chr2"].sr_seq == []
    out = tmp_path / "again.zarr"
    w = EvidenceStoreWriter(out, sample="S1", reference_id="deadbeef", bin_size=100)
    w.write_pe("chr1", **e.pe)
    w.write_sr("chr1", **e.sr, seqs=e.sr_seq)
    again = EvidenceStore(out)
    assert again.pe("chr1", 0, 10_000)["pos2"].tolist() == [4000, 4020, 9000]
    assert again.sr("chr1", 0, 10_000, with_seq=True)["seq"] == store.sr("chr1", 0, 10_000, with_seq=True)["seq"]

    plain = tmp_path / "plain.zarr"
    w = EvidenceStoreWriter(plain, sample="S1", reference_id="deadbeef", bin_size=100)
    w.set_meta(mean_depth=30.0, insert_mu=0.0, insert_sigma=0.0)
    w.write_depth("chr1", np.ones(10, np.float32), np.ones(10, np.float32), np.zeros(10, bool))
    with pytest.raises(ValueError, match="no junction evidence"):
        evidence_from_store(str(plain), {"chr1": 1_000})


def test_packed_seqs_write_like_lists(tmp_path):
    """write_sr gives the same arrays from packed sequences as from a list
    (reordered by position, a gather chunk smaller than the table)."""
    from svengers.extract.store import PackedSeqs

    rng = np.random.default_rng(1)
    n = 500
    seqs = [bytes(rng.choice(list(b"ACGT"), rng.integers(0, 40)).tolist()) for _ in range(n)]
    rows = dict(pos=rng.integers(0, 1000, n).astype(np.uint32), side=np.zeros(n, np.uint8),
                mapq=np.full(n, 60, np.uint8), cliplen=np.full(n, 20, np.uint16))
    packed = PackedSeqs.from_list(seqs)
    assert len(packed) == n and list(packed) == seqs and packed[7] == seqs[7]
    order = np.argsort(rows["pos"], kind="stable")
    assert list(packed.take(order, chunk=37)) == [seqs[i] for i in order]
    stores = []
    for name, s in (("list", seqs), ("packed", packed)):
        w = EvidenceStoreWriter(tmp_path / f"{name}.zarr", "S", "ref", 100)
        w.write_sr("chr1", **rows, seqs=s)
        stores.append(EvidenceStore(tmp_path / f"{name}.zarr"))
    a, b = (st.root["chr1"]["sr"] for st in stores)
    for k in ("seq_offset", "seq_blob", "pos"):
        assert a[k].dtype == b[k].dtype and np.array_equal(a[k][:], b[k][:])
    got = stores[1].sr_seqs("chr1", 100, 600)
    assert list(got) == stores[0].sr("chr1", 100, 600, with_seq=True)["seq"]


def test_schema_07_store_reads_without_the_08_arrays(store, tmp_path):
    """A schema 0.7 store (no strand, oea, cig_ins, cig end/net, sa,
    read_length, complete): every 0.8 reader leaves the array out or returns
    None; the re-call's reader gives no 0.8 group and writing it back makes
    none up; `svengers baf` keeps such a store at 0.7 and moves an older one
    to 0.7 (what it wrote before 0.8), a 0.8 store staying 0.8."""
    import zarr

    from svengers.call import contig_evidence
    from svengers.extract.baf import backfill_baf
    from svengers.extract.scan import write_contig_evidence

    root = zarr.open_group(str(store.path), mode="r+")
    del root.attrs["complete"]
    root.attrs["schema_version"] = "0.7"
    s = EvidenceStore(store.path)
    assert not s.complete and s.read_length is None
    assert sorted(s.pe("chr1", 0, 10_000, extra=True)) == ["mapq", "mate_tid", "orient", "pos1", "pos2"]
    assert sorted(s.cig("chr1", 0, 10_000, extra=True)) == ["pos", "svlen"]
    assert s.oea("chr1", 0, 10_000) is None and s.sa("chr1", 0, 10_000) is None
    assert s.cig_ins("chr1", 0, 10_000) is None and s.cig_ins_seqs("chr1", 0, 10_000) is None
    assert s.ref_span("chr1") is None and s.ref_gap("chr1", 0, 1000) is None
    assert s.ref_tracks_meta() is None and s.depth_allmq("chr1") is None

    ev = contig_evidence(s, "chr1", 10_000, with_seq=True, full=True)
    assert ev.oea is None and ev.cig_ins is None and ev.sa is None and "strand" not in ev.pe
    assert ev.ref is None
    w = EvidenceStoreWriter(tmp_path / "again.zarr", "S1", "deadbeef", 100)
    write_contig_evidence(w, ev)
    groups = sorted(zarr.open_group(str(tmp_path / "again.zarr"), mode="r")["chr1"].group_keys())
    assert groups == ["cig", "pe", "sr"]

    vcf = tmp_path / "S1.vcf.gz"
    _snv_vcf(vcf, [("chr1", 101, "A", "G", 45.0, "PASS", (14, 16))])
    backfill_baf(store.path, str(vcf))
    assert EvidenceStore(store.path).meta["schema_version"] == "0.7"
    root.attrs["schema_version"] = "0.5"
    backfill_baf(store.path, str(vcf), force=True)
    assert EvidenceStore(store.path).meta["schema_version"] == "0.7"
    root.attrs["schema_version"] = "0.8"
    backfill_baf(store.path, str(vcf), force=True)
    assert EvidenceStore(store.path).meta["schema_version"] == "0.8"


def test_reference_tracks_and_allmq_depth(store, tmp_path):
    """Schema 0.8 ref/ and depth_allmq: the readers give the grid points in [start, end)
    with their counts, and the bins as depth(); attributes first: arrays without their
    attributes (a store being written) read as absent; a re-call copies them."""
    import zarr

    from svengers.call import contig_evidence
    from svengers.extract.scan import write_contig_evidence

    span = (np.arange(400) % 256).astype(np.uint8)       # chr1 of 10 kb at 25 bp
    gap = np.arange(100, dtype=np.uint8)                  # at 100 bp
    allmq = np.arange(100, dtype=np.float32) * 2
    w = EvidenceStoreWriter.append(store.path)
    w.write_ref("chr1", span=span, gap=gap)
    w.write_depth_allmq("chr1", allmq)
    s = EvidenceStore(store.path)
    assert s.ref_span("chr1") is None and s.depth_allmq("chr1") is None
    attrs = dict(ref_span_stride=25, ref_span_anchor=20, ref_span_min_mapq=10,
                 ref_gap_stride=100, ref_gap_z=3.0, ref_gap_mate_rule="span",
                 depth_allmq_source="cram", depth_allmq_min_mapq=0)
    w.set_meta(**attrs)
    s = EvidenceStore(store.path)
    assert s.ref_tracks_meta() == {k: v for k, v in attrs.items() if k.startswith("ref_")}
    got = s.ref_span("chr1", 1000, 1101)
    assert got["pos"].tolist() == [1000, 1025, 1050, 1075, 1100]
    assert got["pos"].dtype == np.uint32 and got["count"].dtype == np.uint8
    assert got["count"].tolist() == span[40:45].tolist()
    assert s.ref_span("chr1", 1001, 1025)["pos"].tolist() == []
    assert s.ref_span("chr1", 9_990, 20_000)["pos"].tolist() == []
    whole = s.ref_span("chr1")
    assert np.array_equal(whole["count"], span) and whole["pos"][-1] == 9_975
    assert s.ref_gap("chr1", 0, 250)["count"].tolist() == [0, 1, 2]
    assert np.array_equal(s.depth_allmq("chr1"), allmq)
    assert s.depth_allmq("chr1", 250, 420).tolist() == [4.0, 6.0, 8.0]
    assert s.ref_span("chr2") is None and s.depth_allmq("chr2") is None

    ev = contig_evidence(s, "chr1", 10_000, with_seq=True, full=True)
    out = tmp_path / "again.zarr"
    write_contig_evidence(EvidenceStoreWriter(out, "S1", "deadbeef", 100), ev)
    g = zarr.open_group(str(out), mode="r")["chr1"]["ref"]
    assert np.array_equal(g["span"][:], span) and np.array_equal(g["gap"][:], gap)


@pytest.mark.parametrize("source, src_bin, bin_size, expected", [
    ("cram", 100, 100, "copy"),
    ("cram", 100, 1000, "sum"),
    ("scan-fallback", 1000, 1000, "copy"),
    ("bedgraph:S1.by1000.q0.bedgraph.gz", 1000, 1000, "copy"),
    ("bedgraph:S1.by1000.q0.bedgraph.gz", 100, 1000, None),   # medians do not add up
    ("cram", 300, 1000, None),
    ("cram", 1000, 100, None),
])
def test_recall_allmq_depth_in_the_new_bins(tmp_path, source, src_bin, bin_size, expected):
    from svengers.call import _depth_allmq_from_store

    length = 10_050
    n_src = -(-length // src_bin)
    values = np.arange(n_src, dtype=np.float32)
    w = EvidenceStoreWriter(tmp_path / "s.zarr", "S1", "deadbeef", src_bin)
    w.write_depth_allmq("chr1", values)
    w.set_meta(depth_allmq_source=source, depth_allmq_min_mapq=0)
    n_bins = {"chr1": -(-length // bin_size), "chr2": 3}
    got, meta = _depth_allmq_from_store(EvidenceStore(tmp_path / "s.zarr"), n_bins, bin_size)
    if expected is None:
        assert got == {} and meta == {}
        return
    assert meta == {"depth_allmq_source": source, "depth_allmq_min_mapq": 0}
    assert sorted(got) == ["chr1"] and got["chr1"].dtype == np.float32
    if expected == "copy":
        assert np.array_equal(got["chr1"], values)
    else:
        assert len(got["chr1"]) == 11
        assert got["chr1"][0] == sum(range(10)) and got["chr1"][-1] == 100.0
        assert got["chr1"].sum() == values.sum()
