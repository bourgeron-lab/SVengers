from svengers.config import load_config
from svengers.filter.hard_filters import hard_filter_tags


def _feats(**kw):
    base = {"exclude_ovl": 0.0, "maskfrac": 0.0, "segdup_ovl": 0.0, "pe": 0.0, "sr": 0.0,
            "cig": 0.0, "ins_pairs": 0.0, "n_bins_informative": 5.0, "is_dup": 0.0}
    return {**base, **kw}


def test_pon_masked_deletion_with_junction_evidence_is_not_maxn():
    """Bins masked by the PoN (population-variable) must not hard-filter a junction-supported
    deletion below 10 kb; depth-only calls, larger calls, duplications and N/exclude overlaps
    still get MaxN."""
    f = load_config(None).filter
    masked = _feats(maskfrac=1.0, n_bins_informative=0.0)
    assert "MaxN" not in hard_filter_tags(dict(masked, pe=4, sr=6), 3_000, f)
    assert "MaxN" not in hard_filter_tags(dict(masked, cig=2), 9_999, f)
    assert "MaxN" in hard_filter_tags(masked, 3_000, f)                        # no junction evidence
    assert "MaxN" in hard_filter_tags(dict(masked, pe=5, sr=2), 2_150_000, f)  # pericentromeric artefact
    assert "MaxN" in hard_filter_tags(dict(masked, pe=4, sr=6), 10_000, f)
    assert "MaxN" in hard_filter_tags(_feats(exclude_ovl=0.5, pe=4, sr=6), 3_000, f)
    assert "MaxN" in hard_filter_tags(dict(masked, pe=4, sr=6, is_dup=1.0), 600, f)  # DUP: no exemption
    assert "MaxN" not in hard_filter_tags(_feats(maskfrac=0.7), 3_000, f)


def test_large_informative_deletion_is_not_lowmap():
    """A deletion between segmental-duplication blocks (1q21.1) with >= 500
    unmasked depth bins keeps clear of LowMap; a DUP or a short run does not."""
    f = load_config(None).filter
    sd = dict(segdup_ovl=0.8, maskfrac=0.67)
    assert "LowMap" not in hard_filter_tags(_feats(n_bins_informative=1950.0, **sd), 5_900_000, f)
    assert "LowMap" in hard_filter_tags(_feats(n_bins_informative=200.0, **sd), 600_000, f)
    assert "LowMap" in hard_filter_tags(_feats(n_bins_informative=1950.0, is_dup=1.0, **sd),
                                        5_900_000, f)


def test_filter_reads_zero_format_values_as_values(tmp_path):
    """CN 0 (a homozygous deletion), CNQ 0.0 and BAFDEV 0.0 reach the features as 0, not as
    missing (review C1: `fmt.get("CN") or -1` made CN 0 a -1, so the depth features compared
    an empty region with half the depth and the CN 0-1 rescue rules never saw it). The three
    values need not agree with each other here: the test reads the plumbing."""
    import csv

    import numpy as np
    import pysam

    from svengers.config import Config
    from svengers.extract.store import EvidenceStoreWriter
    from svengers.filter.pipeline import fmt_value, run_filter
    from svengers.reference import Contig
    from svengers.vcfout import make_header, sv_record

    w = EvidenceStoreWriter(tmp_path / "S1.evidence.zarr", sample="S1", reference_id="x",
                            bin_size=1000)
    w.set_meta(mean_depth=30.0, coverage=30.0, ploidy={"chr1": 2})
    depth = np.full(2000, 30.0, np.float32)
    depth[500:520] = 0.0                                     # no reads left over 20 kb
    w.write_depth("chr1", depth, depth, np.zeros(2000, bool))
    vcf, out = tmp_path / "S1.svengers.vcf.gz", tmp_path / "S1.filtered.vcf.gz"
    hdr = make_header([Contig("chr1", 2_000_000, "autosome")], "S1")
    with pysam.VariantFile(str(vcf), "wz", header=hdr) as vf:
        for i, (cn, cnq, bafdev) in enumerate([(0, 0.0, 0.0), (None, None, None)]):
            rec = sv_record(vf, "chr1", 500_000, 520_000, "DEL", f"svengers_DEL_{i}")
            rec.info["SVTYPE"], rec.info["SOURCE"] = "DEL", "DEPTH"
            s = rec.samples["S1"]
            s["GT"], s["GQ"], s["PE"], s["SR"], s["CG"], s["BAFN"] = (1, 1), 40, 0, 0, 0, 3
            if cn is not None:
                s["CN"], s["CNQ"], s["BAFDEV"] = cn, cnq, bafdev
            vf.write(rec)
    feats = tmp_path / "S1.features.tsv"
    run_filter(vcf, tmp_path / "S1.evidence.zarr", out, Config(), features_out=feats)
    with open(feats) as fh:
        zero, missing = list(csv.DictReader(fh, delimiter="\t"))
    assert (float(zero["cn"]), float(zero["cnq"]), float(zero["baf_dev"])) == (0.0, 0.0, 0.0)
    assert float(zero["fc_residual"]) < 0.05 and float(zero["frac_consistent"]) == 1.0
    assert (float(missing["cn"]), float(missing["cnq"]), float(missing["baf_dev"])) == (-1, -1, -1)
    assert float(missing["frac_consistent"]) == 0.0          # compared with one copy of two
    assert fmt_value({"CN": 0}, "CN", -1) == 0 and fmt_value({}, "CN", -1) == -1
