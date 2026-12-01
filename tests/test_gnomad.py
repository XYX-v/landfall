from landfall.gnomad import compact_counts, compact_strip, from_graphql_variant, parse_vcf_sites, variant_id


def test_variant_id_strips_chr():
    assert variant_id("chr7", 140753336, "a", "t") == "7-140753336-A-T"


def test_compact_af_is_ac_over_an():
    block = compact_counts(
        {
            "ac": 2,
            "an": 100,
            "filters": [],
            "populations": [
                {"id": "nfe", "ac": 2, "an": 50},
                {"id": "nfe_XX", "ac": 1, "an": 20},
                {"id": "afr", "ac": 0, "an": 50},
            ],
        }
    )
    assert block is not None
    assert block["af"] == 0.02
    ids = [p["id"] for p in block["populations"]]
    assert ids == ["nfe", "afr"]
    assert block["populations"][0]["af"] == 0.04


def test_missing_variant_is_not_zero_af():
    doc = from_graphql_variant({"data": {"variant": None}, "errors": [{"message": "Variant not found"}]}, variant_id_query="7-1-A-T", dataset="gnomad_r4")
    assert doc["found"] is False
    assert doc["chosen"] is None
    assert "not found" in (doc["error"] or "").lower()


def test_empty_window_is_not_zero_af():
    sites = parse_vcf_sites("", symbol="EGFR", mane_id="ENST1", chrom="7", start=1, end=10)
    assert sites == []
    assert compact_strip(sites) == []
