from landfall.cli import main
from landfall.lookup import annotate_many, lookup


def test_lookup_braf_v600e_resolved():
    payload = lookup("BRAF V600E")
    assert payload["status"] == "resolved"
    assert payload["gene"] == "BRAF"
    assert payload["l1"]["missing"] is False
    assert payload["l1"]["p"] == 0.992106
    assert payload["l1"]["model_version"] == "l1-evo-0.1"
    assert payload["l2"]["missing"] is False
    assert payload["l2"]["p"] == 0.597014
    assert payload["l2"]["model_version"] == "l2-evo-0.3"
    assert payload["coord_lock"]["uniprot"] == "P15056 p.V600E"


def test_lookup_genomic_matches_demo_query():
    payload = lookup("chr7:140753336A>T")
    assert payload["status"] == "resolved"
    assert payload["gene"] == "BRAF"


def test_lookup_unknown_gene():
    payload = lookup("NOTAGENE V1A")
    assert payload["status"] == "not_in_demo"
    assert "l1" not in payload or payload["l1"].get("p") is None
    assert "demo_genes" in payload


def test_lookup_missing_l1_not_filled_with_zero():
    payload = lookup("BRAF V9999A")
    assert payload["status"] == "scored"
    assert payload["gene"] == "BRAF"
    assert payload["l1"]["missing"] is True
    assert payload["l1"]["p"] is None


def test_lookup_v600k_does_not_reuse_v600e_am():
    payload = lookup("BRAF V600K")
    assert payload["status"] == "scored"
    assert payload["gene"] == "BRAF"
    am = payload.get("alphamissense") or {}
    blob = __import__("json").dumps(am)
    assert "V600E" not in blob
    if am.get("found"):
        assert am.get("protein_pos") == 600
        pv = str(am.get("protein_variant") or "")
        assert pv.replace("p.", "") == "V600K"
    else:
        assert am.get("missing") is True
    v600e = lookup("BRAF V600E")
    assert (v600e.get("alphamissense") or {}).get("am_pathogenicity") == 0.9927
    if am.get("found"):
        assert am.get("am_pathogenicity") != 0.9927


def test_annotate_batch_and_cli(tmp_path):
    payload = annotate_many(["BRAF V600E", "EGFR T790M"])
    assert payload["n"] == 2
    assert payload["schema"] == "landfall.annotation.v1"
    assert payload["release"] == "2026.12"
    assert payload["rows"][0]["l1_p"] == 0.992106
    assert payload["rows"][0]["status"] == "ok"
    assert payload["rows"][0]["catalog_hit"] is True
    assert payload["rows"][0]["detail_href"] == "#/v/BRAF/V600E"
    assert payload["rows"][0]["applicability"]["model_domain"] == "demo"
    assert payload["rows"][0]["evidence"]["clinvar"]
    assert payload["rows"][0]["sources"].get("queries")
    assert payload["rows"][1]["gene"] == "EGFR"
    assert payload["rows"][1]["status"] == "partial"
    assert payload["rows"][1]["am_p"] is None
    assert payload["rows"][1]["scores"]["am"]["available"] is False
    assert payload["rows"][1]["scores"]["am"]["reason"]
    path = tmp_path / "q.txt"
    path.write_text("BRAF V600E\nEGFR T790M\n", encoding="utf-8")
    out = tmp_path / "out.json"
    assert main(["annotate", str(path), "--out", str(out)]) == 0
    rows = __import__("json").loads(out.read_text(encoding="utf-8"))["rows"]
    assert len(rows) == 2


def test_annotate_consequence_and_gtex_reason():
    row = annotate_many(["BRAF V600E"])["rows"][0]
    cons = row["consequence"]
    assert cons["protein_pos"] == 600
    assert cons["in_cds"] is True
    assert cons["hgvs_p"]
    assert row["evidence"]["gtex"]["available"] is False
    assert row["evidence"]["gtex"]["reason"]


def test_annotate_reports_duplicates_without_dropping():
    payload = annotate_many(["BRAF V600E", "BRAF V600E", "EGFR T790M"])
    assert payload["n"] == 3
    assert payload["n_duplicates"] == 1
    assert payload["rows"][1]["duplicate_of"] == payload["rows"][0]["input_id"]
    assert payload["rows"][2].get("duplicate_of") in (None, "")


def test_annotate_mixed_batch_keeps_row_status():
    payload = annotate_many(
        [
            ("keep-v600e", "BRAF V600E"),
            ("t790m", "EGFR T790M"),
            ("v600k", "BRAF V600K"),
            ("junk", "NOTAGENE V1A"),
        ]
    )
    assert payload["n"] == 4
    rows = {row["input_id"]: row for row in payload["rows"]}
    assert rows["keep-v600e"]["status"] == "ok"
    assert rows["t790m"]["status"] == "partial"
    assert rows["t790m"]["am_p"] is None
    assert rows["v600k"]["status"] == "partial"
    assert rows["v600k"]["catalog_hit"] is False
    assert rows["v600k"]["detail_href"] is None
    assert rows["v600k"]["l1_p"] is not None
    assert rows["junk"]["status"] == "unsupported"
    assert rows["junk"]["l1_p"] is None
    assert rows["junk"]["scores"]["l1"]["available"] is False


def test_annotate_csv_keeps_input_id(tmp_path):
    src = tmp_path / "batch.csv"
    src.write_text("input_id,query\nr1,BRAF V600E\nr2,EGFR T790M\n", encoding="utf-8")
    out = tmp_path / "lab-demo.csv"
    assert main(["annotate", str(src), "--format", "csv", "--out", str(out)]) == 0
    text = out.read_text(encoding="utf-8")
    assert "input_id" in text.splitlines()[0]
    assert "r1" in text and "r2" in text
    assert "2026.12" in text
    assert "research/teaching only" in text


def test_lookup_never_sums_l1_and_am():
    payload = lookup("BRAF V600E")
    blob = __import__("json").dumps(payload)
    for key in ("l1_am_sum", "combined_pathogenicity", "l1_plus_am"):
        assert key not in payload
        assert key not in blob
    assert payload["l1"]["p"] == 0.992106
    assert payload["l2"]["not_a_pocket_location"] is True
    assert payload["pockets"]["landfall"]["not_a_pocket_location"] is True


def test_relative_source_points_at_app():
    payload = lookup("BRAF V600E")
    assert payload["sources"]["gene"].startswith("app/public/demo-data/")
    assert "web/public" not in payload["sources"]["l1"]


def test_cli_lookup_exit_codes():
    assert main(["lookup", "BRAF V600E"]) == 0
    assert main(["lookup", "???"]) == 1
