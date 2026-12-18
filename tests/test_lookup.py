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
    assert payload["rows"][0]["l1_p"] == 0.992106
    assert payload["rows"][1]["gene"] == "EGFR"
    path = tmp_path / "q.txt"
    path.write_text("BRAF V600E\nEGFR T790M\n", encoding="utf-8")
    out = tmp_path / "out.json"
    assert main(["annotate", str(path), "--out", str(out)]) == 0
    rows = __import__("json").loads(out.read_text(encoding="utf-8"))["rows"]
    assert len(rows) == 2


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
