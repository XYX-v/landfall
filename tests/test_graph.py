from landfall.cli import main
from landfall.graph import query_graph
from landfall.lookup import annotate_one


def test_egfr_intersect_is_empty():
    payload = query_graph(preset="egfr-intersect")
    assert payload["n"] == 0
    assert payload["n_universe"] == 26
    assert payload["filters"]["gene"] == "EGFR"


def test_in_pocket_and_l3_and_dasatinib():
    pocket = query_graph(preset="in-pocket")
    assert {row["query"] for row in pocket["rows"]} == {"TP53 R175H", "HRAS G12V"}
    l3 = query_graph(preset="l3-drop")
    assert {row["query"] for row in l3["rows"]} == {"EGFR T790M", "ABL1 T315I"}
    drug = query_graph(drug="DASATINIB")
    assert drug["n"] == 1
    assert drug["rows"][0]["query"] == "ABL1 T315I"
    both = query_graph(preset="l1-am-both")
    assert {row["query"] for row in both["rows"]} == {"BRAF V600E", "EGFR L858R", "KRAS G12C"}


def test_missing_not_filled_with_zero():
    rows = query_graph(preset="am-missing")["rows"]
    assert rows
    for row in rows:
        assert row["am"] is None


def test_cli_graph_preset():
    assert main(["graph", "--preset", "egfr-intersect"]) == 0


def test_annotate_keeps_evidence_block():
    row = annotate_one("BRAF V600E")
    assert row["evidence"]["clinvar"]
    assert row["applicability"]["catalog_hit"] is True
    assert row["l1_p"] == 0.992106
