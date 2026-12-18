import pytest

from landfall.cli import main
from landfall.lookup import annotate_many, annotate_one, lookup
from landfall.panel import (
    PANEL_SCORES,
    panel_coverage,
    sample_panel_queries,
    support_matrix_rows,
    write_lab_release,
)

MSH2_L1 = PANEL_SCORES / "l1_MSH2.json"
HAS_PANEL_SCORES = MSH2_L1.is_file()


def test_panel_coverage_from_summaries():
    cov = panel_coverage()
    assert cov["n_panel"] == 250
    assert cov["n_with_uniprot"] == 240
    assert cov["l1_n_covered"] == 227
    assert cov["l2_n_covered"] == 105
    assert "never filled" in (cov["note"] or "").lower() or "Missing stays missing" in (cov["note"] or "")


def test_support_matrix_lists_two_hundred_fifty():
    rows = support_matrix_rows()
    assert len(rows) == 250
    symbols = {row["symbol"] for row in rows}
    assert "MSH2" in symbols
    demo = [row for row in rows if row["demo"]]
    assert 1 <= len(demo) <= 18


def test_default_scope_rejects_panel_only_gene():
    payload = lookup("MSH2 M1A")
    assert payload["status"] == "not_in_demo"
    assert payload.get("l1", {}).get("p") in (None, {})
    row = annotate_one("MSH2 M1A")
    assert row["status"] == "unsupported"
    assert row["l1_p"] is None
    assert row["detail_href"] is None


def test_notagene_stays_unsupported_in_panel_scope():
    payload = lookup("NOTAGENE V1A", scope="panel")
    assert payload["status"] == "not_in_demo"
    row = annotate_one("NOTAGENE V1A", scope="panel")
    assert row["status"] == "unsupported"
    assert row["l1_p"] is None
    assert row["am_p"] is None


@pytest.mark.skipif(not HAS_PANEL_SCORES, reason="results/panel_scores is local-only and gitignored")
def test_panel_scope_scores_msh2_m1a():
    payload = lookup("MSH2 M1A", scope="panel")
    assert payload["status"] == "scored"
    assert payload["gene"] == "MSH2"
    assert payload["model_domain"] == "panel"
    assert payload["l1"]["missing"] is False
    assert payload["l1"]["p"] == 0.845
    assert payload["l1"]["model_version"] == "l1-evo-0.1"
    assert payload["l2"]["p"] == 0.392053
    assert payload["l2"]["model_version"] == "l2-evo-0.3"
    am = payload.get("alphamissense") or {}
    assert am.get("found") is False or am.get("missing") is True
    row = annotate_one("MSH2 M1A", scope="panel")
    assert row["status"] == "partial"
    assert row["catalog_hit"] is False
    assert row["detail_href"] is None
    assert row["l1_p"] == 0.845
    assert row["am_p"] is None
    assert row["model_domain"] == "panel"


@pytest.mark.skipif(not HAS_PANEL_SCORES, reason="results/panel_scores is local-only and gitignored")
def test_cli_lookup_panel_scope():
    assert main(["lookup", "MSH2 M1A", "--scope", "panel"]) == 0


def test_write_lab_release(tmp_path):
    path = write_lab_release(tmp_path / "lab_release.json")
    payload = __import__("json").loads(path.read_text(encoding="utf-8"))
    assert payload["schema"] == "landfall.lab_release.v1"
    assert payload["release"] == "2026.12"
    assert payload["n_genes"] == 250
    assert payload["coverage"]["l1_n_covered"] == 227
    assert payload["coverage"]["l2_n_covered"] == 105
    assert payload["genes"][0]["bundle"] is False
    assert payload["genes"][0]["am"] is False


@pytest.mark.skipif(not HAS_PANEL_SCORES, reason="results/panel_scores is local-only and gitignored")
def test_panel_batch_fifty_rows():
    sample = sample_panel_queries(50)
    assert len(sample) == 50
    payload = annotate_many([row["query"] for row in sample], scope="panel")
    assert payload["n"] == 50
    for row in payload["rows"]:
        assert row["status"] in {"ok", "partial", "unsupported", "missing"}
        assert row["detail_href"] is None
        assert row["am_p"] is None
        assert row["scores"]["am"]["available"] is False
        if row["l1_p"] is None:
            assert row["scores"]["l1"]["available"] is False
            assert row["scores"]["l1"]["reason"]
        else:
            assert row["scores"]["l1"]["available"] is True
            assert row["l1_model"] == "l1-evo-0.1"
