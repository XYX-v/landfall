import json
from pathlib import Path

from landfall.catalog import demo_data_dir, gene_symbols, queries


ROOT = Path(__file__).resolve().parents[1]


def test_demo_data_prefers_app_public():
    path = demo_data_dir()
    assert path.name == "demo-data"
    assert (path / "index.json").is_file()
    assert "app" in path.parts or path == ROOT / "demo-data"


def test_eighteen_genes_twenty_six_queries():
    genes = gene_symbols()
    rows = queries()
    assert len(genes) == 18
    assert len(rows) == 26
    assert "GBA" in genes
    query_genes = {str(r.get("gene")) for r in rows}
    assert "GBA" not in query_genes


def test_catalog_copies_braf_and_keeps_t790m_am_missing():
    catalog_path = ROOT / "app" / "public" / "demo-data" / "catalog.json"
    catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
    assert catalog["n"] == 26
    braf = next(r for r in catalog["records"] if r["query"] == "BRAF V600E")
    assert braf["am"] == 0.9927
    assert braf["stars"] == 1
    assert braf["clinvar_id"] == "13961"
    t790m = next(r for r in catalog["records"] if r["query"] == "EGFR T790M")
    assert t790m["am"] is None
    for row in catalog["records"]:
        assert row["am"] != 0


def test_relative_source_uses_app_public():
    from landfall.catalog import relative_source

    assert relative_source("gene", "BRAF") == "app/public/demo-data/genes/BRAF.json"
    assert relative_source("queries") == "app/public/demo-data/queries.json"


def test_coverage_lists_gba_and_does_not_zero_fill():
    coverage = json.loads((ROOT / "app" / "public" / "demo-data" / "coverage.json").read_text(encoding="utf-8"))
    assert coverage["n_queries"] == 26
    assert coverage["n_genes"] == 18
    assert "GBA" in coverage["genes_without_query"]
    am = coverage["fields"]["am"]
    assert am["present"] + am["missing"] == 26
    assert am["missing"] >= 1
