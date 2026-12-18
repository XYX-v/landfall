from fastapi.testclient import TestClient

from landfall.service import app

client = TestClient(app)


def test_health_and_coverage():
    health = client.get("/health")
    assert health.status_code == 200
    body = health.json()
    assert body["status"] == "ok"
    assert body["n_genes"] >= 18
    cov = client.get("/v1/coverage")
    assert cov.status_code == 200
    assert "BRAF" in cov.json()["genes"]
    assert "BRAF" in cov.json()["l2_score_genes"]


def test_query_and_variant_and_l2():
    q = client.get("/v1/query", params={"q": "BRAF V600E"})
    assert q.status_code == 200
    assert q.json()["l1"]["p"] == 0.992106
    v = client.get("/v1/variant/BRAF/V600E")
    assert v.status_code == 200
    assert v.json()["gene"] == "BRAF"
    l2 = client.get("/v1/protein/BRAF/l2")
    assert l2.status_code == 200
    assert l2.json()["model_version"] == "l2-evo-0.3"
    residue = next(r for r in l2.json()["residues"] if r["pos"] == 600)
    assert residue["missing"] is False
    assert residue["p"] == 0.597014


def test_annotate_and_missing_gene():
    posted = client.post("/v1/annotate", json={"queries": ["BRAF V600E"]})
    assert posted.status_code == 200
    row = posted.json()["rows"][0]
    assert row["status"] == "ok"
    assert row["lookup_status"] == "resolved"
    missing = client.get("/v1/query", params={"q": "ZZZZ V1A"})
    assert missing.status_code == 404
    assert missing.json()["status"] == "not_in_demo"
    bad = client.get("/v1/query", params={"q": "not a variant"})
    assert bad.status_code == 400
    mixed = client.post(
        "/v1/annotate",
        json={"rows": [{"id": "a", "query": "BRAF V600E"}, {"id": "b", "query": "ZZZZ V1A"}]},
    )
    assert mixed.status_code == 200
    assert mixed.json()["n"] == 2
    assert mixed.json()["rows"][1]["status"] == "unsupported"


def test_meta_endpoint():
    r = client.get("/v1/meta")
    assert r.status_code == 200
    body = r.json()
    assert body["schema"] == "landfall.annotation.v1"
    assert body["release"] == "2026.12"
    assert "BRAF" in body["genes"]
    assert "vcf" in body["supported_input"]
    assert "panel" in body["scopes"]


def test_catalog_copies_and_keeps_missing_am():
    r = client.get("/v1/catalog")
    assert r.status_code == 200
    body = r.json()
    assert body["n"] == 26
    braf = next(row for row in body["records"] if row["query"] == "BRAF V600E")
    assert braf["am"] == 0.9927
    assert braf["stars"] == 1
    t790m = next(row for row in body["records"] if row["query"] == "EGFR T790M")
    assert t790m["am"] is None
    for row in body["records"]:
        assert row["am"] != 0


def test_field_coverage_lists_gba():
    r = client.get("/v1/field-coverage")
    assert r.status_code == 200
    body = r.json()
    assert body["n_queries"] == 26
    assert body["n_genes"] == 18
    assert "GBA" in body["genes_without_query"]
    am = body["fields"]["am"]
    assert am["present"] + am["missing"] == 26
    assert am["missing"] >= 1


def test_lookup_keeps_l1_and_am_separate_and_l2_is_not_a_pocket():
    q = client.get("/v1/query", params={"q": "BRAF V600E"})
    body = q.json()
    blob = str(body)
    for key in ("l1_am_sum", "combined_pathogenicity", "l1_plus_am", "pathogenicity_combined"):
        assert key not in body
        assert key not in blob
    assert "l1" in body and "alphamissense" in body
    assert body["l1"]["p"] == 0.992106
    assert body["l2"]["not_a_pocket_location"] is True
    assert body["pockets"]["landfall"]["not_a_pocket_location"] is True
    l2 = client.get("/v1/protein/BRAF/l2")
    assert l2.json()["not_a_pocket_location"] is True


def test_t790m_am_missing_via_api():
    q = client.get("/v1/query", params={"q": "EGFR T790M"})
    assert q.status_code == 200
    am = q.json().get("alphamissense") or {}
    score = am.get("am_pathogenicity") if isinstance(am, dict) else None
    assert score is None or score != 0


def test_openapi_available():
    spec = client.get("/openapi.json")
    assert spec.status_code == 200
    paths = spec.json()["paths"]
    assert "/v1/query" in paths
    assert "/v1/annotate" in paths
    assert "/v1/meta" in paths
    assert "/v1/graph" in paths


def test_graph_endpoint_egfr_intersect_empty():
    r = client.get("/v1/graph", params={"preset": "egfr-intersect"})
    assert r.status_code == 200
    body = r.json()
    assert body["n"] == 0
    assert body["n_universe"] == 26


def test_annotate_default_scope_rejects_panel_only_gene():
    posted = client.post("/v1/annotate", json={"queries": ["MSH2 M1A"]})
    assert posted.status_code == 200
    body = posted.json()
    assert body["scope"] == "demo"
    assert body["rows"][0]["status"] == "unsupported"
    assert body["rows"][0]["l1_p"] is None
