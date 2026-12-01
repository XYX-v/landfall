import json
from pathlib import Path

import numpy as np

from landfall.l2_v3_features import apply_fold_pca, fit_fold_pca, pca_column_names
from landfall.ml_metrics import paired_delta_ci
from pipeline.l2_v3_gate import CANDIDATES
from pipeline.l2_v3_test import (
    FROZEN_USE_COUNT,
    MIN_DELTA,
    OFFICIAL_METRIC_PATHS,
    PREREGISTERED_AT,
    VERSION,
    adoption_decision,
    attach_pca_train_test,
    select_best_candidate,
    spec_by_id,
)
from pipeline.paths import RESULTS

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "rule-revision-2026-12-01.md"
SRC = (ROOT / "pipeline" / "l2_v3_test.py").read_text(encoding="utf-8")


def _gate() -> dict:
    return json.loads((RESULTS / "l2_v3_gate.json").read_text(encoding="utf-8"))


def test_preregistration_written_before_scoring():
    text = DOCS.read_text(encoding="utf-8")
    assert "## L2 v3 冻结测试预登记" in text
    assert "只评分一次，结果好坏都报告" in text
    assert "ESM 预训练库可能含测试蛋白同源序列" in text
    assert "3→4" in text
    assert "0.2545" in text
    assert "0.7254" in text
    assert "0.360" in text
    assert "20261201" in text
    assert PREREGISTERED_AT in text
    assert "l2-evo-0.2" in text
    assert "不得改判据重跑" in text
    payload = json.loads((RESULTS / "l2_v3_test.json").read_text(encoding="utf-8")) if (RESULTS / "l2_v3_test.json").exists() else {}
    if payload:
        assert payload["preregistered_at"] == PREREGISTERED_AT
        assert payload["retrieved_at"] >= "2026-12-01"
        assert payload["preregistered_in"] == "docs/rule-revision-2026-12-01.md"


def test_selects_max_delta_among_all_combinations():
    gate = _gate()
    best = select_best_candidate(gate, embed_available=True)
    deltas = [float(c["paired_delta"]["delta"]) for c in gate["candidates"] if c.get("paired_delta", {}).get("delta") is not None]
    assert best["delta"] == max(deltas)
    assert best["id"] == gate["best_id"] == "spatial+rankz+embed32+pocket2s"
    spec = spec_by_id(best["id"])
    assert spec["spatial"] and spec["rankz"] and spec["embed"] == 32 and spec["pocket2s"]
    fallback = select_best_candidate(gate, embed_available=False)
    assert int(fallback["spec"].get("embed") or 0) == 0
    assert fallback["id"] == "spatial+rankz+pocket2s"
    ids = [c["id"] for c in CANDIDATES]
    assert fallback["id"] in ids


def test_pca_fits_train_only_and_keeps_nan():
    rng = np.random.default_rng(20261201)
    train = rng.normal(0.0, 1.0, size=(30, 8))
    test = rng.normal(6.0, 1.0, size=(10, 8))
    x_tr = np.ones((30, 2))
    x_te = np.ones((10, 2))
    x_tr_out, x_te_out, pca = attach_pca_train_test(x_tr, x_te, train, test, 4)
    pca_all = fit_fold_pca(np.vstack([train, test]), 4)
    assert pca is not None and pca_all is not None
    assert np.allclose(pca.mean_, train.mean(axis=0))
    assert not np.allclose(pca.mean_, pca_all.mean_)
    assert x_tr_out.shape[1] == 2 + 4 + 1
    assert x_te_out.shape[1] == x_tr_out.shape[1]
    missing = test.copy()
    missing[1] = np.nan
    _, x_miss, _ = attach_pca_train_test(x_tr, x_te, train, missing, 4)
    assert np.all(np.isnan(x_miss[1, 2:6]))
    assert x_miss[1, -1] == 1.0
    assert x_miss[0, -1] == 0.0
    assert pca_column_names(32)[-1] == "esm_emb_missing"
    leaked = apply_fold_pca(pca, np.zeros((3, 8)), 4)
    assert leaked.shape == (3, 4)


def test_adoption_matches_preregistered_rule():
    assert adoption_decision(test_auprc=0.2646, baseline_auprc=0.2545, paired_ci_lower=0.001) is True
    assert adoption_decision(test_auprc=0.2600, baseline_auprc=0.2545, paired_ci_lower=0.001) is False
    assert adoption_decision(test_auprc=0.2800, baseline_auprc=0.2545, paired_ci_lower=0.0) is False
    assert adoption_decision(test_auprc=0.2800, baseline_auprc=0.2545, paired_ci_lower=-0.01) is False
    assert adoption_decision(test_auprc=None, baseline_auprc=0.2545, paired_ci_lower=0.1) is False
    y = [1] * 40 + [0] * 160
    base = [0.2] * 40 + [0.2] * 160
    better = [0.9] * 40 + [0.1] * 160
    rec = paired_delta_ci(y, base, better, metric="auprc", seed=20261201, n_boot=200)
    assert rec["delta"] >= MIN_DELTA and rec["delta_ci"][0] > 0
    assert FROZEN_USE_COUNT == 4
    assert VERSION == "l2-evo-0.2"


def test_pipeline_does_not_overwrite_official_metrics():
    assert "models / \"l2\" / \"metrics.json\"" in SRC or "models\" / \"l2\"" in SRC
    assert "l2-evo-0.1" in SRC
    assert "skipped" in SRC and "already scored" in SRC
    assert "web" not in SRC.lower() or "demo-data" not in SRC
    assert "demo-data" not in SRC
    assert "PanLoom" not in SRC
    for path in OFFICIAL_METRIC_PATHS:
        assert path.exists()
    evo = json.loads((RESULTS / "models" / "l2-evo-0.1" / "metrics.json").read_text(encoding="utf-8"))
    assert evo["model_version"] == "l2-evo-0.1"
    assert abs(float(evo["test"]["auprc"]) - 0.2545440473302487) < 1e-12
    official = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    assert "B2_gbdt" in (official.get("test") or {})


def test_frozen_results_follow_preregistration():
    path = RESULTS / "l2_v3_test.json"
    model_metrics = RESULTS / "models" / "l2-evo-0.2" / "metrics.json"
    assert path.exists(), "results/l2_v3_test.json missing"
    assert model_metrics.exists()
    payload = json.loads(path.read_text(encoding="utf-8"))
    other = json.loads(model_metrics.read_text(encoding="utf-8"))
    assert payload["adopted"] == other["adopted"]
    assert payload["frozen_test_use_count"] == 4
    assert payload["n_test_proteins"] == 32
    assert payload["model_version"] == "l2-evo-0.2"
    cols = " ".join(payload.get("feature_cols") or []).lower()
    assert "fpocket" not in cols and "p2rank" not in cols
    baseline = float(payload["l2_evo_0_1_test"]["auprc"])
    auprc = float(payload["test"]["auprc"])
    ci = payload["paired_vs_l2_evo_0_1"]["delta_ci"]
    expected = adoption_decision(test_auprc=auprc, baseline_auprc=baseline, paired_ci_lower=None if not ci else float(ci[0]))
    assert payload["adopted"] is expected
    assert "ESM pretraining may include homologs of test proteins" in payload["note"]
    assert payload["replaces_l2_evo_0_1"] is payload["adopted"]
    dest_evo = RESULTS / "models" / "l2-evo-0.1" / "metrics.json"
    assert json.loads(dest_evo.read_text(encoding="utf-8"))["model_version"] == "l2-evo-0.1"
