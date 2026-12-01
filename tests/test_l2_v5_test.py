import json
from pathlib import Path

import numpy as np
import pytest

from landfall.l2_v3_features import apply_fold_pca, fit_fold_pca, pca_column_names
from landfall.l2_v5_features import MLP_SEEDS, leak_names
from landfall.ml_metrics import paired_delta_ci
from pipeline.l2_v5_gate import CANDIDATES
from pipeline.l2_v5_test import (
    FROZEN_USE_COUNT,
    MIN_DELTA,
    OFFICIAL_METRIC_PATHS,
    PREREGISTERED_AT,
    VERSION,
    adoption_decision,
    attach_embed_train_test,
    attach_norm_train_test,
    candidate_usable,
    select_best_candidate,
)
from pipeline.paths import RESULTS

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "rule-revision-2026-12-01.md"
SRC = (ROOT / "pipeline" / "l2_v5_test.py").read_text(encoding="utf-8")


def _gate() -> dict:
    return json.loads((RESULTS / "l2_v5_gate.json").read_text(encoding="utf-8"))


def test_preregistration_written_before_scoring():
    text = DOCS.read_text(encoding="utf-8")
    assert "## L2 v5 冻结测试预登记" in text
    assert "只评分一次，结果好坏都报告" in text
    assert "ESM 预训练库可能含测试蛋白同源序列" in text
    assert "4→5" in text
    assert "0.3297" in text
    assert "0.7563" in text
    assert "0.360" in text
    assert "20261201" in text
    assert "不得因结果换种子" in text
    assert PREREGISTERED_AT in text
    assert "l2-evo-0.3" in text
    assert "不得改判据重跑" in text
    payload = json.loads((RESULTS / "l2_v5_test.json").read_text(encoding="utf-8")) if (RESULTS / "l2_v5_test.json").exists() else {}
    if payload:
        assert payload["preregistered_at"] == PREREGISTERED_AT
        assert payload["retrieved_at"] >= "2026-12-01"
        assert payload["preregistered_in"] == "docs/rule-revision-2026-12-01.md"


def test_selects_c_unless_deps_missing():
    gate = _gate()
    best = select_best_candidate(gate, embed_available=True, gbdt_available=True)
    deltas = [float(c["paired_delta"]["delta"]) for c in gate["candidates"] if c.get("paired_delta", {}).get("delta") is not None]
    assert best["delta"] == max(deltas)
    assert best["id"] == gate["best_id"] == "C"
    assert best["fallback"] is False
    assert candidate_usable("C", embed_available=True, gbdt_available=True)
    assert not candidate_usable("C", embed_available=True, gbdt_available=False)
    fallback = select_best_candidate(gate, embed_available=True, gbdt_available=False)
    assert fallback["id"] != "C"
    assert fallback["id"] in CANDIDATES
    assert fallback["fallback"] is True
    assert candidate_usable(fallback["id"], embed_available=True, gbdt_available=False)
    with pytest.raises(RuntimeError, match="usable test-protein"):
        select_best_candidate(gate, embed_available=False, gbdt_available=True)


def test_pca_and_norm_fit_train_only_keep_nan():
    rng = np.random.default_rng(20261201)
    train = rng.normal(0.0, 1.0, size=(30, 8))
    test = rng.normal(6.0, 1.0, size=(10, 8))
    tr_b, te_b = attach_embed_train_test(train, test, "pca64")
    pca_all = fit_fold_pca(np.vstack([train, test]), 64)
    pca_tr = fit_fold_pca(train, 64)
    assert pca_tr is not None and pca_all is not None
    assert np.allclose(pca_tr.mean_, train.mean(axis=0))
    assert not np.allclose(pca_tr.mean_, pca_all.mean_)
    assert tr_b.shape[1] == 65
    assert te_b.shape[1] == tr_b.shape[1]
    missing = test.copy()
    missing[1] = np.nan
    _, te_miss = attach_embed_train_test(train, missing, "pca64")
    assert np.all(np.isnan(te_miss[1, :64]))
    assert te_miss[1, -1] == 1.0
    assert te_miss[0, -1] == 0.0
    x_tr = np.array([[1.0, np.nan], [3.0, np.nan], [np.nan, np.nan]], dtype=float)
    x_te = np.array([[np.nan, np.nan], [5.0, 9.0]], dtype=float)
    n_tr, n_te, stats = attach_norm_train_test(x_tr, x_te)
    assert stats["keep"].tolist() == [True, False]
    assert n_tr.shape[1] == 1 and n_te.shape[1] == 1
    assert abs(float(np.mean(n_tr[:, 0]))) < 1e-9
    leaked = apply_fold_pca(pca_tr, np.zeros((3, 8)), 64)
    assert leaked.shape == (3, 64)
    assert pca_column_names(32)[-1] == "esm_emb_missing"


def test_adoption_matches_preregistered_rule():
    assert adoption_decision(test_auprc=0.3398, baseline_auprc=0.3297, paired_ci_lower=0.001) is True
    assert adoption_decision(test_auprc=0.3350, baseline_auprc=0.3297, paired_ci_lower=0.001) is False
    assert adoption_decision(test_auprc=0.3500, baseline_auprc=0.3297, paired_ci_lower=0.0) is False
    assert adoption_decision(test_auprc=0.3500, baseline_auprc=0.3297, paired_ci_lower=-0.01) is False
    assert adoption_decision(test_auprc=None, baseline_auprc=0.3297, paired_ci_lower=0.1) is False
    y = [1] * 40 + [0] * 160
    base = [0.2] * 40 + [0.2] * 160
    better = [0.9] * 40 + [0.1] * 160
    rec = paired_delta_ci(y, base, better, metric="auprc", seed=20261201, n_boot=200)
    assert rec["delta"] >= MIN_DELTA and rec["delta_ci"][0] > 0
    assert FROZEN_USE_COUNT == 5
    assert VERSION == "l2-evo-0.3"
    assert MLP_SEEDS == (20261201, 20261202, 20261203)
    assert "20261204" not in SRC


def test_pipeline_does_not_overwrite_official_metrics():
    assert "l2-evo-0.1" in SRC
    assert "l2-evo-0.2" in SRC
    assert "l2-evo-0.3" in SRC
    assert "skipped" in SRC and "already scored" in SRC
    assert "demo-data" not in SRC
    assert "PanLoom" not in SRC
    assert "web/" not in SRC
    assert "MLP_SEEDS" in SRC
    for path in OFFICIAL_METRIC_PATHS:
        assert path.exists()
    evo1 = json.loads((RESULTS / "models" / "l2-evo-0.1" / "metrics.json").read_text(encoding="utf-8"))
    assert evo1["model_version"] == "l2-evo-0.1"
    evo2 = json.loads((RESULTS / "models" / "l2-evo-0.2" / "metrics.json").read_text(encoding="utf-8"))
    assert evo2["model_version"] == "l2-evo-0.2"
    assert abs(float(evo2["test"]["auprc"]) - 0.32974064374581724) < 1e-12
    official = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    assert "B2_gbdt" in (official.get("test") or {})


def test_frozen_results_follow_preregistration():
    path = RESULTS / "l2_v5_test.json"
    model_metrics = RESULTS / "models" / "l2-evo-0.3" / "metrics.json"
    assert path.exists(), "results/l2_v5_test.json missing"
    assert model_metrics.exists()
    payload = json.loads(path.read_text(encoding="utf-8"))
    other = json.loads(model_metrics.read_text(encoding="utf-8"))
    assert payload["adopted"] == other["adopted"]
    assert payload["frozen_test_use_count"] == 5
    assert payload["n_test_proteins"] == 32
    assert payload["model_version"] == "l2-evo-0.3"
    assert payload["mlp_seeds"] == [20261201, 20261202, 20261203]
    cols = " ".join(payload.get("feature_cols") or []).lower()
    assert "fpocket" not in cols and "p2rank" not in cols
    assert leak_names(payload.get("feature_cols") or []) == []
    baseline = float(payload["l2_evo_0_2_test"]["auprc"])
    auprc = float(payload["test"]["auprc"])
    ci = payload["paired_vs_l2_evo_0_2"]["delta_ci"]
    expected = adoption_decision(test_auprc=auprc, baseline_auprc=baseline, paired_ci_lower=None if not ci else float(ci[0]))
    assert payload["adopted"] is expected
    assert "ESM pretraining may include homologs of test proteins" in payload["note"]
    assert payload["replaces_l2_evo_0_2"] is payload["adopted"]
    dest_02 = RESULTS / "models" / "l2-evo-0.2" / "metrics.json"
    assert json.loads(dest_02.read_text(encoding="utf-8"))["model_version"] == "l2-evo-0.2"
    dest_01 = RESULTS / "models" / "l2-evo-0.1" / "metrics.json"
    assert json.loads(dest_01.read_text(encoding="utf-8"))["model_version"] == "l2-evo-0.1"
