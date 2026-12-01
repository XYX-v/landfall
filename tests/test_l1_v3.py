"""Unit tests for L1 v3 unlabeled ensemble / masked-marginal / mut-spec / 8Å features."""

import numpy as np

from landfall.evo import AA
from landfall.l1_v3_features import (
    ENSEMBLE_FEATURES,
    MM_FEATURES,
    MUTSPEC_FEATURES,
    STRUCT_FEATURES,
    ensemble_features,
    mutspec_from_logp,
    neighborhood_8a,
    site_ensemble,
    site_masked_marginal,
    site_mutspec,
)
from landfall.l2_v3_features import apply_fold_pca, fit_fold_pca
from pipeline.l1_evo_gate import FEATURE_BOTH
from pipeline.l1_v3_gate import COLS_A, COLS_B, COLS_C, COLS_D, COLS_E_BASE
from pipeline.train_l1 import FEATURE_C, FEATURE_ENSEMBLE


def test_l1_v3_features_are_label_free():
    for col in ENSEMBLE_FEATURES + MM_FEATURES + MUTSPEC_FEATURES + STRUCT_FEATURES:
        assert col not in {"am_pathogenicity", "y", "clnsig"}
        assert "am_" not in col
    for cols in (COLS_A, COLS_B, COLS_C, COLS_D, COLS_E_BASE, FEATURE_BOTH):
        assert "am_pathogenicity" not in cols
    assert "am_pathogenicity" in FEATURE_ENSEMBLE
    assert "am_pathogenicity" not in FEATURE_C


def test_ensemble_mean_diff_and_missing():
    rec = ensemble_features(-1.0, -3.0, None)
    assert rec["esm_llr_150"] == -3.0
    assert rec["esm_llr_150_missing"] == 0.0
    assert rec["esm_llr_ens_mean"] == -2.0
    assert rec["esm_llr_ens_diff"] == 2.0
    assert rec["esm_llr_ens_missing"] == 0.0
    assert rec["esm_llr_1v"] is None
    assert rec["esm_llr_1v_missing"] == 1.0
    empty = ensemble_features(None, None, None)
    assert empty["esm_llr_ens_mean"] is None
    assert empty["esm_llr_ens_diff"] is None
    assert empty["esm_llr_ens_missing"] == 1.0
    assert empty["esm_llr_150"] is None
    assert 0.0 not in (empty["esm_llr_ens_mean"], empty["esm_llr_150"], empty["esm_llr_1v"])
    cache_650 = {"logp": [[-0.1] * 20]}
    cache_150 = {"logp": [[-2.0] * 20]}
    site = site_ensemble(cache_650, cache_150, None, 1, "A", "C")
    assert site["esm_llr_ens_missing"] == 0.0
    assert site["esm_llr_150_missing"] == 0.0


def test_mutspec_uses_mut_not_only_wt():
    logp = [-4.0] * 20
    i_a = AA.index("A")
    i_c = AA.index("C")
    logp[i_a] = -0.2
    logp[i_c] = -3.0
    rec = mutspec_from_logp(logp, "A", "C")
    assert rec["esm_mutspec_missing"] == 0.0
    assert rec["esm_mut_logp"] == -3.0
    assert rec["esm_p_wt"] > rec["esm_p_mut"]
    assert rec["esm_aa20_llr"] < 0.0
    missing = site_mutspec(None, 1, "A", "C")
    assert missing["esm_mutspec_missing"] == 1.0
    assert missing["esm_mut_logp"] is None
    assert missing["esm_p_wt"] is None
    assert 0.0 not in (missing["esm_mut_logp"], missing["esm_aa20_llr"], missing["esm_p_mut"])


def test_masked_marginal_from_position_cache():
    logp = [-1.0] * 20
    logp[AA.index("A")] = -0.05
    logp[AA.index("D")] = -4.0
    cache = {"kind": "masked_marginal", "positions": {"7": logp}}
    rec = site_masked_marginal(cache, 7, "A", "D")
    assert rec["esm_mm_missing"] == 0.0
    assert rec["esm_mm_llr"] < 0.0
    assert rec["esm_mm_wt_logp"] == -0.05
    empty = site_masked_marginal(None, 7, "A", "D")
    assert empty["esm_mm_missing"] == 1.0
    assert empty["esm_mm_llr"] is None
    assert empty["esm_mm_wt_logp"] is None
    miss_pos = site_masked_marginal(cache, 1, "A", "D")
    assert miss_pos["esm_mm_missing"] == 1.0
    assert miss_pos["esm_mm_llr"] is None


def test_nb8_excludes_far_and_does_not_fill_zero():
    coords = np.array([[0.0, 0.0, 0.0], [4.0, 0.0, 0.0], [40.0, 0.0, 0.0]], dtype=float)
    cons = np.array([0.2, 0.8, np.nan], dtype=float)
    llr = np.array([-0.4, -1.2, np.nan], dtype=float)
    recs = neighborhood_8a(coords, cons, llr)
    assert recs[0]["cons_nb8_mean"] == 0.8
    assert recs[0]["cons_nb8_max"] == 0.8
    assert recs[0]["cons_nb8_missing"] == 0.0
    assert recs[0]["esm_llr_nb8_mean"] == -1.2
    assert recs[2]["cons_nb8_mean"] is None
    assert recs[2]["esm_llr_nb8_mean"] is None
    assert recs[2]["cons_nb8_missing"] == 1.0
    assert recs[2]["esm_llr_nb8_missing"] == 1.0
    assert 0.0 not in (recs[2]["cons_nb8_mean"], recs[2]["esm_llr_nb8_max"], recs[2]["cons_nb8_max"])
    far = neighborhood_8a(
        np.array([[0.0, 0.0, 0.0], [9.0, 0.0, 0.0]], dtype=float),
        np.array([0.1, 0.9], dtype=float),
        np.array([-0.2, -0.8], dtype=float),
    )
    assert far[0]["cons_nb8_mean"] is None
    assert far[0]["cons_nb8_missing"] == 1.0


def test_pca_fits_train_fold_only():
    rng = np.random.default_rng(20261201)
    train = rng.normal(0.0, 1.0, size=(40, 8))
    held = rng.normal(8.0, 1.0, size=(12, 8))
    pca = fit_fold_pca(train, 4)
    pca_all = fit_fold_pca(np.vstack([train, held]), 4)
    assert pca is not None and pca_all is not None
    assert np.allclose(pca.mean_, train.mean(axis=0))
    assert not np.allclose(pca.mean_, pca_all.mean_)
    out = apply_fold_pca(pca, train, 4)
    assert out.shape == (40, 4)
    missing = np.vstack([train[:3], np.full((2, 8), np.nan)])
    trans = apply_fold_pca(pca, missing, 4)
    assert trans.shape == (5, 4)
    assert np.all(np.isnan(trans[3:]))
