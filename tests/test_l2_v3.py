import numpy as np

from landfall.evo import AA
from landfall.evo_features_l2 import STRUCT_NB_FEATURES
from landfall.l2_v3_features import (
    POCKET2S_FEATURES,
    RANKZ_FEATURES,
    SPATIAL_FEATURES,
    apply_fold_pca,
    attach_l2_v3_row_features,
    attach_neighborhood_z,
    attach_protein_ranks,
    attach_spatial_neighborhood,
    cols_for_v3,
    fit_fold_pca,
    pca_column_names,
    pocket_stage_feature_rows,
    residue_mean_llr,
)
from pipeline.l2_evo_gate import L2_EVO
from pipeline.l2_v3_gate import CANDIDATES, BASELINE_ID
from pipeline.train_l2 import L2_FEATURES


def _row(pos, *, x, cons, esm, sasa, llr=None, y=0, symbol="A"):
    return {
        "symbol": symbol,
        "uniprot": "P00000",
        "protein_pos": pos,
        "aa": "A",
        "y": y,
        "cons": cons,
        "esm_wt_logp": esm,
        "sasa": sasa,
        "esm_llr": llr,
        "esm_llr_missing": 1.0 if llr is None else 0.0,
        "ca_x": x,
        "ca_y": 0.0,
        "ca_z": 0.0,
    }


def test_residue_mean_llr_missing_and_sign():
    assert residue_mean_llr(None, "A") is None
    assert residue_mean_llr([0.0] * 10, "A") is None
    logp = [-4.0] * 20
    logp[AA.index("A")] = -0.1
    rec = residue_mean_llr(logp, "A")
    assert rec is not None and rec < 0.0
    missing = residue_mean_llr(logp, "X")
    assert missing is None


def test_spatial_excludes_far_and_does_not_fill_zero():
    rows = [
        _row(1, x=0.0, cons=0.2, esm=-1.0, sasa=40.0, llr=-0.4),
        _row(2, x=4.0, cons=0.8, esm=-3.0, sasa=80.0, llr=-1.2),
        _row(3, x=40.0, cons=None, esm=None, sasa=None, llr=None),
    ]
    attach_spatial_neighborhood(rows)
    assert rows[0]["sasa_nb8_mean"] == 80.0
    assert rows[0]["sasa_nb8_max"] == 80.0
    assert rows[0]["sasa_nb8_missing"] == 0.0
    assert rows[0]["esm_llr_nb8_mean"] == -1.2
    assert rows[2]["sasa_nb8_mean"] is None
    assert rows[2]["sasa_nb8_max"] is None
    assert rows[2]["sasa_nb8_missing"] == 1.0
    assert rows[2]["cons_nb10_mean"] is None
    assert rows[2]["cons_nb10_missing"] == 1.0
    assert 0.0 not in (rows[2]["sasa_nb8_mean"], rows[2]["cons_nb10_mean"], rows[2]["esm_llr_nb8_max"])
    # 9Å neighbor is in 10Å but not 8Å
    far = [
        _row(1, x=0.0, cons=0.1, esm=-1.0, sasa=10.0, llr=-0.2),
        _row(2, x=9.0, cons=0.9, esm=-2.0, sasa=90.0, llr=-0.8),
    ]
    attach_spatial_neighborhood(far)
    assert far[0]["sasa_nb8_mean"] is None
    assert far[0]["sasa_nb8_missing"] == 1.0
    assert far[0]["sasa_nb10_mean"] == 90.0
    assert far[0]["sasa_nb10_missing"] == 0.0


def test_rank_and_local_z_leave_missing():
    rows = [
        _row(1, x=0.0, cons=0.0, esm=0.0, sasa=0.0, llr=0.0),
        _row(2, x=4.0, cons=2.0, esm=-2.0, sasa=20.0, llr=-2.0),
        _row(3, x=40.0, cons=None, esm=None, sasa=None, llr=None),
    ]
    attach_neighborhood_z(rows)
    attach_protein_ranks(rows)
    assert rows[2]["cons_rank"] is None
    assert rows[2]["sasa_nbz8"] is None
    assert rows[2]["sasa_nbz8_missing"] == 1.0
    assert abs(rows[0]["cons_nbz8"] + 1.0) < 1e-9
    assert abs(rows[1]["cons_nbz8"] - 1.0) < 1e-9
    assert rows[1]["cons_rank"] == 1.0
    isolated = [
        _row(1, x=0.0, cons=0.5, esm=-1.0, sasa=5.0, llr=-0.3),
        _row(2, x=40.0, cons=0.9, esm=-2.0, sasa=9.0, llr=-0.9),
    ]
    attach_neighborhood_z(isolated)
    assert isolated[0]["cons_nbz8"] is None
    assert isolated[0]["cons_nbz8_missing"] == 1.0
    attach_l2_v3_row_features(rows)
    assert rows[2]["esm_llr"] is None
    assert rows[2]["y"] == 0


def test_pca_fits_train_fold_only_and_keeps_nan():
    rng = np.random.default_rng(20261201)
    train = rng.normal(0.0, 1.0, size=(40, 8))
    test = rng.normal(8.0, 1.0, size=(12, 8))
    pca = fit_fold_pca(train, 4)
    pca_all = fit_fold_pca(np.vstack([train, test]), 4)
    assert pca is not None and pca_all is not None
    assert np.allclose(pca.mean_, train.mean(axis=0))
    assert not np.allclose(pca.mean_, pca_all.mean_)
    out = apply_fold_pca(pca, train, 4)
    assert out.shape == (40, 4)
    assert np.all(np.isfinite(out))
    missing = train.copy()
    missing[3] = np.nan
    out_m = apply_fold_pca(pca, missing, 4)
    assert np.all(np.isnan(out_m[3]))
    assert np.all(np.isfinite(out_m[0]))
    names = pca_column_names(32)
    assert names[-1] == "esm_emb_missing"
    assert names[0] == "esm_pc_00"
    assert len(names) == 33


def test_pocket_stage_ignores_labels():
    trace = [
        {"pos": i, "x": float(i), "y": 0.0, "z": 0.0, "comp": "A", "sasa": 50.0}
        for i in range(1, 21)
    ]
    rows = [
        _row(i, x=float(i), cons=0.5, esm=-1.0, sasa=50.0, llr=-0.4, y=1 if i < 5 else 0)
        for i in range(1, 21)
    ]
    scores = np.linspace(0.9, 0.1, 20)
    a = pocket_stage_feature_rows(rows, list(range(20)), scores, {"A": trace})
    flipped = [{**r, "y": 1 - int(r["y"])} for r in rows]
    b = pocket_stage_feature_rows(flipped, list(range(20)), scores, {"A": trace})
    assert a.shape[1] == len(POCKET2S_FEATURES)
    assert np.allclose(a, b, equal_nan=True)
    blank = pocket_stage_feature_rows(rows, list(range(20)), np.full(20, np.nan), {"A": trace})
    score_col = POCKET2S_FEATURES.index("p2_cluster_score")
    assert np.all(np.isnan(blank[:, score_col]))


def test_v3_feature_names_are_clean():
    extra = cols_for_v3(spatial=True, rankz=True, pocket2s=True)
    banned = extra + list(L2_EVO) + list(L2_FEATURES) + list(STRUCT_NB_FEATURES) + list(SPATIAL_FEATURES) + list(RANKZ_FEATURES) + list(POCKET2S_FEATURES)
    assert not any("fpocket" in c.lower() or "p2rank" in c.lower() for c in banned)
    assert "sasa_nb10_mean" in extra
    assert "cons_nbz8" in extra
    assert extra.count("esm_llr") == 1
    ids = [c["id"] for c in CANDIDATES]
    assert ids[0] == "spatial"
    assert BASELINE_ID == "seq+struct+zscore+search"
    assert "spatial+rankz+embed32+pocket2s" in ids
