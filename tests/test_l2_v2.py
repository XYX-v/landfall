from landfall.evo_features_l2 import (
    SEQ_WINDOW_FEATURES,
    STRUCT_NB_FEATURES,
    ZSCORE_FEATURES,
    attach_l2_v2_features,
    attach_protein_zscores,
    attach_sequence_neighborhood,
    attach_structure_neighborhood,
    cols_for,
    protein_zscore,
    window_aggregate,
)
from pipeline.l2_evo_gate import L2_EVO
from pipeline.train_l2 import L2_FEATURES


def test_window_and_zscore_leave_missing_as_none():
    by_pos = {1: None, 2: -0.4, 3: -1.2}
    assert window_aggregate(by_pos, 1, 3, "mean") == (-0.4 + -1.2) / 2
    assert window_aggregate({1: None}, 1, 3, "min") is None
    assert protein_zscore([None, None]) == [None, None]
    assert protein_zscore([0.5, None]) == [None, None]
    zs = protein_zscore([0.0, 2.0, None])
    assert zs[2] is None
    assert abs(zs[0] + 1.0) < 1e-9
    assert abs(zs[1] - 1.0) < 1e-9
    rows = [
        {"symbol": "A", "protein_pos": 1, "y": 1, "esm_wt_logp": None, "cons": 0.2, "ca_x": 0.0, "ca_y": 0.0, "ca_z": 0.0},
        {"symbol": "A", "protein_pos": 2, "y": 0, "esm_wt_logp": -0.5, "cons": None, "ca_x": 3.0, "ca_y": 0.0, "ca_z": 0.0},
        {"symbol": "A", "protein_pos": 3, "y": 1, "esm_wt_logp": -1.5, "cons": 0.8, "ca_x": 20.0, "ca_y": 0.0, "ca_z": 0.0},
    ]
    attach_sequence_neighborhood(rows, windows=(3,))
    attach_protein_zscores(rows)
    attach_l2_v2_features(rows)
    assert rows[0]["y"] == 1 and rows[1]["y"] == 0
    assert rows[0]["esm_wt_logp"] is None
    assert rows[1]["cons"] is None
    assert rows[0]["esm_wt_logp_win3_mean"] == (-0.5 + -1.5) / 2
    assert rows[1]["cons_win3_mean"] == (0.2 + 0.8) / 2
    assert rows[0]["esm_wt_logp_z"] is None
    assert rows[1]["cons_z"] is None
    assert 0.0 not in (rows[0]["esm_wt_logp_z"], rows[1]["cons_z"], rows[1]["cons_win3_max"])


def test_structure_nb_8a_excludes_far_and_self():
    rows = [
        {"symbol": "A", "protein_pos": 1, "esm_wt_logp": -1.0, "cons": 0.1, "ca_x": 0.0, "ca_y": 0.0, "ca_z": 0.0},
        {"symbol": "A", "protein_pos": 2, "esm_wt_logp": -3.0, "cons": 0.9, "ca_x": 4.0, "ca_y": 0.0, "ca_z": 0.0},
        {"symbol": "A", "protein_pos": 3, "esm_wt_logp": -9.0, "cons": 0.5, "ca_x": 40.0, "ca_y": 0.0, "ca_z": 0.0},
    ]
    attach_structure_neighborhood(rows, radius=8.0)
    attach_l2_v2_features(rows)
    assert rows[0]["esm_wt_logp_nb8_mean"] == -3.0
    assert rows[0]["esm_wt_logp_nb8_max"] == -3.0
    assert rows[0]["cons_nb8_max"] == 0.9
    assert rows[2]["esm_wt_logp_nb8_mean"] is None
    assert rows[2]["cons_nb8_mean"] is None
    extra = cols_for(seq=True, struct=True, zscore=True)
    banned = extra + list(L2_EVO) + list(L2_FEATURES)
    assert not any("fpocket" in c.lower() or "p2rank" in c.lower() for c in banned)
    assert set(SEQ_WINDOW_FEATURES + STRUCT_NB_FEATURES + ZSCORE_FEATURES) <= set(extra)
    assert "esm_wt_logp" in L2_EVO
