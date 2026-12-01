import numpy as np

from landfall.l2_v4_pockets import (
    CLUSTER_FEATURE_NAMES,
    HIT_RADIUS,
    KDE_BANDWIDTHS,
    cluster_shape_features,
    hits_at_k,
    kde_peak_pockets,
    local_mean_pockets,
    oracle_pockets_from_positives,
    paired_hit_delta_ci,
    proximity_label,
    rerank_pockets,
    score_from_distance,
    shape_rank_score,
    single_mean_pocket,
)
from landfall.pockets import pocket_center_hit
from pipeline.l2_v4_data import residue_feature_cols, v3_best_cols
from pipeline.l2_v4_gate import CANDIDATE_IDS, DELTA_MIN
from pipeline.l2_evo_gate import L2_EVO
from pipeline.train_l2 import L2_FEATURES, cluster_pockets


def _trace_line(n=20, spacing=3.0):
    return [{"pos": i, "x": float(i * spacing), "y": 0.0, "z": 0.0, "comp": "A", "sasa": 40.0, "burial": 0.2, "pocketness": 0.5} for i in range(1, n + 1)]


def test_hit_radius_is_four_and_not_dca():
    pockets = [{"center": {"x": 0.0, "y": 0.0, "z": 0.0}, "residues": []}]
    hit = pocket_center_hit(pockets, [{"x": 4.0, "y": 0.0, "z": 0.0}], radius=HIT_RADIUS, top_n=3)
    miss = pocket_center_hit(pockets, [{"x": 4.01, "y": 0.0, "z": 0.0}], radius=HIT_RADIUS, top_n=3)
    assert HIT_RADIUS == 4.0
    assert hit["n_hit"] == 1
    assert miss["n_hit"] == 0


def test_oracle_surrounds_ligand_then_misses_one_sided():
    cube = []
    for i, (x, y, z) in enumerate(
        [(4, 0, 0), (-4, 0, 0), (0, 4, 0), (0, -4, 0), (0, 0, 4), (0, 0, -4), (3, 3, 0), (-3, -3, 0)],
        start=1,
    ):
        cube.append({"pos": i, "x": float(x), "y": float(y), "z": float(z), "comp": "A", "sasa": 50.0})
    ligand = [{"x": 0.0, "y": 0.0, "z": 0.0}]
    pockets = oracle_pockets_from_positives(cube, [t["pos"] for t in cube])
    rec = pocket_center_hit(pockets, ligand, radius=4.0, top_n=3)
    assert rec["n_hit"] >= 1
    one_side = [{"pos": i, "x": 10.0 + i, "y": 0.0, "z": 0.0, "comp": "A"} for i in range(1, 9)]
    far = oracle_pockets_from_positives(one_side, [t["pos"] for t in one_side])
    miss = pocket_center_hit(far, [{"x": 0.0, "y": 0.0, "z": 0.0}], radius=4.0, top_n=3)
    assert miss["n_hit"] == 0
    single = single_mean_pocket(one_side, [t["pos"] for t in one_side])
    assert single[0]["center"]["x"] > 10.0


def test_local_mean_requires_nearby_positives():
    trace = _trace_line(12, spacing=2.0)
    centers = [{"x": 2.0, "y": 0.0, "z": 0.0}]
    got = local_mean_pockets(trace, list(range(1, 13)), centers, neighbor_r=8.0)
    assert got
    rec = pocket_center_hit(got, centers, radius=4.0, top_n=3)
    assert rec["n_hit"] == 1
    empty = local_mean_pockets(trace, [12], centers, neighbor_r=4.0)
    assert empty == []


def test_kde_two_blobs_and_bandwidths():
    trace = []
    scores = {}
    for i in range(1, 9):
        trace.append({"pos": i, "x": float(i), "y": 0.0, "z": 0.0, "comp": "A"})
        scores[i] = 0.9 if i <= 3 else 0.05
    for i in range(9, 17):
        trace.append({"pos": i, "x": 40.0 + (i - 9), "y": 0.0, "z": 0.0, "comp": "A"})
        scores[i] = 0.85 if i <= 11 else 0.05
    peaks = kde_peak_pockets(trace, scores, bandwidth=6.0, top_n=5)
    assert len(peaks) >= 2
    xs = sorted(p["center"]["x"] for p in peaks[:2])
    assert xs[0] < 8.0
    assert xs[1] > 35.0
    assert KDE_BANDWIDTHS == (6.0, 8.0, 10.0)
    missing_scores = {1: None, 2: float("nan")}
    none_peaks = kde_peak_pockets(trace[:2], missing_scores, bandwidth=6.0)
    assert none_peaks == []


def test_cluster_features_leave_missing_and_rank():
    line = [{"pos": i, "x": float(i * 4), "y": 0.0, "z": 0.0, "comp": "A", "sasa": None, "burial": None, "pocketness": None} for i in range(1, 6)]
    pocket = {"residues": [{"uniprot_pos": i} for i in range(1, 6)], "score": 0.4}
    feat = cluster_shape_features(pocket, line, {1: 0.2, 2: 0.8})
    assert feat["sasa_mean"] is None
    assert feat["sasa_mean_missing"] == 1.0
    assert feat["score_sum"] == 1.0
    assert 0.0 not in (feat["sasa_mean"], feat["burial_mean"], feat["pocketness_mean"])
    sph_line = feat["sphericity"]
    blob = [
        {"pos": 1, "x": 0.0, "y": 0.0, "z": 0.0, "sasa": 80.0, "burial": 0.1, "pocketness": 0.7},
        {"pos": 2, "x": 1.0, "y": 0.0, "z": 0.0, "sasa": 70.0, "burial": 0.1, "pocketness": 0.6},
        {"pos": 3, "x": 0.0, "y": 1.0, "z": 0.0, "sasa": 60.0, "burial": 0.2, "pocketness": 0.5},
        {"pos": 4, "x": 0.0, "y": 0.0, "z": 1.0, "sasa": 50.0, "burial": 0.2, "pocketness": 0.4},
    ]
    feat_blob = cluster_shape_features({"residues": [{"uniprot_pos": i} for i in range(1, 5)]}, blob, {i: 0.5 for i in range(1, 5)})
    if sph_line is not None and feat_blob["sphericity"] is not None:
        assert feat_blob["sphericity"] > sph_line
    keyed = rerank_pockets([{"id": "a"}, {"id": "b"}, {"id": "c"}], [0.1, None, 0.9])
    assert [p["id"] for p in keyed] == ["c", "a", "b"]
    assert shape_rank_score({"score_sum": None, "sphericity": 1.0}) is None
    assert "fpocket" not in " ".join(CLUSTER_FEATURE_NAMES).lower()
    assert "p2rank" not in " ".join(CLUSTER_FEATURE_NAMES).lower()


def test_distance_score_and_proximity_do_not_fill_zero():
    pred = np.array([0.0, 4.0, np.nan], dtype=float)
    sc = score_from_distance(pred)
    assert sc[0] == 1.0
    assert abs(sc[1] - 1.0 / 5.0) < 1e-9
    assert np.isnan(sc[2])
    assert proximity_label(None) is None
    assert proximity_label(8.0) == 1
    assert proximity_label(8.01) == 0


def test_paired_hit_gate_threshold():
    base = [0] * 116
    weak = [1] * 4 + [0] * 112
    strong = [1] * 12 + [0] * 104
    rec_weak = paired_hit_delta_ci(base, weak)
    rec_strong = paired_hit_delta_ci(weak, strong)
    assert rec_weak["passed"] is False
    assert rec_strong["delta"] >= 0.05
    assert rec_strong["delta_ci"][0] > 0
    assert rec_strong["passed"] is True
    same = paired_hit_delta_ci(weak, weak)
    assert same["passed"] is False


def test_hits_at_k_uses_existing_order():
    pockets = [
        {"center": {"x": 20.0, "y": 0.0, "z": 0.0}},
        {"center": {"x": 0.0, "y": 0.0, "z": 0.0}},
        {"center": {"x": 30.0, "y": 0.0, "z": 0.0}},
    ]
    rec = hits_at_k(pockets, [{"x": 0.0, "y": 0.0, "z": 0.0}], ks=(1, 3))
    assert rec[1]["n_hit"] == 0
    assert rec[3]["n_hit"] == 1
    assert rec[-1]["n_hit"] == 1


def test_v4_feature_lists_exclude_external_tools():
    cols = residue_feature_cols() + v3_best_cols() + list(L2_EVO) + list(L2_FEATURES)
    assert not any("fpocket" in c.lower() or "p2rank" in c.lower() for c in cols)
    assert cluster_pockets.__name__ == "cluster_pockets"
    assert CANDIDATE_IDS[:5] == ["A", "A6", "A8", "A10", "B"]
    assert set("ABCDE") <= set(CANDIDATE_IDS)
    assert DELTA_MIN == 0.05
    assert HIT_RADIUS == 4.0
