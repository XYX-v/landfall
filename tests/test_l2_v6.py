from pathlib import Path

import numpy as np

from landfall.l2_v4_pockets import HIT_RADIUS
from landfall.l2_v6_metrics import (
    ADOPT_ORACLE_FRAC,
    BOOT_SEED,
    CLUSTER_TOP_N,
    DCA_RADIUS,
    METRIC_IDS,
    PLAN_PATH,
    TOP_FRAC,
    adoption_pass,
    cluster_overlap,
    cluster_pockets_full,
    dca_protein_hit,
    min_center_to_ligand_atom,
    oracle_pockets_full,
    paired_mean_delta_ci,
    permute_scores,
    pockets_from_scores_full,
    residue_coverage,
    top_k_positions,
    tool_residue_scores,
)
from landfall.pockets import pocket_center_hit
from pipeline.l2_v4_data import residue_feature_cols, v3_best_cols
from pipeline.l2_v4_gate import CANDIDATE_IDS
from pipeline.l2_evo_gate import L2_EVO
from pipeline.train_l2 import L2_FEATURES, cluster_pockets


ROOT = Path(__file__).resolve().parents[1]


def _line(n=20, spacing=2.0):
    return [{"pos": i, "x": float(i * spacing), "y": 0.0, "z": 0.0, "comp": "A"} for i in range(1, n + 1)]


def test_plan_preregisters_three_metrics_and_adoption_rule():
    text = (ROOT / PLAN_PATH).read_text(encoding="utf-8")
    assert "M1" in text and "M2" in text and "M3" in text
    assert "Jaccard" in text
    assert "6.0" in text or "6Å" in text or "6.0Å" in text
    assert "0.50" in text or "50%" in text
    assert "事后修订" in text
    assert "center-hit" in text
    assert METRIC_IDS == ("M1", "M2", "M3")
    assert ADOPT_ORACLE_FRAC == 0.50
    assert DCA_RADIUS == 6.0
    assert TOP_FRAC == 0.1
    assert CLUSTER_TOP_N == 3
    assert BOOT_SEED == 20261201
    assert HIT_RADIUS == 4.0


def test_old_center_hit_still_four_and_not_used_as_v6_gate():
    pockets = [{"center": {"x": 0.0, "y": 0.0, "z": 0.0}, "residues": [{"uniprot_pos": 1}]}]
    hit = pocket_center_hit(pockets, [{"x": 4.0, "y": 0.0, "z": 0.0}], radius=HIT_RADIUS, top_n=3)
    miss = pocket_center_hit(pockets, [{"x": 4.01, "y": 0.0, "z": 0.0}], radius=HIT_RADIUS, top_n=3)
    assert hit["n_hit"] == 1
    assert miss["n_hit"] == 0
    atoms = np.array([[5.5, 0.0, 0.0]], dtype=float)
    assert dca_protein_hit(pockets, atoms, radius=DCA_RADIUS, top_n=3) == 1
    assert dca_protein_hit(pockets, atoms, radius=4.0, top_n=3) == 0


def test_m3_uses_nearest_ligand_atom_not_centroid():
    pockets = [{"center": {"x": 0.0, "y": 0.0, "z": 0.0}, "residues": [{"uniprot_pos": 1}]}]
    heavies = np.array([[5.0, 0.0, 0.0], [20.0, 0.0, 0.0]], dtype=float)
    d = min_center_to_ligand_atom(pockets, heavies, top_n=3)
    assert d is not None and abs(d - 5.0) < 1e-9
    assert dca_protein_hit(pockets, heavies, radius=6.0, top_n=3) == 1
    far_only = np.array([[10.0, 0.0, 0.0]], dtype=float)
    assert dca_protein_hit(pockets, far_only, radius=6.0, top_n=3) == 0
    assert dca_protein_hit(pockets, np.zeros((0, 3)), radius=6.0, top_n=3) is None
    assert dca_protein_hit(pockets, None, radius=6.0, top_n=3) is None


def test_m1_coverage_precision_recall_and_ca_radii():
    top = {1, 2, 3, 4}
    positives = {1, 2, 10}
    ca = {1: (4.0, 0.0, 0.0), 2: (5.0, 0.0, 0.0), 3: (6.0, 0.0, 0.0), 4: (10.0, 0.0, 0.0), 10: (0.0, 0.0, 0.0)}
    lig = np.array([[0.0, 0.0, 0.0]], dtype=float)
    rec = residue_coverage(top, positives, ca_by_pos=ca, ligand_xyz=lig)
    assert rec["prec_contact"] == 0.5
    assert abs(rec["rec_contact"] - 2 / 3) < 1e-9
    assert rec["frac_ca5"] == 0.5
    assert rec["frac_ca6"] == 0.75
    missing = residue_coverage(top, positives, ca_by_pos=ca, ligand_xyz=None)
    assert missing["frac_ca5"] is None and missing["frac_ca6"] is None


def test_m2_jaccard_not_center_distance():
    pockets = [
        {"residues": [{"uniprot_pos": 1}, {"uniprot_pos": 2}, {"uniprot_pos": 3}], "center": {"x": 50.0, "y": 0.0, "z": 0.0}},
        {"residues": [{"uniprot_pos": 8}], "center": {"x": 80.0, "y": 0.0, "z": 0.0}},
        {"residues": [{"uniprot_pos": 9}], "center": {"x": 90.0, "y": 0.0, "z": 0.0}},
    ]
    rec = cluster_overlap(pockets, {1, 2, 3, 4}, top_n=3)
    assert rec["n_pred"] == 5
    assert rec["n_overlap"] == 3
    assert abs(rec["jaccard"] - 3 / 6) < 1e-9
    assert pocket_center_hit(pockets, [{"x": 0.0, "y": 0.0, "z": 0.0}], radius=4.0, top_n=3)["n_hit"] == 0


def test_full_cluster_does_not_cap_at_eighty():
    trace = _line(100, spacing=1.0)
    scores = {i: 1.0 for i in range(1, 101)}
    capped = cluster_pockets(trace, scores, threshold=1.0)
    full = cluster_pockets_full(trace, scores, threshold=1.0)
    assert capped and len(capped[0]["residues"]) == 80
    assert full and len(full[0]["residues"]) == 100
    assert full[0]["n_residues"] == 100
    pockets = pockets_from_scores_full(trace, scores, top_frac=0.1, min_res=12)
    assert pockets
    oracle = oracle_pockets_full(trace, set(range(1, 90)))
    assert oracle and oracle[0]["n_residues"] >= 80


def test_top_k_and_permutation_are_deterministic():
    scores = {i: float(i) for i in range(1, 21)}
    top = top_k_positions(scores, top_frac=0.1, min_top=4)
    assert top == {17, 18, 19, 20}
    rng_a = np.random.default_rng(BOOT_SEED)
    rng_b = np.random.default_rng(BOOT_SEED)
    assert permute_scores(scores, rng_a) == permute_scores(scores, rng_b)
    empty = top_k_positions({1: float("nan"), 2: None})
    assert empty == set()


def test_tool_scores_do_not_fill_zero_for_missing():
    pockets = [
        {"score": 0.9, "residues": [{"uniprot_pos": 1}, {"uniprot_pos": 2}]},
        {"score": None, "residues": [{"uniprot_pos": 3}]},
    ]
    got = tool_residue_scores(pockets)
    assert got[1] == 0.9 and got[2] == 0.9
    assert 3 not in got
    assert 0.0 not in got.values()


def test_adoption_requires_ci_and_half_oracle():
    fail_ci = adoption_pass(0.4, 0.3, 0.5, delta_ci=[-0.01, 0.2])
    assert fail_ci["passed"] is False
    fail_oracle = adoption_pass(0.2, 0.05, 0.5, delta_ci=[0.01, 0.2])
    assert fail_oracle["passed"] is False
    ok = adoption_pass(0.3, 0.05, 0.5, delta_ci=[0.01, 0.4])
    assert ok["passed"] is True
    zero_oracle = adoption_pass(0.1, 0.0, 0.0, delta_ci=[0.01, 0.2])
    assert zero_oracle["passed"] is False
    rec = paired_mean_delta_ci([0.1] * 20, [0.4] * 20)
    assert rec["delta"] > 0
    assert rec["delta_ci"][0] > 0
    nan_pairs = paired_mean_delta_ci([0.1, None, 0.2], [0.3, 0.4, None])
    assert nan_pairs["n"] == 1


def test_v6_features_exclude_external_tools_and_keep_v4_candidates():
    cols = residue_feature_cols() + v3_best_cols() + list(L2_EVO) + list(L2_FEATURES)
    assert not any("fpocket" in c.lower() or "p2rank" in c.lower() for c in cols)
    assert set("ABCDE") <= set(CANDIDATE_IDS)
    assert HIT_RADIUS == 4.0
    from pipeline.l2_v6_gate import CANDIDATE_IDS as V6_IDS

    assert V6_IDS[:5] == ["A", "B", "C", "D", "E"]
