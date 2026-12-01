from landfall.clinvar_l1 import clinvar_binary_label
from landfall.conservation import columns_from_homologs, needleman_wunsch, shannon_occupancy, site_scores
from landfall.pockets import pocket_center_hit
from landfall.structure_features import (
    BLOSUM62,
    L2_NEIGHBOR_FEATURES,
    L2_TABLE_FEATURES,
    add_geometry,
    cluster_sequences,
    disjoint_split,
    edge_vector,
    kmer_set,
    l2_node_vec,
    min_containment,
    rbf_expand,
    substitution_features,
)
from pipeline.l1_evo_gate import FEATURE_BOTH, FEATURE_ESM, FEATURE_MSA
from pipeline.train_l1 import FEATURE_C, FEATURE_ENSEMBLE, FEATURE_NO_EVO


def test_clinvar_binary_labels():
    assert clinvar_binary_label("Pathogenic") == 1
    assert clinvar_binary_label("Likely_benign") == 0
    assert clinvar_binary_label("Pathogenic/Likely_pathogenic") == 1
    assert clinvar_binary_label("Conflicting_interpretations_of_pathogenicity") is None
    assert clinvar_binary_label("Uncertain_significance") is None


def test_l1_features_do_not_include_alphamissense_or_clinvar():
    assert "am_pathogenicity" not in FEATURE_C
    assert "clnsig" not in FEATURE_C
    assert "y" not in FEATURE_C
    assert "am_pathogenicity" in FEATURE_ENSEMBLE
    assert "cons" in FEATURE_C
    assert "win_plddt" in FEATURE_C
    assert "nb_charge" in FEATURE_C
    assert "cons" not in FEATURE_NO_EVO
    assert "am_pathogenicity" not in FEATURE_BOTH
    assert "msa_depth" in FEATURE_BOTH
    assert "msa_gap_frac" in FEATURE_BOTH
    assert "esm_llr" in FEATURE_BOTH
    assert "esm_wt_logp" in FEATURE_BOTH
    assert "esm_missing" in FEATURE_BOTH
    assert "msa_depth" in FEATURE_MSA
    assert "esm_llr" in FEATURE_ESM
    assert "am_pathogenicity" not in FEATURE_MSA
    assert "am_pathogenicity" not in FEATURE_ESM


def test_blosum_and_charge_change():
    sub = substitution_features("V", "E")
    assert sub["blosum62"] == BLOSUM62[("V", "E")]
    assert sub["delta_charge"] == -1.0


def test_cluster_split_keeps_proteins_together():
    seqs = {
        "P1": "MKTFFVVVVAAAAKKKK",
        "P2": "MKTFFVVVVAAAARKKK",
        "Q1": "GGGGGGGGGGSSSSSSSS",
    }
    clusters = cluster_sequences(seqs, k=3, threshold=0.4)
    rows = [
        {"uniprot": "P1", "split": "train" if clusters["P1"] == clusters.get("P1") else "test"},
        {"uniprot": "P2", "split": "train"},
        {"uniprot": "Q1", "split": "test"},
    ]
    # same cluster ids for close sequences
    assert clusters["P1"] == clusters["P2"]
    assert clusters["Q1"] != clusters["P1"]
    assert disjoint_split(rows) is True


def test_kmer_containment_bounds():
    a = kmer_set("ACDEFGHIKL", 3)
    b = kmer_set("ACDEFGYYYY", 3)
    assert 0.0 < min_containment(a, b) < 1.0


def test_druglike_ligand_classes():
    from landfall.ligands import classify_comp, n_heavy_atoms, product_positive

    assert classify_comp("HOH") == "ignore"
    assert classify_comp("NAG") == "sugar"
    assert classify_comp("ZN") == "metal"
    assert classify_comp("ATP") == "cofactor"
    assert classify_comp("BAX", n_heavy=20) == "ligand"
    assert classify_comp("EDO", n_heavy=20) == "ignore"
    assert classify_comp("LIG", n_heavy=2) == "ignore"
    assert product_positive("ligand") and product_positive("cofactor")
    assert n_heavy_atoms([{"atom_id": "C1", "element": "C"}, {"atom_id": "H1", "element": "H"}]) == 1


def test_pocket_features_higher_in_a_cleft():
    from landfall.pocket_geometry import add_pocket_features

    trace = []
    n = 0
    for x in range(0, 18, 2):
        for y in range(0, 18, 2):
            for z in (0, 2, 4, 10, 12, 14):
                if 6 <= x <= 10 and 6 <= y <= 10 and z == 4:
                    continue
                n += 1
                trace.append(
                    {
                        "pos": n,
                        "aa": "A",
                        "x": float(x),
                        "y": float(y),
                        "z": float(z),
                        "plddt": 90.0,
                        "cb_dx": 0.0,
                        "cb_dy": 0.0,
                        "cb_dz": 1.0,
                        "heavy": [{"atom_id": "CA", "element": "C", "x": float(x), "y": float(y), "z": float(z)}],
                    }
                )
    add_pocket_features(trace)
    assert "ligsite" in trace[0]
    assert max(a["ligsite"] for a in trace) > min(a["ligsite"] for a in trace)
    assert "nb8_n" in trace[0]
    assert max(a["nb8_n"] for a in trace) > 0
    from landfall.pocket_geometry import ligsite_grid_pockets

    pockets = ligsite_grid_pockets(trace, top_n=3)
    assert pockets
    assert pockets[0]["center"] is not None
    assert pockets[0]["n_residues"] > 0
    assert set(L2_NEIGHBOR_FEATURES).isdisjoint(L2_TABLE_FEATURES)
    from pipeline.train_l2 import L2_FEATURES, _feature_cols

    assert "nb8_sasa_z" not in L2_FEATURES
    assert "nb8_sasa_z" in _feature_cols("l2-small-0.5")


def test_l2_features_are_ligand_free():
    trace = add_geometry(
        [
            {"pos": 1, "aa": "V", "x": 0.0, "y": 0.0, "z": 0.0, "plddt": 90.0},
            {"pos": 2, "aa": "A", "x": 4.0, "y": 0.0, "z": 0.0, "plddt": 80.0},
            {"pos": 3, "aa": "L", "x": 8.0, "y": 1.0, "z": 0.0, "plddt": 70.0},
        ]
    )
    assert "cleft" in trace[0]
    assert "plddt_z" in trace[0]
    assert "ss_boundary" in trace[0]
    assert "win_plddt" in trace[0]
    assert "nb_charge" in trace[0]
    assert "in_pocket" not in L2_TABLE_FEATURES
    assert "cons" in L2_TABLE_FEATURES
    vec = l2_node_vec(trace[0])
    assert len(vec) > 20
    assert all(isinstance(v, float) for v in vec)


def test_edge_rbf_and_direction_dim():
    vec = edge_vector({"x": 0.0, "y": 0.0, "z": 0.0}, {"x": 3.0, "y": 4.0, "z": 0.0}, 5.0)
    assert len(vec) == 1 + len(rbf_expand(5.0)) + 3
    assert abs(vec[0] - 0.5) < 1e-6


def test_paired_delta_ci_detects_lift():
    from landfall.ml_metrics import paired_delta_ci

    y = [0, 0, 0, 0, 1, 1, 1, 1] * 4
    base = [0.2, 0.3, 0.4, 0.6, 0.4, 0.5, 0.6, 0.7] * 4
    better = [0.1, 0.1, 0.2, 0.3, 0.8, 0.9, 0.9, 0.95] * 4
    rec = paired_delta_ci(y, base, better, metric="auroc")
    assert rec["delta"] is not None and rec["delta"] > 0.01
    assert rec["delta_ci"] is not None


def test_conservation_alignment_and_entropy():
    a, b = needleman_wunsch("ACDE", "ACDE")
    assert a == "ACDE" and b == "ACDE"
    long_a = "A" * 50 + "CDE" + "G" * 920
    long_b = "A" * 50 + "CDE" + "G" * 910
    qa, qb = needleman_wunsch(long_a, long_b)
    assert qa.replace("-", "") == long_a
    assert qb.replace("-", "") == long_b
    assert shannon_occupancy("AAAA") == 1.0
    rec = {"n_homologs": 1, "cons": [0.8, 0.2], "wt_freq": [1.0, 0.5], "columns": ["AA", "AC"]}
    scores = site_scores(rec, 1, "A", "C")
    assert scores["cons"] == 0.8
    assert scores["cons_missing"] == 0.0
    empty = site_scores(None, 1, "A", "C")
    assert empty["cons_missing"] == 1.0
    assert empty["msa_depth"] is None
    doc = columns_from_homologs("ACDE", ["ACDE", "ACDF"])
    assert doc["n_homologs"] == 1
    extra = site_scores(doc, 4, "E", "F")
    assert extra["cons_missing"] == 0.0
    assert extra["mut_logratio"] is not None
    assert extra["msa_depth"] is not None
    from landfall.conservation import columns_from_local_hits

    local = columns_from_local_hits("ACDE", [{"acc": "x", "qstart": 1, "qaln": "ACDE", "taln": "ACDF"}])
    assert local["n_homologs"] == 1
    assert local["columns"][3] == "EF"
    partial = columns_from_local_hits("ACDE", [{"acc": "x", "qstart": 1, "qaln": "AC", "taln": "AF"}])
    assert partial["cons"][0] is not None
    assert partial["cons"][3] is None
    assert site_scores(partial, 4, "E", "F")["mut_logratio"] is None


def test_esm_windows_cover_long_sequence():
    from landfall.evo import esm_llr, window_for_position, windows

    assert windows(1022) == [(0, 1022)]
    spans = windows(2000)
    assert spans[0] == (0, 1022)
    assert spans[-1][1] == 2000
    covered = set()
    for a, b in spans:
        covered.update(range(a, b))
    assert covered == set(range(2000))
    assert window_for_position(0, spans) == 0
    assert window_for_position(1999, spans) == len(spans) - 1
    rec = esm_llr([-0.2] * 20, "A", "C")
    assert rec["esm_missing"] == 0.0
    assert rec["esm_llr"] == 0.0
    assert esm_llr(None, "A", "C")["esm_missing"] == 1.0


def test_swiss_search_finds_homolog(tmp_path):
    from landfall.swiss_search import search_homologs

    query = "MKTLLLTLVVVTIVCLDLGYTKTLLLTLVVVTIVCLDLGYT"
    homolog = "MKTLLLTLVVVTIVCLDLGYTATLLLTLVVVTIVCLDLGYT"
    decoy = "A" * 80
    fa = tmp_path / "tiny.fa"
    fa.write_text(f">sp|P00001|Q_HUMAN\n{query}\n>sp|P00002|H_MOUSE\n{homolog}\n>sp|P00003|D_ECOLI\n{decoy}\n", encoding="utf-8")
    hits = search_homologs({"P00001": query}, fa, min_seeds=8, max_hits=5, min_containment_k=0.2)
    accs = [h["acc"] for h in hits["P00001"]]
    assert "P00002" in accs
    assert "P00001" not in accs
    assert "P00003" not in accs


def test_surface_points_oracle_hits_ligand():
    from landfall.pocket_geometry import add_pocket_features
    from landfall.pockets import pocket_center_hit
    from landfall.surface_points import cluster_scored_points, label_points, sample_sas_points
    import numpy as np

    trace = []
    n = 0
    for x in range(0, 12, 2):
        for y in range(0, 12, 2):
            for z in (0, 2, 4, 8, 10):
                if 4 <= x <= 8 and 4 <= y <= 8 and z == 4:
                    continue
                n += 1
                trace.append(
                    {
                        "pos": n,
                        "aa": "A",
                        "x": float(x),
                        "y": float(y),
                        "z": float(z),
                        "plddt": 90.0,
                        "cb_dx": 0.0,
                        "cb_dy": 0.0,
                        "cb_dz": 1.0,
                        "heavy": [{"atom_id": "CA", "element": "C", "x": float(x), "y": float(y), "z": float(z)}],
                    }
                )
    add_pocket_features(trace)
    points = sample_sas_points(trace)
    assert len(points) > 10
    lig = np.array([[6.0, 6.0, 5.0]])
    y = label_points(points, lig)
    assert int(y.sum()) >= 1
    from landfall.surface_points import attach_point_features, nms_cluster_pockets

    pockets = cluster_scored_points(points, y.astype(float), trace, threshold=0.5)
    rec = pocket_center_hit(pockets, [{"x": 6.0, "y": 6.0, "z": 5.0}], radius=4.0, top_n=3)
    nms = nms_cluster_pockets(points, y.astype(float), trace, threshold=0.5, top_n=3)
    rec_nms = pocket_center_hit(nms, [{"x": 6.0, "y": 6.0, "z": 5.0}], radius=4.0, top_n=3)
    assert rec["n_hit"] >= 1 or rec_nms["n_hit"] >= 1
    feats = attach_point_features(points, trace)
    assert feats and "ray_hit" in feats[0] and "enclose" in feats[0]
    inner = [f["ray_hit"] for f in feats if (f["x"] - 6) ** 2 + (f["y"] - 6) ** 2 < 16]
    outer = [f["ray_hit"] for f in feats if f["x"] < 2 or f["y"] < 2]
    if inner and outer:
        assert sum(inner) / len(inner) >= sum(outer) / len(outer) - 1e-6


def test_pocket_center_hit_radius():
    pred = [{"center": {"x": 0.0, "y": 0.0, "z": 0.0}}]
    lig = [{"x": 2.0, "y": 0.0, "z": 0.0}]
    rec = pocket_center_hit(pred, lig, radius=4.0, top_n=1)
    assert rec["n_hit"] == 1
    miss = pocket_center_hit(pred, [{"x": 9.0, "y": 0.0, "z": 0.0}], radius=4.0, top_n=1)
    assert miss["n_hit"] == 0


def test_attach_residue_oof_features():
    from landfall.surface_points import attach_residue_oof_features

    points = [{"symbol": "A", "x": 0.0, "y": 0.0, "z": 0.0, "nearest_pos": 1}]
    traces = {
        "A": [
            {"pos": 1, "x": 0.0, "y": 0.0, "z": 0.0},
            {"pos": 2, "x": 3.0, "y": 0.0, "z": 0.0},
        ]
    }
    attach_residue_oof_features(points, traces, {"A": {1: 0.2, 2: 0.9}}, radius=8.0)
    assert abs(points[0]["res_oof_nearest"] - 0.2) < 1e-6
    assert abs(points[0]["res_oof_max8"] - 0.9) < 1e-6
    assert points[0]["res_oof_mean8"] > 0.2


def test_nms_pocket_list_keeps_separated_centers():
    from landfall.pockets import nms_pocket_list

    pockets = [
        {"score": 3.0, "center": {"x": 0.0, "y": 0.0, "z": 0.0}},
        {"score": 2.0, "center": {"x": 1.0, "y": 0.0, "z": 0.0}},
        {"score": 1.0, "center": {"x": 10.0, "y": 0.0, "z": 0.0}},
    ]
    kept = nms_pocket_list(pockets, cluster_r=4.0, top_n=15)
    assert len(kept) == 2
    assert kept[0]["score"] == 3.0
    assert kept[1]["center"]["x"] == 10.0


def test_pocket_dca_vs_centroid_and_site_dedup():
    import numpy as np
    from landfall.pockets import cluster_ligand_sites, pocket_dca_hit

    pred = [{"center": {"x": 0.0, "y": 0.0, "z": 0.0}}]
    heavies = np.array([[3.0, 0.0, 0.0], [3.2, 0.1, 0.0], [20.0, 0.0, 0.0]])
    centroids = [{"x": 9.0, "y": 0.0, "z": 0.0}, {"x": 20.0, "y": 0.0, "z": 0.0}]
    assert pocket_center_hit(pred, centroids, radius=4.0, top_n=1)["n_hit"] == 0
    dca = pocket_dca_hit(pred, heavies, radius=4.0, top_n=1, site_r=4.0)
    assert dca["n_ligand_sites"] == 2
    assert dca["n_hit"] == 1
    sites = cluster_ligand_sites(heavies, radius=4.0)
    assert len(sites) == 2
    miss = pocket_dca_hit(pred, np.array([[9.0, 0.0, 0.0]]), radius=4.0, top_n=1)
    assert miss["n_hit"] == 0
