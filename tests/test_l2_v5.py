import numpy as np

from landfall.l2_v3_features import POCKET2S_FEATURES, fit_fold_pca, apply_fold_pca
from landfall.l2_v5_features import (
    BASELINE_ID,
    BOOT_SEED,
    CA8_RADIUS,
    DELTA_MIN,
    MLP_SEEDS,
    N_BOOT,
    RANK_MODES,
    ResidueGNN,
    ResidueMLP,
    SOFT_RADIUS,
    apply_impute_keep,
    apply_rank_mode,
    ca8_sequence_edges,
    embed_block,
    embed_feature_names,
    fit_impute_keep,
    leak_names,
    nan_mean_stack,
    nearest_ligand_dist,
    predict_gnn,
    predict_mlp,
    protein_score_rank,
    protein_score_z,
    residue_ligand_dists,
    soft_train_labels,
    train_residue_gnn,
    train_residue_mlp,
)
from landfall.ml_metrics import paired_delta_ci
from pipeline.l2_evo_gate import L2_EVO
from pipeline.l2_v4_data import residue_feature_cols, v3_best_cols
from pipeline.l2_v5_gate import CANDIDATES, MLP_GRID, OOF_V5
from pipeline.train_l2 import L2_FEATURES


def _row(pos, *, x, y=0, symbol="A", sasa=10.0):
    return {
        "symbol": symbol,
        "uniprot": "P00000",
        "protein_pos": pos,
        "aa": "A",
        "y": y,
        "sasa": sasa,
        "ca_x": x,
        "ca_y": 0.0,
        "ca_z": 0.0,
    }


def test_candidates_and_gate_constants():
    assert CANDIDATES == ["A", "B", "C", "D", "E", "F"]
    assert BASELINE_ID == "spatial+rankz+embed32+pocket2s"
    assert DELTA_MIN == 0.01
    assert BOOT_SEED == 20261201
    assert N_BOOT == 200
    assert MLP_SEEDS == (20261201, 20261202, 20261203)
    assert SOFT_RADIUS == 5.0
    assert CA8_RADIUS == 8.0
    assert {g["embed"] for g in MLP_GRID} <= {"full", "pca64", "pca128"}
    assert "pca16" not in {g["embed"] for g in MLP_GRID}
    assert "pca32" not in {g["embed"] for g in MLP_GRID}
    assert str(OOF_V5).endswith("l2_v5_oof_v3best.npz")


def test_feature_names_have_no_fpocket_p2rank():
    names = list(L2_EVO) + list(L2_FEATURES) + residue_feature_cols() + v3_best_cols()
    names += list(POCKET2S_FEATURES) + embed_feature_names("pca64") + embed_feature_names("pca128") + embed_feature_names("full")
    assert leak_names(names) == []
    assert "fpocket" not in " ".join(names).lower()
    assert "p2rank" not in " ".join(names).lower()


def test_impute_uses_train_median_not_zero():
    train = np.array([[1.0, np.nan], [3.0, np.nan], [np.nan, np.nan]], dtype=float)
    test = np.array([[np.nan, np.nan], [5.0, 9.0]], dtype=float)
    med, keep = fit_impute_keep(train)
    assert keep.tolist() == [True, False]
    assert abs(float(med[0]) - 2.0) < 1e-9
    out = apply_impute_keep(test, med, keep)
    assert out.shape == (2, 1)
    assert abs(out[0, 0] - 2.0) < 1e-9
    assert abs(out[1, 0] - 5.0) < 1e-9
    assert 0.0 not in out[0].tolist()


def test_pca_64_128_fit_train_fold_only():
    rng = np.random.default_rng(20261201)
    train = rng.normal(0.0, 1.0, size=(50, 10))
    test = rng.normal(6.0, 1.0, size=(12, 10))
    embed = np.vstack([train, test])
    tr = np.arange(50)
    block = embed_block(embed, tr, "pca64")
    assert block.shape[1] == 65
    pca_train = fit_fold_pca(train, 64)
    pca_all = fit_fold_pca(embed, 64)
    assert pca_train is not None and pca_all is not None
    assert np.allclose(pca_train.mean_, train.mean(axis=0))
    assert not np.allclose(pca_train.mean_, pca_all.mean_)
    missing = embed.copy()
    missing[3] = np.nan
    out = apply_fold_pca(pca_train, missing, 64)
    assert np.all(np.isnan(out[3]))
    full = embed_block(embed, tr, "full")
    assert full.shape[1] == 11
    assert full[-1, -1] == 0.0


def test_ca8_edges_sequence_and_isolated():
    rows = [
        _row(1, x=0.0),
        _row(2, x=4.0),
        _row(3, x=40.0),
        _row(1, x=0.0, symbol="B"),
    ]
    src, dst = ca8_sequence_edges(rows)
    pairs = {(int(a), int(b)) for a, b in zip(src.tolist(), dst.tolist())}
    assert (0, 1) in pairs and (1, 0) in pairs
    assert (0, 2) not in pairs
    assert (2, 3) not in pairs
    assert 3 not in src.tolist() and 3 not in dst.tolist()
    far = [_row(1, x=0.0), _row(2, x=9.0)]
    src_f, dst_f = ca8_sequence_edges(far)
    assert (0, 1) in {(int(a), int(b)) for a, b in zip(src_f.tolist(), dst_f.tolist())}
    no_seq = [
        {"symbol": "A", "protein_pos": 1, "ca_x": 0.0, "ca_y": 0.0, "ca_z": 0.0},
        {"symbol": "A", "protein_pos": 10, "ca_x": 9.0, "ca_y": 0.0, "ca_z": 0.0},
    ]
    src_n, dst_n = ca8_sequence_edges(no_seq)
    assert src_n.size == 0 and dst_n.size == 0


def test_soft_labels_train_only_and_missing_dist():
    y = np.array([1, 0, 0, 0], dtype=int)
    dist = np.array([0.4, 2.0, 6.0, np.nan], dtype=float)
    soft = soft_train_labels(y, dist)
    assert soft[0] == 1.0
    assert 0.3 <= soft[1] < 1.0
    assert abs(soft[1] - (1.0 - 2.0 / 5.0)) < 1e-9
    assert soft[2] == 0.0
    assert soft[3] == 0.0
    assert y.tolist() == [1, 0, 0, 0]
    hard = paired_delta_ci(y, [0.1, 0.2, 0.2, 0.2], [0.9, 0.8, 0.1, 0.1], metric="auprc", seed=20261201, n_boot=200)
    assert hard["base"]["n_pos"] == 1


def test_ligand_dist_missing_not_zero():
    rows = [_row(1, x=0.0), _row(2, x=3.0, symbol="B")]
    genes = {"A": {"ligand_centers_af": [{"x": 1.0, "y": 0.0, "z": 0.0}]}}
    dist = residue_ligand_dists(rows, genes)
    assert np.isfinite(dist[0])
    assert np.isnan(dist[1])
    assert nearest_ligand_dist((0.0, 0.0, 0.0), []) is None


def test_protein_rank_z_leave_missing():
    scores = np.array([0.1, 0.9, np.nan, 0.2], dtype=float)
    groups = np.array(["A", "A", "A", "B"])
    rank = protein_score_rank(scores, groups)
    z = protein_score_z(scores, groups)
    assert np.isnan(rank[2]) and np.isnan(rank[3])
    assert np.isnan(z[2]) and np.isnan(z[3])
    assert rank[1] == 1.0
    mixed = apply_rank_mode(scores, groups, "rankz")
    assert np.isnan(mixed[2])
    assert set(RANK_MODES) == {"rank", "z", "rankz"}


def test_nan_mean_stack_skips_nan():
    a = np.array([1.0, np.nan, 0.5])
    b = np.array([np.nan, np.nan, 1.5])
    m = nan_mean_stack([a, b])
    assert abs(m[0] - 1.0) < 1e-9
    assert np.isnan(m[1])
    assert abs(m[2] - 1.0) < 1e-9


def test_mlp_two_layers_dropout_and_gnn_one_layer():
    mlp = ResidueMLP(4, hidden=8, dropout=0.25)
    assert mlp.n_hidden_linear() == 2
    assert mlp.n_dropout() == 2
    gnn = ResidueGNN(4, hidden=8, dropout=0.25)
    assert gnn.n_layers == 1
    rng = np.random.default_rng(20261201)
    x = rng.normal(size=(40, 4)).astype(np.float32)
    y = np.array([0, 1] * 20, dtype=float)
    groups_tr = np.arange(32)
    model = train_residue_mlp(x, y, y, groups_tr, np.arange(32, 40), hidden=8, dropout=0.2, lr=1e-2, seed=20261201, epochs=5, patience=5, device="cpu")
    pred = predict_mlp(model, x, device="cpu")
    assert pred.shape == (40,)
    assert np.all(np.isfinite(pred))
    src = np.array([0, 1, 1, 2], dtype=np.int64)
    dst = np.array([1, 0, 2, 1], dtype=np.int64)
    gmodel = train_residue_gnn(x, y, y, src, dst, groups_tr, np.arange(32, 40), hidden=8, dropout=0.2, lr=1e-2, seed=20261201, epochs=5, patience=5, device="cpu")
    gpred = predict_gnn(gmodel, x, src, dst, device="cpu")
    assert gpred.shape == (40,)
    isolated = np.zeros(0, dtype=np.int64)
    gpred2 = predict_gnn(gmodel, x[:3], isolated, isolated, device="cpu")
    assert gpred2.shape == (3,)
    assert np.all(np.isfinite(gpred2))
