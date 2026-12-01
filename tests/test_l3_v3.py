from pathlib import Path

from landfall.l3_chembl import drop_label
from landfall.l3_v2_features import BANNED_SUBSTRINGS
from landfall.l3_v3_labels import (
    LOG10_20,
    LOG10_5,
    N_BOOT,
    SEED,
    clean_subset_mask,
    delta_pchembl,
    is_threshold_edge,
    mutation_aggregate_target,
    sample_weights_C,
    summarize_pair_conflicts,
    training_keep_A,
    y_from_delta,
)
from landfall.ml_metrics import paired_delta_ci


def _row(**kwargs):
    base = {
        "accession": "P00001",
        "mutation": "T790M",
        "molregno": 1,
        "standard_type": "IC50",
        "doc_id": 10,
        "target_type": "SINGLE PROTEIN",
        "scaffold": "AAAAAAAAAAAAAA",
        "wt_pchembl": 8.0,
        "mutant_pchembl": 7.5,
        "delta_pchembl": 0.5,
        "y": 0,
        "delta_volume": -20.0,
    }
    base.update(kwargs)
    if "wt_pchembl" in kwargs or "mutant_pchembl" in kwargs:
        base["delta_pchembl"] = float(base["wt_pchembl"]) - float(base["mutant_pchembl"])
        base["y"] = drop_label(base["wt_pchembl"], base["mutant_pchembl"])
    return base


def test_tenfold_cut_unchanged_and_edge_is_5_to_20x():
    assert drop_label(8.0, 6.9) == 1
    assert drop_label(8.0, 7.1) == 0
    assert y_from_delta(1.0) == 1
    assert y_from_delta(0.999) == 0
    assert is_threshold_edge(LOG10_5)
    assert is_threshold_edge(1.0)
    assert is_threshold_edge(LOG10_20)
    assert not is_threshold_edge(LOG10_5 - 1e-6)
    assert not is_threshold_edge(LOG10_20 + 1e-6)
    assert abs(LOG10_5 - 0.69897) < 1e-5
    assert SEED == 20261201
    assert N_BOOT == 200


def test_v2_style_mixed_mutation_is_sar_not_same_pair_clash():
    rows = [
        _row(molregno=1, wt_pchembl=8.0, mutant_pchembl=6.5),
        _row(molregno=2, wt_pchembl=8.0, mutant_pchembl=7.8),
        _row(accession="P00002", mutation="L858R", molregno=3, wt_pchembl=8.0, mutant_pchembl=7.9),
        _row(accession="P00002", mutation="L858R", molregno=4, wt_pchembl=8.0, mutant_pchembl=7.7),
    ]
    rec = summarize_pair_conflicts(rows)
    assert rec["n_mutation_y_mixed"] == 1
    assert rec["n_mutation_mixed_mol_internally_consistent"] == 1
    assert rec["n_mut_mol_y_mixed"] == 0


def test_training_keep_A_drops_straddle_and_cross_type():
    rows = [
        _row(molregno=1, standard_type="IC50", wt_pchembl=8.0, mutant_pchembl=6.5, doc_id=1),
        _row(molregno=1, standard_type="IC50", wt_pchembl=8.0, mutant_pchembl=7.6, doc_id=2),
        _row(molregno=2, standard_type="IC50", wt_pchembl=8.0, mutant_pchembl=6.0, doc_id=3),
        _row(molregno=3, standard_type="IC50", wt_pchembl=8.0, mutant_pchembl=6.2),
        _row(molregno=3, standard_type="Ki", wt_pchembl=8.0, mutant_pchembl=7.5),
    ]
    spec = training_keep_A(rows)
    assert spec["keep"][0] is False and spec["keep"][1] is False
    assert spec["keep"][2] is True
    assert spec["keep"][3] is False and spec["keep"][4] is False
    assert spec["n_drop"] >= 4


def test_soft_weights_downweight_edge_not_clear():
    rows = [
        _row(wt_pchembl=8.0, mutant_pchembl=7.0),
        _row(wt_pchembl=8.0, mutant_pchembl=8.0),
        _row(wt_pchembl=8.0, mutant_pchembl=5.0),
    ]
    w = sample_weights_C(rows)
    assert w[0] < w[1]
    assert w[0] < w[2]
    assert abs(w[1] - 1.0) < 1e-9
    assert abs(w[2] - 1.0) < 1e-9
    w2 = sample_weights_C(rows, extra_spread=[1.2, 0.0, 0.0])
    assert w2[0] < w[0]


def test_clean_subset_and_mutation_aggregate():
    rows = [
        _row(wt_pchembl=8.0, mutant_pchembl=7.5, target_type="SINGLE PROTEIN"),
        _row(molregno=9, wt_pchembl=8.0, mutant_pchembl=6.0, target_type="CHIMERIC PROTEIN"),
        _row(accession="P9", mutation="V600E", molregno=1, wt_pchembl=8.0, mutant_pchembl=5.5),
        _row(accession="P9", mutation="V600E", molregno=2, wt_pchembl=8.0, mutant_pchembl=7.9),
    ]
    rec = clean_subset_mask(rows)
    assert rec["keep"][0] is True
    assert rec["keep"][1] is False
    assert rec["drop_reasons"]["not_single_protein"] >= 1
    means = mutation_aggregate_target(rows)
    assert means[2] == means[3]
    assert 0.0 < means[2] < 1.0
    assert delta_pchembl(rows[0]) == 0.5


def test_gate_threshold_and_banned_features():
    y = [1] * 40 + [0] * 160
    base = [0.2] * 200
    better = [0.9] * 40 + [0.1] * 160
    rec = paired_delta_ci(y, base, better, metric="auprc", seed=20261201, n_boot=200)
    assert rec["passed"] is True
    rec2 = paired_delta_ci(y, better, base, metric="auprc", seed=20261201, n_boot=200)
    assert rec2["passed"] is False
    from pipeline.l3_v3_data import MUT_ONLY_COLS, PHYS_COLS

    blob = " ".join(PHYS_COLS + MUT_ONLY_COLS).lower()
    for bad in BANNED_SUBSTRINGS:
        assert bad not in blob


def test_v3_scripts_hold_out_frozen_test_and_official_metrics():
    root = Path(__file__).resolve().parents[1]
    gate = (root / "pipeline" / "l3_v3_gate.py").read_text(encoding="utf-8")
    diag = (root / "pipeline" / "l3_v3_diagnose.py").read_text(encoding="utf-8")
    data = (root / "pipeline" / "l3_v3_data.py").read_text(encoding="utf-8")
    chembl = (root / "pipeline" / "l3_v3_chembl.py").read_text(encoding="utf-8")
    plan = (root / "docs" / "l3-v3-plan.md").read_text(encoding="utf-8")
    for text in (gate, diag, data):
        assert "official_test_used" in text or "frozen" in text.lower()
        assert "load_train_rows" in text or "pack_train_bundle" in text
    assert "models/l3/metrics.json" not in gate or "not overwrite" in gate.lower() or "unchanged" in gate.lower()
    assert "RESULTS / \"l3_v3_gate.json\"" in gate or "l3_v3_gate.json" in gate
    assert "metrics.json" not in gate.split("l3_v3_gate.json")[-1][:400] or "unchanged" in gate
    assert "bindingdb" in (chembl + plan).lower()
    assert "urllib" not in chembl and "requests" not in chembl
    assert "20261201" in gate
    assert "n_boot" in gate.lower() or "N_BOOT" in gate
    src = root / "src" / "landfall" / "l3_v3_labels.py"
    assert src.exists()
    assert (root / "docs" / "l3-v3-plan.md").exists()
    assert "fpocket" not in PHYS_COLS_TEXT()
    from pipeline.l3_v2_data import frozen_test_accessions, load_train_rows
    from pipeline.paths import RESULTS, SLICES

    if (SLICES / "l3" / "pairs.json").exists() and (RESULTS / "l3_per_target.json").exists():
        test = frozen_test_accessions()
        assert len(test) == 55
        rows = load_train_rows()
        assert {str(r["accession"]) for r in rows}.isdisjoint(test)


def PHYS_COLS_TEXT() -> str:
    from pipeline.l3_v3_data import MUT_ONLY_COLS, PHYS_COLS

    return " ".join(PHYS_COLS + MUT_ONLY_COLS).lower()
