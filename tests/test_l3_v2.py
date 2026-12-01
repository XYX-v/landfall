from pathlib import Path
from types import SimpleNamespace

from landfall.l3_v2_features import (
    BANNED_SUBSTRINGS,
    HOTSPOT_FEATURES,
    INTERACT_FEATURES,
    RANK_FEATURES,
    STRUCT_DIST_FEATURES,
    af_ligand_distance,
    apply_hotspot,
    assert_no_banned,
    cols_for,
    empty_struct_dist,
    hotspot_tables,
    interaction_features,
    min_ligand_atom_distance,
    prefer_struct,
    rdkit_descriptors,
)
from landfall.l3_v2_features import attach_protein_ranks
from landfall.ml_metrics import paired_delta_ci


def test_missing_distance_is_none_not_zero():
    miss = empty_struct_dist()
    assert miss["lig_min_dist"] is None
    assert miss["in_pocket"] is None
    assert miss["lig_dist_missing"] == 1.0
    assert 0.0 not in (miss["lig_min_dist"], miss["in_pocket"])
    atoms = [
        SimpleNamespace(group="ATOM", sifts_num=10, sifts_acc="P00001", x=0.0, y=0.0, z=0.0, atom_id="CA", element="C"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.0, y=0.0, z=0.0, atom_id="C1", element="C", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.2, y=0.1, z=0.0, atom_id="C2", element="C", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.1, y=-0.1, z=0.0, atom_id="N1", element="N", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.4, y=0.2, z=0.1, atom_id="O1", element="O", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=2.8, y=0.0, z=0.2, atom_id="C3", element="C", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=2.9, y=0.3, z=-0.1, atom_id="C4", element="C", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.3, y=-0.2, z=0.1, atom_id="C5", element="C", comp="ATP", asym="A"),
        SimpleNamespace(group="HETATM", sifts_num=None, sifts_acc=None, x=3.5, y=0.1, z=-0.2, atom_id="C6", element="C", comp="ATP", asym="A"),
    ]
    got = min_ligand_atom_distance(atoms, "P00001", [10, 99])
    assert got[10]["lig_dist_missing"] == 0.0
    assert got[10]["lig_min_dist"] is not None and got[10]["lig_min_dist"] > 0
    assert got[10]["in_pocket"] == 1.0
    assert got[99]["lig_min_dist"] is None
    assert got[99]["lig_dist_missing"] == 1.0
    assert got[99]["in_pocket"] is None


def test_af_distance_and_prefer_crystal():
    ca = {5: (0.0, 0.0, 0.0), 6: (4.0, 0.0, 0.0)}
    af = af_ligand_distance(ca, 5, ligand_centers=[{"x": 2.0, "y": 0.0, "z": 0.0}], ligand_positions=[6])
    assert af["lig_min_dist"] == 2.0
    assert af["lig_source_af"] == 1.0
    miss = af_ligand_distance({}, 5, ligand_centers=[{"x": 1.0, "y": 0.0, "z": 0.0}])
    assert miss["lig_min_dist"] is None
    crystal = empty_struct_dist()
    crystal.update({"lig_min_dist": 3.5, "lig_dist_missing": 0.0, "in_pocket": 1.0, "pocket_missing": 0.0, "lig_source_cocrystal": 1.0})
    chosen = prefer_struct(crystal, af)
    assert chosen["lig_min_dist"] == 3.5
    assert chosen["lig_source_cocrystal"] == 1.0
    fallback = prefer_struct(empty_struct_dist(), af)
    assert fallback["lig_min_dist"] == 2.0


def test_interactions_and_ranks_keep_missing():
    row = {"delta_volume": -20.0, "alogp": 2.0, "mw_freebase": 300.0, "delta_hydro": None, "delta_charge": 1.0, "hba": 3.0, "hbd": None, "blosum62": -3.0, "qed_weighted": None}
    inter = interaction_features(row)
    assert inter["vol_x_alogp"] == 40.0
    assert inter["hydro_x_alogp"] is None
    assert inter["vol_x_hbd"] is None
    assert inter["blosum_x_qed"] is None
    rows = [
        {"accession": "A", "delta_volume": 10.0, "blosum62": None, "delta_hydro": 1.0, "delta_charge": 0.0},
        {"accession": "A", "delta_volume": 30.0, "blosum62": -1.0, "delta_hydro": 3.0, "delta_charge": 2.0},
        {"accession": "B", "delta_volume": None, "blosum62": 0.0, "delta_hydro": 0.0, "delta_charge": 0.0},
    ]
    attach_protein_ranks(rows)
    assert rows[0]["delta_volume_z"] is not None
    assert rows[0]["blosum62_z"] is None
    assert rows[2]["delta_volume_z"] is None
    rd = rdkit_descriptors(None)
    assert rd["rdkit_mw"] is None
    assert rd["rdkit_missing"] == 1.0


def test_hotspot_prior_uses_only_provided_train_rows():
    train = [
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.2, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.21, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.22, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.19, "y": 0},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.18, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.23, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.24, "y": 1},
        {"first_wt": "T", "first_mut": "M", "pos_frac": 0.25, "y": 1},
        {"first_wt": "V", "first_mut": "E", "pos_frac": 0.9, "y": 0},
    ]
    held = [{"first_wt": "T", "first_mut": "M", "pos_frac": 0.2, "y": 0}, {"first_wt": "A", "first_mut": "G", "pos_frac": 0.5, "y": 1}]
    tables = hotspot_tables(train)
    assert ("T", "M") in tables["aa"]
    assert ("A", "G") not in tables["aa"]
    apply_hotspot(held, tables)
    assert held[0]["hotspot_aa_missing"] == 0.0
    assert held[1]["hotspot_aa_rate"] is None
    assert held[1]["hotspot_aa_missing"] == 1.0
    assert held[0]["y"] == 0


def test_feature_lists_ban_tools_and_activity():
    cols = cols_for(struct=True, rdkit=True, interact=True, rank=True, hotspot=True)
    assert_no_banned(cols)
    blob = " ".join(cols + list(STRUCT_DIST_FEATURES) + list(INTERACT_FEATURES) + list(RANK_FEATURES) + list(HOTSPOT_FEATURES)).lower()
    for bad in BANNED_SUBSTRINGS:
        assert bad not in blob
    text = (Path(__file__).resolve().parents[1] / "pipeline" / "l3_v2_gate.py").read_text(encoding="utf-8")
    assert "models/l3/metrics.json" not in text or "not overwrite" in text.lower() or "unchanged" in text
    assert "official_test_used" in text
    assert "20261201" in text or "SEED" in text
    from pipeline.l3_v2_data import N_BOOT, SEED

    assert SEED == 20261201
    assert N_BOOT == 200


def test_gate_threshold_matches_preregistration():
    y = [1] * 40 + [0] * 160
    base = [0.2] * 40 + [0.2] * 160
    better = [0.9] * 40 + [0.1] * 160
    rec = paired_delta_ci(y, base, better, metric="auprc", seed=20261201, n_boot=200)
    assert rec["delta"] is not None and rec["delta"] >= 0.01
    assert rec["passed"] is True
    rec2 = paired_delta_ci(y, better, base, metric="auprc", seed=20261201, n_boot=200)
    assert rec2["passed"] is False


def test_train_loader_excludes_frozen_test_if_present():
    from pipeline.l3_v2_data import frozen_test_accessions, load_train_rows
    from pipeline.paths import RESULTS, SLICES

    if not (SLICES / "l3" / "pairs.json").exists() or not (RESULTS / "l3_per_target.json").exists():
        return
    test = frozen_test_accessions()
    assert len(test) == 55
    rows = load_train_rows()
    accs = {str(r["accession"]) for r in rows}
    assert accs.isdisjoint(test)
    src = (Path(__file__).resolve().parents[1] / "pipeline" / "l3_v2_diagnose.py").read_text(encoding="utf-8")
    assert "rows_target.json" not in src or "split == \"test\"" not in src
    assert "load_train_rows" in src
