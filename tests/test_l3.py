from pathlib import Path

from landfall.l3_chembl import (
    FEATURE_C,
    FEATURE_MUT_GEOM,
    GEOM_FEATURES,
    attach_features,
    drop_label,
    parse_mutation,
    scaffold_key,
    site_geom_features,
    smiles_hash,
)
from landfall.structure_features import disjoint_split, split_clusters
from pipeline.train_l3 import FEATURE_C as TRAIN_FEATURES


def test_parse_single_and_multi_mutation():
    one = parse_mutation("T790M")
    assert one == [{"wt": "T", "pos": 790, "mut": "M"}]
    two = parse_mutation("T790M,L858R")
    assert [s["pos"] for s in two] == [790, 858]
    assert parse_mutation("delE746") == []


def test_tenfold_label_on_pchembl():
    assert drop_label(8.0, 6.9) == 1
    assert drop_label(8.0, 7.1) == 0
    assert drop_label(7.0, 7.0) == 0


def test_smiles_hash_is_deterministic_and_fixed_dim():
    a = smiles_hash("CCO")
    b = smiles_hash("CCO")
    assert a == b
    assert len(a) == 64
    assert abs(sum(x * x for x in a) - 1.0) < 1e-6
    assert smiles_hash("CCO") != smiles_hash("CCN")


def test_l3_geom_pipeline_refuses_test_split_name():
    text = (Path(__file__).resolve().parents[1] / "pipeline" / "run_l3_geom_train.py").read_text(encoding="utf-8")
    assert "rows_target.json" in text
    assert "test_accessions_used" in text
    assert "l3-small-0.2" in text


def test_l3_features_have_no_activity_or_external_tools():
    banned = {
        "y",
        "wt_pchembl",
        "mutant_pchembl",
        "delta_pchembl",
        "pchembl_value",
        "am_pathogenicity",
        "p2rank",
        "fpocket",
    }
    assert banned.isdisjoint(FEATURE_C)
    assert TRAIN_FEATURES == FEATURE_C
    row = {
        "mutation": "V600E",
        "canonical_smiles": "CC(=O)O",
        "alogp": 0.1,
        "mw_freebase": 60.0,
    }
    feats = attach_features(row, "M" * 600)
    assert feats["n_subs_int"] == 1
    assert feats["first_wt"] == "V"
    assert "wt_pchembl" not in feats
    assert "fp_0" in feats


def test_geom_features_are_ligand_free_and_fill_missing():
    banned = {
        "y",
        "wt_pchembl",
        "mutant_pchembl",
        "p2rank",
        "fpocket",
        "am_pathogenicity",
    }
    assert banned.isdisjoint(GEOM_FEATURES)
    assert banned.isdisjoint(FEATURE_MUT_GEOM)
    assert "fp_0" not in FEATURE_MUT_GEOM
    miss = site_geom_features(None, "V")
    assert miss["geom_missing"] == 1.0
    hit = site_geom_features({"aa": "V", "plddt": 90.0, "burial": 0.4, "ligsite": 2.0, "pocketness": 1.0}, "V")
    assert hit["geom_missing"] == 0.0
    assert hit["af_aa_mismatch"] == 0.0
    assert hit["plddt"] == 90.0
    bad = site_geom_features({"aa": "A", "plddt": 40.0}, "V")
    assert bad["af_aa_mismatch"] == 1.0


def test_attach_l3_keeps_gbdt_off_for_braf_holdout():
    from pipeline.attach_l3 import GENE_MUTS, TRAIN_ONLY_GBDT

    assert GENE_MUTS["BRAF"][0] == "P15056"
    assert TRAIN_ONLY_GBDT is True
    assert "T790M" in GENE_MUTS["EGFR"][1]


def test_target_split_keeps_accessions_together():
    mapping = {"P1": "P1", "P2": "P2", "P3": "P3", "P4": "P4"}
    split_of = split_clusters(mapping, test_fraction=0.3, seed=1)
    rows = [{"uniprot": k, "split": split_of[k]} for k in mapping]
    assert disjoint_split(rows)
    assert scaffold_key("AAAAAAAAAAAAAA-BBBBBBBBBB") == "AAAAAAAAAAAAAA"
