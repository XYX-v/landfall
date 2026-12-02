import json
from pathlib import Path

import numpy as np

from landfall.ligands import classify_comp, product_positive
from landfall.pockets import RADIUS
from landfall.structure_features import cluster_sequences
from pipeline.l2_ext_data import (
    CLUSTER_K,
    CLUSTER_THRESHOLD,
    MIN_POS,
    MIN_ROWS,
    exclude_uniprot_and_clusters,
    parse_coach420_ds,
    parse_fasta,
)
from pipeline.l2_ext_score import (
    DEST_JSON,
    FROZEN_AUPRC,
    OFFICIAL_METRIC_PATHS,
    PREREGISTERED_AT,
    protein_bootstrap_ci,
)
from landfall.l2_v5_features import leak_names
from pipeline.l2_v4_data import residue_feature_cols
from pipeline.paths import RESULTS

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs" / "rule-revision-2026-12-01.md"
DATA_SRC = (ROOT / "pipeline" / "l2_ext_data.py").read_text(encoding="utf-8")
SCORE_SRC = (ROOT / "pipeline" / "l2_ext_score.py").read_text(encoding="utf-8")


def test_preregistration_before_scoring():
    text = DOCS.read_text(encoding="utf-8")
    assert "## L2 外部独立验证预登记" in text
    assert "只评分一次" in text
    assert "不得放宽" in text
    assert "0.12" in text
    assert "coach420.ds" in text
    assert "BioLiP_nr.txt.gz" in text
    assert "20261201" in text
    assert "不改变产品模型" in text
    assert PREREGISTERED_AT in text
    assert "冻结 32" in text


def test_label_rule_matches_training():
    assert RADIUS == 5.0
    assert MIN_POS == 8
    assert MIN_ROWS == 60
    assert CLUSTER_K == 4
    assert CLUSTER_THRESHOLD == 0.12
    assert classify_comp("HOH") == "ignore"
    assert classify_comp("NAG") == "sugar"
    assert classify_comp("ZN") == "metal"
    assert classify_comp("ATP") == "cofactor"
    assert product_positive("ligand") and product_positive("cofactor")
    assert not product_positive("sugar")
    assert "druglike-v1" in DATA_SRC
    assert "experimental_pockets" in DATA_SRC or "_labels_from_cif" in DATA_SRC


def test_parse_coach420_and_fasta():
    items = parse_coach420_ds("# comment\ncoach420/148lE.pdb\ncoach420/1a26A.pdb\ncoach420/148lE.pdb\n")
    assert items[0] == {"pdb_id": "148l", "chain": "E", "source_line": "coach420/148lE.pdb"}
    assert items[1]["pdb_id"] == "1a26" and items[1]["chain"] == "A"
    assert len(items) == 2
    parsed = parse_fasta(">sp|P12345|X\nACDE\nFG\n>Q9ZZZ9\nHHHH\n")
    assert parsed["P12345"] == "ACDEFG"
    assert parsed["Q9ZZZ9"] == "HHHH"


def test_cluster_exclusion_does_not_relax_threshold():
    used = {
        "P00001": {"uniprot": "P00001", "seq": "ACDEFGHIKLMNPQRSTVWYACDE"},
        "P00002": {"uniprot": "P00002", "seq": "GGGGGGGGGGGGGGGGGGGGGGGG"},
    }
    same = "ACDEFGHIKLMNPQRSTVWYACDE"
    far = "YYYYYYYYYYYYYYYYYYYYYYYY"
    cands = [
        {"uniprot": "P00001", "pdb_id": "1aaa", "source": "t"},
        {"uniprot": "CAND01", "pdb_id": "1bbb", "source": "t"},
        {"uniprot": "CAND02", "pdb_id": "1ccc", "source": "t"},
    ]
    seqs = {"P00001": same, "CAND01": same, "CAND02": far}
    rec = exclude_uniprot_and_clusters(cands, used, seqs)
    assert rec["k"] == 4 and rec["threshold"] == 0.12
    kept = {r["uniprot"] for r in rec["kept"]}
    assert "P00001" not in kept
    assert "CAND01" not in kept
    assert "CAND02" in kept
    assert rec["n_uniprot_excluded"] == 1
    assert rec["n_cluster_excluded"] >= 1
    together = cluster_sequences({"u": used["P00001"]["seq"], "c": same}, k=4, threshold=0.12)
    assert together["u"] == together["c"]


def test_protein_bootstrap_and_no_zero_fill_in_pipeline():
    y = [1, 0, 0, 1, 0, 0]
    p = [0.9, 0.1, 0.2, 0.8, 0.3, 0.1]
    g = ["A", "A", "A", "B", "B", "B"]
    rec = protein_bootstrap_ci(y, p, g, n_boot=50, seed=20261201)
    assert rec["n_proteins"] == 2
    assert rec["auprc"] is not None and rec["auroc"] is not None
    assert rec["mean_per_protein_auprc"] is not None
    assert rec["bootstrap_unit"] == "protein"
    assert "不填 0" in DOCS.read_text(encoding="utf-8") or "不填 0" in SCORE_SRC or "left as NaN" in SCORE_SRC
    assert "fill" not in SCORE_SRC.lower() or "NaN" in SCORE_SRC
    assert leak_names(residue_feature_cols()) == []
    assert "fpocket" not in " ".join(residue_feature_cols()).lower()


def test_score_once_and_does_not_touch_official_or_panloom():
    assert "already scored" in SCORE_SRC
    assert "l2_external_validation.json exists" in SCORE_SRC
    assert "PanLoom" not in SCORE_SRC and "PanLoom" not in DATA_SRC
    assert "demo-data" not in SCORE_SRC
    assert "web/" not in SCORE_SRC
    assert "metrics.json not overwritten" in SCORE_SRC or "not overwritten" in SCORE_SRC
    for path in OFFICIAL_METRIC_PATHS:
        assert path.exists()
    official = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    assert official["model_version"] == "l2-small-0.4"
    evo3 = json.loads((RESULTS / "models" / "l2-evo-0.3" / "metrics.json").read_text(encoding="utf-8"))
    assert evo3["model_version"] == "l2-evo-0.3"
    assert abs(float(evo3["test"]["auprc"]) - FROZEN_AUPRC) < 1e-12


def test_external_results_follow_preregistration():
    assert DEST_JSON.exists(), "results/l2_external_validation.json missing"
    txt = RESULTS / "l2_external_validation.txt"
    assert txt.exists()
    payload = json.loads(DEST_JSON.read_text(encoding="utf-8"))
    assert payload["preregistered_at"] == PREREGISTERED_AT
    assert payload["frozen_32_scored"] is False
    assert payload["official_test_used"] is False
    assert payload["product_model_unchanged"] is True
    assert payload["n_proteins"] >= 30 or payload.get("panel", {}).get("below_target") is True
    for key in ("l2-evo-0.3", "l2-evo-0.2", "l2-evo-0.1"):
        rec = payload["models"][key]
        assert "auprc" in rec and "auroc" in rec
        assert rec.get("bootstrap_unit") == "protein"
    assert payload["feature_leak"] == []
    assert "ESM pretraining may include homologs" in payload["note"]
    assert "fpocket" in (payload.get("external_baselines") or {})
    evo3 = json.loads((RESULTS / "models" / "l2-evo-0.3" / "metrics.json").read_text(encoding="utf-8"))
    assert abs(float(evo3["test"]["auprc"]) - FROZEN_AUPRC) < 1e-12
    text = txt.read_text(encoding="utf-8")
    assert "l2-evo-0.3" in text and "fpocket" in text
    page = ROOT / "docs" / "l2-external-validation.md"
    assert page.exists()
    page_text = page.read_text(encoding="utf-8")
    assert "0.3869" in page_text or "0.3868" in page_text
    assert "0.4484" in page_text
    assert "不得" in page_text or "未改规则" in page_text
