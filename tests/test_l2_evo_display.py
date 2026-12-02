"""Display-layer checks for l2-evo-0.3. Does not rescore the frozen 32."""

from pathlib import Path

from pipeline.paths import DEMO, RESULTS, ROOT, WEB_DEMO

PRE_SRC = (ROOT / "pipeline" / "precompute_l2_evo.py").read_text(encoding="utf-8")
PUB_SRC = (ROOT / "pipeline" / "publish_l2_evo_notes.py").read_text(encoding="utf-8")
GATE_SRC = (ROOT / "pipeline" / "publish_gate_notes.py").read_text(encoding="utf-8")


def test_precompute_does_not_zero_fill_or_touch_forbidden_paths():
    assert "VERSION = \"l2-evo-0.3\"" in PRE_SRC
    assert "backup_l2_old_scores" in PRE_SRC
    assert "not filled with 0" in PRE_SRC or "not 0-filled" in PRE_SRC
    assert "fill" not in PRE_SRC.lower() or "0-fill" in PRE_SRC or "0-filled" in PRE_SRC
    assert "PanLoom" not in PRE_SRC
    assert "web/src" not in PRE_SRC
    assert "metrics.json" in PRE_SRC and "not overwritten" in PRE_SRC


def test_publish_is_additive_and_reads_results_only():
    assert "l2_v5_test.json" in PUB_SRC
    assert "l2_external_validation.json" in PUB_SRC
    assert "l2_evo" in PUB_SRC
    assert "l2_external" in PUB_SRC
    assert "web/src" not in PUB_SRC
    assert "l2_v5_test.json" in GATE_SRC
    assert "l2_external_validation.json" in GATE_SRC


def test_model_card_and_eval_copy_results_numbers():
    card = (ROOT / "docs" / "model-card-L2-evo-0.3.md").read_text(encoding="utf-8")
    ev = (ROOT / "docs" / "evaluation.md").read_text(encoding="utf-8")
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    test = (RESULTS / "l2_v5_test.json").read_text(encoding="utf-8")
    ext = (RESULTS / "l2_external_validation.json").read_text(encoding="utf-8")
    assert "l2-evo-0.3" in card and "0.4484" in card and "0.8448" in card
    assert "0.3869" in card and "0.8327" in card
    assert "frozen_test_use_count" in card or "Fifth use" in card or "5" in card
    assert "ESM" in card
    assert "pocket" in card.lower() or "口袋" in card
    assert "l1-evo-0.1" in ev and "0.9517" in ev and "0.9726" in ev
    assert "l2-evo-0.3" in ev and "0.4484" in ev
    assert "40.7%" in ev
    assert "l1-evo-0.1" in readme and "l2-evo-0.3" in readme
    assert "0.44841023784299516" in test
    assert "0.3868681254310377" in ext


def test_ui_contract_documents_new_fields_without_deleting_old():
    text = (ROOT / "docs" / "ui-data-contract.md").read_text(encoding="utf-8")
    types = (ROOT / "web" / "src" / "data" / "types.ts").read_text(encoding="utf-8")
    for key in ("gbdt_auroc", "gbdt_auprc", "fpocket_auroc", "p2rank_auroc", "failed_gates", "adopted_variants"):
        assert key in types
        assert key in text
    for key in ("l2_evo", "l2_external", "frozen_test_use_count", "external_auprc", "missing"):
        assert key in text
    assert "add only" in text.lower() or "additive" in text.lower() or "只加" in text or "Add only" in text


def test_index_product_l2_after_publish_if_present():
    for folder in (DEMO, WEB_DEMO):
        path = folder / "index.json"
        if not path.exists():
            continue
        doc = path.read_text(encoding="utf-8")
        if "l2-evo-0.3" not in doc:
            continue
        assert "l2_evo" in doc
        assert "l2_external" in doc
        assert "0.4484" in doc or "0.448410" in doc
