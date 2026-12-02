"""Patch demo index files with l2-evo-0.3 frozen-test metrics and external validation.

Does not change AUROC by recomputing. Numbers only from results/. JSON fields are additive.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.paths import DEMO, RESULTS, WEB_DEMO  # noqa: E402

VERSION = "l2-evo-0.3"


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _round4(val):
    if val is None:
        return None
    return float(val)


def main() -> int:
    test = _load(RESULTS / "l2_v5_test.json")
    gate = _load(RESULTS / "l2_v5_gate.json") if (RESULTS / "l2_v5_gate.json").exists() else {}
    ext = _load(RESULTS / "l2_external_validation.json") if (RESULTS / "l2_external_validation.json").exists() else {}
    pocket = _load(RESULTS / "l2_pocket_summary.json") if (RESULTS / "l2_pocket_summary.json").exists() else {}
    b0 = _load(RESULTS / "l2_b0_conservation.json") if (RESULTS / "l2_b0_conservation.json").exists() else {}
    metal = _load(RESULTS / "l2_metal_stratum.json") if (RESULTS / "l2_metal_stratum.json").exists() else {}
    point = test.get("test") or {}
    ci = test.get("test_ci") or {}
    cmp_ext = ((test.get("comparison") or {}).get("external_baselines") or {})
    fp = cmp_ext.get("fpocket") or {}
    pr = cmp_ext.get("p2rank") or {}
    ext_m = (ext.get("models") or {}).get(VERSION) or {}
    ext_tools = ext.get("external_baselines") or {}
    cand = None
    for rec in gate.get("candidates") or []:
        if rec.get("id") == (test.get("candidate_id") or gate.get("best_id")):
            cand = rec
            break
    train_auprc = (cand or {}).get("metrics", {}).get("auprc") if cand else None
    l2_block_extra = {
        "model_version": VERSION,
        "n_test": point.get("n") or test.get("n_test"),
        "gbdt_auroc": point.get("auroc"),
        "gbdt_auprc": point.get("auprc"),
        "n_test_genes": test.get("n_test_proteins"),
        "fpocket_auroc": fp.get("auroc"),
        "fpocket_auprc": fp.get("auprc"),
        "p2rank_auroc": pr.get("auroc"),
        "p2rank_auprc": pr.get("auprc"),
        "frozen_test_use_count": test.get("frozen_test_use_count"),
        "gbdt_auroc_ci": ci.get("auroc_ci"),
        "gbdt_auprc_ci": ci.get("auprc_ci"),
        "external_auroc": ext_m.get("auroc"),
        "external_auprc": ext_m.get("auprc"),
        "external_n_proteins": ext_m.get("n_proteins") or ext.get("n_proteins"),
        "external_n": ext_m.get("n") or ext.get("n_residues"),
        "pocket_center_hit": ((test.get("tests") or {}).get("pocket_center_hit")),
        "parent_model": "l2-small-0.4",
        "note": "Product L2 is l2-evo-0.3. Official results/models/l2/metrics.json was not overwritten. fpocket/P2Rank are external baselines, not Landfall predicted pockets. Pocket center hit remains l2-small-0.4 0/32.",
    }
    loc = pocket.get("landfall_pocket_on_frozen_test") or {}
    if loc.get("mean_residue_recall_topn") is not None:
        l2_block_extra["mean_pocket_recall"] = loc.get("mean_residue_recall_topn")
    b0_m = b0.get("metrics") or {}
    if b0_m.get("auroc") is not None:
        l2_block_extra["b0_conservation_auroc"] = b0_m.get("auroc")
        l2_block_extra["b0_conservation_auprc"] = b0_m.get("auprc")
    if metal.get("n_metal_residues") is not None:
        l2_block_extra["metal_n_residues"] = metal.get("n_metal_residues")
        l2_block_extra["metal_n_genes"] = metal.get("n_genes_with_metal_contacts")
    l2_evo = {
        "model_version": VERSION,
        "n": point.get("n"),
        "n_pos": point.get("n_pos"),
        "n_neg": point.get("n_neg"),
        "source": "results/l2_v5_test.json",
        "official_test_used": True,
        "frozen_test_use_count": test.get("frozen_test_use_count"),
        "auroc": point.get("auroc"),
        "auprc": point.get("auprc"),
        "auroc_ci": ci.get("auroc_ci"),
        "auprc_ci": ci.get("auprc_ci"),
        "train_fold_auprc": train_auprc,
        "train_fold_id": test.get("candidate_id") or gate.get("best_id"),
        "roc": [],
        "pr": [],
        "status": "ok" if test.get("adopted") else "not_adopted",
        "note": "Residue ROC/PR point arrays were not stored with the frozen-test payload. Models page should use auroc/auprc. Frozen 32 use count is 5; do not treat a redraw as a new test.",
    }
    ext_p2 = ext_tools.get("p2rank") or {}
    l2_external = {
        "model_version": VERSION,
        "source": ext.get("source") or "coach420+biolip_nr",
        "official_test_used": False,
        "frozen_32_scored": bool(ext.get("frozen_32_scored")),
        "n_proteins": ext.get("n_proteins"),
        "n": ext.get("n_residues") or ext_m.get("n"),
        "n_pos": ext.get("n_pos") or ext_m.get("n_pos"),
        "auroc": ext_m.get("auroc"),
        "auprc": ext_m.get("auprc"),
        "auroc_ci": ext_m.get("auroc_ci"),
        "auprc_ci": ext_m.get("auprc_ci"),
        "mean_per_protein_auprc": ext_m.get("mean_per_protein_auprc"),
        "p2rank_auroc": ext_p2.get("auroc"),
        "p2rank_auprc": ext_p2.get("auprc"),
        "fpocket_auroc": (ext_tools.get("fpocket") or {}).get("auroc") if isinstance(ext_tools.get("fpocket"), dict) else None,
        "fpocket_auprc": (ext_tools.get("fpocket") or {}).get("auprc") if isinstance(ext_tools.get("fpocket"), dict) else None,
        "fpocket_unavailable": ext_tools.get("fpocket") is None,
        "delta_vs_frozen32_auprc": (ext.get("delta_vs_frozen32") or {}).get("auprc"),
        "note": ext.get("note")
        or "Independent COACH420+BioLiP panel. Not a sixth frozen-32 scoring. fpocket/P2Rank are external baselines.",
    }
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        doc = _load(path)
        l2 = dict(doc.get("l2") or {})
        gnn_auroc = l2.get("gnn_auroc")
        gnn_auprc = l2.get("gnn_auprc")
        mean_recall = l2.get("mean_pocket_recall")
        b0_auroc = l2.get("b0_conservation_auroc")
        b0_auprc = l2.get("b0_conservation_auprc")
        metal_r = l2.get("metal_n_residues")
        metal_g = l2.get("metal_n_genes")
        l2.update(l2_block_extra)
        if gnn_auroc is not None:
            l2["gnn_auroc"] = gnn_auroc
        if gnn_auprc is not None:
            l2["gnn_auprc"] = gnn_auprc
        if l2.get("mean_pocket_recall") is None:
            l2["mean_pocket_recall"] = mean_recall
        if l2.get("b0_conservation_auroc") is None:
            l2["b0_conservation_auroc"] = b0_auroc
        if l2.get("b0_conservation_auprc") is None:
            l2["b0_conservation_auprc"] = b0_auprc
        if l2.get("metal_n_residues") is None:
            l2["metal_n_residues"] = metal_r
        if l2.get("metal_n_genes") is None:
            l2["metal_n_genes"] = metal_g
        doc["l2"] = l2
        doc["l2_evo"] = l2_evo
        doc["l2_external"] = l2_external
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "l2": {
                    "model_version": VERSION,
                    "gbdt_auprc": _round4(point.get("auprc")),
                    "gbdt_auroc": _round4(point.get("auroc")),
                },
                "l2_evo": {k: l2_evo[k] for k in l2_evo if k not in {"roc", "pr"}},
                "l2_external": {k: l2_external[k] for k in ("n_proteins", "auprc", "auroc", "source")},
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
