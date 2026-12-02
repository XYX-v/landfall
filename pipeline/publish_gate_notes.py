"""Copy failed-gate summaries onto both demo index files. Does not change AUROC fields."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.paths import DEMO, RESULTS, WEB_DEMO  # noqa: E402


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _delta(doc: dict, key: str) -> str:
    val = doc.get(key)
    if val is None and isinstance(doc.get("paired_delta"), dict):
        val = doc["paired_delta"].get("delta")
    if val is None:
        return "n/a"
    return f"{float(val):+.4f}"


def main() -> int:
    l1c = _load(RESULTS / "l1_column_gate.json")
    l2w = _load(RESULTS / "l2_within_protein_train.json")
    l3v = _load(RESULTS / "l3_volume_burial_train.json")
    rows = [
        {
            "task": "L1",
            "status": l1c.get("status"),
            "summary": f"column mut_logratio train OOF AUROC {_delta(l1c, 'delta_auroc')} vs +0.02; kept l1-small-0.3",
        },
        {
            "task": "L2",
            "status": l2w.get("status"),
            "summary": f"within-protein rank train OOF AUPRC {_delta(l2w, 'delta_auprc')} vs +0.03; kept l2-small-0.4; localization not reopened",
        },
        {
            "task": "L3",
            "status": l3v.get("status"),
            "summary": f"volume x cleft train OOF AUPRC {_delta(l3v, 'delta_auprc')} vs +0.03; volume rule stays",
        },
    ]
    extra = RESULTS / "l1_full_nw_gate.json"
    if extra.exists():
        doc = _load(extra)
        test = {}
        tpath = RESULTS / "l1_full_nw_test.json"
        if tpath.exists():
            test = (_load(tpath).get("test") or {})
        rows.append(
            {
                "task": "L1-nw",
                "status": doc.get("status"),
                "summary": (
                    f"train OOF AUROC {_delta(doc, 'delta')}; "
                    f"frozen test 2nd use AUROC {test.get('auroc'):.3f} n={test.get('n')} not adopted; kept l1-small-0.3"
                    if test.get("auroc") is not None
                    else f"banded NW columns {doc.get('n_with_logratio')} rows; delta {_delta(doc, 'delta')}"
                ),
            }
        )
    expand = RESULTS / "l1_expand_train_gate.json"
    if expand.exists():
        doc = _load(expand)
        rows.append(
            {
                "task": "L1-extra",
                "status": doc.get("status"),
                "summary": f"{doc.get('n_usable')} extra genes, {doc.get('n_extra_rows')} rows, train OOF AUROC {_delta(doc, 'delta')}; frozen test unused",
            }
        )
    l3r = RESULTS / "l3_delta_regression_train.json"
    if l3r.exists():
        doc = _load(l3r)
        rows.append(
            {
                "task": "L3-reg",
                "status": doc.get("status"),
                "summary": f"IC50 potency-loss regression vs volume AUPRC {_delta(doc, 'delta')}; volume rule stays",
            }
        )
    checks = []
    star1 = RESULTS / "l1_star1_external.json"
    if star1.exists():
        doc = _load(star1)
        gbdt = doc.get("gbdt") or {}
        am = doc.get("alphamissense") or {}
        checks.append(
            {
                "id": "l1_star1",
                "summary": (
                    f"ClinVar 1-star on frozen test-cluster genes n={doc.get('n_scored')} "
                    f"GBDT AUROC {gbdt.get('auroc'):.3f} AM {am.get('auroc'):.3f}; not the official test"
                ),
            }
        )
    evo_star1 = RESULTS / "l1_evo_star1_external.json"
    if evo_star1.exists():
        doc = _load(evo_star1)
        gbdt = doc.get("gbdt") or {}
        am = doc.get("alphamissense") or {}
        auroc = gbdt.get("auroc")
        am_auroc = am.get("auroc")
        checks.append(
            {
                "id": "l1_evo_star1",
                "summary": (
                    f"ClinVar 1-star on frozen test-cluster genes n={doc.get('n_scored')} "
                    f"l1-evo-0.1 AUROC {auroc:.3f} AUPRC {gbdt.get('auprc'):.3f} AM {am_auroc:.3f}; "
                    f"noisier labels; not the official test"
                    if auroc is not None and am_auroc is not None
                    else f"ClinVar 1-star l1-evo-0.1 n={doc.get('n_scored')}; noisier labels; not the official test"
                ),
            }
        )
    adopted = []
    evo_test = RESULTS / "l1_evo_test.json"
    evo_gate = RESULTS / "l1_evo_gate.json"
    if evo_test.exists():
        doc = _load(evo_test)
        gate = _load(evo_gate) if evo_gate.exists() else {}
        test = doc.get("test") or {}
        combo = ((gate.get("combo") or {}).get("metrics") or {})
        adopted.append(
            {
                "task": "L1-evo",
                "status": "ok" if doc.get("adopted") else "not_adopted",
                "model_version": doc.get("model_version"),
                "summary": (
                    f"train-fold MSA+ESM OOF AUROC {combo.get('auroc'):.3f}; "
                    f"frozen test 3rd use AUROC {test.get('auroc'):.3f} AUPRC {test.get('auprc'):.3f} "
                    f"n={test.get('n')}; demo scores use {doc.get('model_version')}; "
                    f"does not overwrite l1-small-0.3"
                    if test.get("auroc") is not None
                    else f"l1-evo candidate {doc.get('candidate')}; frozen test unused in this payload"
                ),
            }
        )
    l2_v5 = RESULTS / "l2_v5_test.json"
    l2_evo = RESULTS / "l2_evo_test.json"
    if l2_v5.exists():
        doc = _load(l2_v5)
        test = doc.get("test") or {}
        auroc = test.get("auroc")
        auprc = test.get("auprc")
        ext_m = {}
        ext_path = RESULTS / "l2_external_validation.json"
        if ext_path.exists():
            ext_m = ((_load(ext_path).get("models") or {}).get(doc.get("model_version") or "l2-evo-0.3") or {})
        count = doc.get("frozen_test_use_count")
        ext_auprc = ext_m.get("auprc")
        ext_auroc = ext_m.get("auroc")
        adopted.append(
            {
                "task": "L2-evo",
                "status": "ok" if doc.get("adopted") else doc.get("status") or "ok",
                "model_version": doc.get("model_version"),
                "summary": (
                    f"frozen test {count}th use AUPRC {auprc:.4f} AUROC {auroc:.4f} n={test.get('n')}; "
                    f"external {ext_m.get('n_proteins')} prot AUPRC {ext_auprc:.4f} AUROC {ext_auroc:.4f}; "
                    f"demo scores use {doc.get('model_version')}; does not overwrite l2-small-0.4"
                    if auroc is not None and auprc is not None and ext_auprc is not None and ext_auroc is not None
                    else (
                        f"frozen test AUPRC {auprc:.4f} AUROC {auroc:.4f} n={test.get('n')}; model {doc.get('model_version')}"
                        if auroc is not None and auprc is not None
                        else f"l2-evo {doc.get('model_version') or 'present'}"
                    )
                ),
            }
        )
    elif l2_evo.exists():
        doc = _load(l2_evo)
        test = doc.get("test") or {}
        auroc = test.get("auroc")
        adopted.append(
            {
                "task": "L2-evo",
                "status": "ok" if doc.get("adopted") else doc.get("status") or "ok",
                "model_version": doc.get("model_version"),
                "summary": (
                    f"frozen test AUROC {auroc:.3f} n={test.get('n')}; model {doc.get('model_version')}"
                    if auroc is not None
                    else f"l2-evo {doc.get('model_version') or 'present'}"
                ),
            }
        )
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        index = _load(path)
        index["failed_gates"] = rows
        if checks:
            index["external_checks"] = checks
        if adopted:
            index["adopted_variants"] = adopted
        path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"gates": rows, "external": checks, "adopted": adopted}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
