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
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        index = _load(path)
        index["failed_gates"] = rows
        if checks:
            index["external_checks"] = checks
        path.write_text(json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"gates": rows, "external": checks}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
