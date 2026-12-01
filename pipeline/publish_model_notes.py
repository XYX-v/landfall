"""Publish curve, reproduction, and prediction-set summaries onto the demo index."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.align_partial import curves  # noqa: E402
from pipeline.paths import DEMO, RESULTS, WEB_DEMO  # noqa: E402


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    curves()
    reps = _load(RESULTS / "public_reproductions.json")["checks"]
    sets = _load(RESULTS / "l1_prediction_sets.json")
    core = _load(RESULTS / "superposition_abl1_core.json")
    summaries = []
    for row in reps:
        if row["id"] == "alphamissense_clinvar":
            text = f"local AUROC {row['auroc']:.3f} n={row['n']}; published 0.940 on a different set of {row['published']['n']}"
        elif row["id"] == "kinase_positions":
            bits = [f"{r['query']} {r.get('min_distance_A')} A" for r in row["rows"]]
            text = "; ".join(bits)
        else:
            text = (
                f"low LOEUF pathogenic fraction {row['low_loeuf']['fraction']:.3f}; "
                f"high LOEUF {row['high_loeuf']['fraction']:.3f}; n_genes {row['n_genes']}"
            )
        summaries.append({"id": row["id"], "summary": text})
    both = int(round(float(sets["fraction_both_classes"]) * int(sets["n_eval"])))
    sizes = [{"size": 2, "n": both}, {"size": 1, "n": int(sets["n_eval"]) - both}]
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        doc = _load(path)
        doc["public_reproductions"] = summaries
        doc.setdefault("l1", {})["set_sizes"] = sizes
        block = dict((doc.get("superposition") or {}).get("abl1_kinase_domain") or {})
        block["core_reading"] = core.get("reading")
        doc.setdefault("superposition", {})["abl1_kinase_domain"] = block
        path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"reproductions": len(summaries), "set_sizes": sizes, "core": core.get("reading")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
