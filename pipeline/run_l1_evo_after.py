"""Wait for L1 Swiss-Prot MSA and ESM caches, then run the train-fold gate and maybe the frozen test."""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
CACHE = ROOT / "data" / "cache"
PY = sys.executable


def _status(path: Path) -> str | None:
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8")).get("status")
    except json.JSONDecodeError:
        return "partial"


def main() -> int:
    deadline = time.time() + 6 * 3600
    while time.time() < deadline:
        msa = _status(RESULTS / "swiss_msa.json")
        esm = _status(RESULTS / "esm_features.json")
        n_msa = len(list((CACHE / "swiss_msa").glob("*.json"))) if (CACHE / "swiss_msa").exists() else 0
        n_esm = len(list((CACHE / "esm").glob("*.json"))) if (CACHE / "esm").exists() else 0
        print({"wait": True, "msa_status": msa, "esm_status": esm, "n_msa": n_msa, "n_esm": n_esm}, flush=True)
        if msa == "ok" and esm == "ok":
            break
        if msa in {"download_fail"} or esm in {"load_fail"}:
            print({"status": "upstream_fail", "msa": msa, "esm": esm}, flush=True)
            return 1
        time.sleep(30)
    else:
        print({"status": "timeout"}, flush=True)
        return 1
    gate = subprocess.run([PY, str(ROOT / "pipeline" / "l1_evo_gate.py")], cwd=str(ROOT))
    if gate.returncode != 0:
        return gate.returncode
    doc = json.loads((RESULTS / "l1_evo_gate.json").read_text(encoding="utf-8"))
    print({"gate_status": doc.get("status"), "candidate": doc.get("candidate")}, flush=True)
    if doc.get("candidate") and doc.get("status") == "ok":
        test = subprocess.run([PY, str(ROOT / "pipeline" / "l1_evo_test.py")], cwd=str(ROOT))
        return test.returncode
    print({"status": "no_frozen_test", "reason": "train-fold gate did not select a candidate"}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
