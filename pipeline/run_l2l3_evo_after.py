"""Wait for extra-protein MSA/ESM caches, then run L2 and L3 train-fold gates. No frozen tests."""

from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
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
        msa = _status(RESULTS / "swiss_msa_all.json")
        esm = _status(RESULTS / "esm_features_all.json")
        print({"wait": True, "msa_all": msa, "esm_all": esm}, flush=True)
        if msa == "ok" and esm == "ok":
            break
        if msa in {"download_fail"} or esm in {"load_fail"}:
            print({"status": "upstream_fail", "msa": msa, "esm": esm}, flush=True)
            return 1
        time.sleep(30)
    else:
        print({"status": "timeout"}, flush=True)
        return 1
    l2 = subprocess.run([PY, str(ROOT / "pipeline" / "l2_evo_gate.py")], cwd=str(ROOT))
    l3 = subprocess.run([PY, str(ROOT / "pipeline" / "l3_evo_gate.py")], cwd=str(ROOT))
    print({"l2": l2.returncode, "l3": l3.returncode}, flush=True)
    return 0 if l2.returncode == 0 and l3.returncode == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
