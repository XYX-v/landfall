"""One-command train entry. Existing frozen weights are reused, not overwritten."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.paths import RESULTS  # noqa: E402
from landfall.frozen import FROZEN_L1_METRICS, FROZEN_L2_METRICS, refuse_write  # noqa: E402


def _has(task: str) -> bool:
    folder = RESULTS / "models" / task
    return (folder / "gbdt.pkl").exists() and (folder / "metrics.json").exists()


def main() -> int:
    summary = {
        "l1": "skip_existing" if _has("l1") else "would_train",
        "l2": "skip_existing" if _has("l2") else "would_train",
        "l3": "skip_existing" if _has("l3") else "would_train",
    }
    if all(v == "skip_existing" for v in summary.values()):
        print(json.dumps({"status": "ok", **summary, "note": "frozen l1-small-0.3 / l2-small-0.4 / l3-small-0.1 kept"}, ensure_ascii=False))
        return 0
    if not _has("l2"):
        if FROZEN_L2_METRICS.exists():
            refuse_write(FROZEN_L2_METRICS)
        print("==== L2 ====", flush=True)
        from pipeline.train_l2 import run as train_l2

        train_l2()
    if not _has("l1"):
        if FROZEN_L1_METRICS.exists():
            refuse_write(FROZEN_L1_METRICS)
        print("==== L1 ====", flush=True)
        from pipeline.train_l1 import run as train_l1

        train_l1()
    if not _has("l3"):
        print("==== L3 ====", flush=True)
        from pipeline.train_l3 import run as train_l3

        train_l3()
    print(json.dumps({"status": "ok", **summary}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
