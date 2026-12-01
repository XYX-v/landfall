"""Run L2 then L1 (L1 pocket flags need experimental ligand labels) then attach to the demo JSON."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.attach_models import run as attach  # noqa: E402
from pipeline.train_l1 import run as train_l1  # noqa: E402
from pipeline.train_l2 import run as train_l2  # noqa: E402


def main() -> int:
    print("==== L2 ====", flush=True)
    l2 = train_l2()
    print("==== L1 ====", flush=True)
    l1 = train_l1()
    print("==== attach ====", flush=True)
    attached = attach()
    summary = {
        "l1_n_test": l1.get("n_test"),
        "l2_n_test": l2.get("n_test"),
        "attached": attached.get("attached"),
    }
    print(json.dumps(summary, ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
