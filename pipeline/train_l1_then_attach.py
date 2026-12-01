from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.attach_models import run as attach  # noqa: E402
from pipeline.train_l1 import run as train_l1  # noqa: E402


def main() -> int:
    print("==== L1 ====", flush=True)
    l1 = train_l1()
    print("==== attach ====", flush=True)
    attached = attach()
    print(json.dumps({"l1_n_test": l1.get("n_test"), "attached": attached.get("attached")}, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
