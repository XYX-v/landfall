"""Download the probed ChEMBL SQLite tarball, then run L3 feasibility."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.download_whitelist import download_chembl, probe_chembl  # noqa: E402
from pipeline.l3_feasibility import run as run_l3  # noqa: E402


def main() -> int:
    print("== ChEMBL probe ==", flush=True)
    entry = probe_chembl()
    print(json.dumps({"filename": entry.get("filename"), "status": entry.get("status"), "bytes": (entry.get("probe") or {}).get("content_length")}, indent=2), flush=True)
    if not entry.get("url"):
        print("no ChEMBL URL after probe", flush=True)
        return 2
    print("== ChEMBL download ==", flush=True)
    got = download_chembl(entry)
    print(json.dumps({"status": got.get("status"), "download_ok": (got.get("download") or {}).get("ok"), "bytes": (got.get("download") or {}).get("bytes")}, indent=2), flush=True)
    if got.get("status") != "ok":
        return 2
    print("== L3 feasibility ==", flush=True)
    l3 = run_l3()
    print(json.dumps({"status": l3.get("status"), "gate": l3.get("gate")}, indent=2), flush=True)
    return 0 if l3.get("status") == "ok" else 3


if __name__ == "__main__":
    raise SystemExit(main())
