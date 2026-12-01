"""Download AlphaMissense files listed in sources.json. Default is hg38; --aa is substitutions."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.download_whitelist import first_ok, sources  # noqa: E402
from pipeline.manifest import upsert  # noqa: E402
from pipeline.net import download_file  # noqa: E402
from pipeline.paths import RAW, ensure_dirs  # noqa: E402


def main() -> int:
    ensure_dirs()
    key = "alphamissense_aa_substitutions" if "--aa" in sys.argv else "alphamissense_hg38"
    cfg = sources()[key]
    probed = first_ok(cfg["urls"])
    if not probed.get("ok"):
        upsert({"id": key, "status": "unverified", "probe": probed})
        print(json.dumps({"ok": False, "probe": probed}, ensure_ascii=False), flush=True)
        return 2
    dest = RAW / Path(str(cfg["urls"][0]).split("/")[-1].split("?")[0])
    expected = cfg.get("bytes") or probed.get("content_length")
    got: dict = {}
    for attempt in range(6):
        got = download_file(
            probed["url"],
            dest,
            timeout=3600,
            expected_size=expected,
            expected_md5=cfg.get("md5"),
        )
        if got.get("ok") or got.get("error") not in {"incomplete_download"}:
            break
        print(f"  incomplete {got.get('bytes')}/{expected}, resume {attempt + 1}/5", flush=True)
    entry = {
        "id": key,
        "status": "ok" if got.get("ok") else "failed",
        "probe": {k: probed[k] for k in probed if k != "tried"},
        "download": got,
        "license_repo": cfg.get("license_repo"),
    }
    upsert(entry)
    print(json.dumps({"ok": got.get("ok"), "bytes": got.get("bytes"), "md5": got.get("md5"), "path": got.get("path")}, ensure_ascii=False), flush=True)
    return 0 if got.get("ok") else 1


if __name__ == "__main__":
    raise SystemExit(main())
