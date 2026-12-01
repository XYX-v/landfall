"""Append Swiss-Prot / ESM-2 / MMseqs provenance entries. Does not edit existing ids."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.build_swiss_msa import SPROT_URL, SPROT_MD5_URL  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import MANIFEST, RESULTS  # noqa: E402

ESM_ID = "facebook/esm2_t33_650M_UR50D"
ESM_SNAP_ROOT = Path(r"C:\Users\XYX-v.v\.cache\huggingface\hub\models--facebook--esm2_t33_650M_UR50D\snapshots")


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def _digest() -> str | None:
    try:
        proc = subprocess.run(
            ["docker", "inspect", "soedinglab/mmseqs2", "--format", "{{index .RepoDigests 0}}"],
            capture_output=True,
            text=True,
            timeout=60,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if proc.returncode != 0:
        return None
    return (proc.stdout or "").strip() or None


def main() -> int:
    doc = _load(MANIFEST)
    ids = {e.get("id") for e in doc.get("entries") or []}
    added = []
    sprot = _load(RESULTS / "swissprot_download.json") if (RESULTS / "swissprot_download.json").exists() else {}
    if "uniprot_sprot" not in ids:
        entry = {
            "id": "uniprot_sprot",
            "status": "ok" if sprot.get("ok") else "partial",
            "url": SPROT_URL,
            "md5_url": SPROT_MD5_URL,
            "download": {
                "url": sprot.get("url") or SPROT_URL,
                "path": sprot.get("path"),
                "ok": sprot.get("ok"),
                "status": sprot.get("status"),
                "bytes": sprot.get("bytes"),
                "sha256": sprot.get("sha256"),
                "md5": sprot.get("md5"),
                "md5_verified_against_provider": None,
                "md5_note": "official uniprot_sprot.fasta.gz.md5 returned HTTP 404; checksum not verified against provider",
                "retrieved_at": sprot.get("retrieved_at"),
                "reused": sprot.get("reused"),
                "content_length": sprot.get("content_length"),
            },
        }
        doc["entries"].append(entry)
        added.append("uniprot_sprot")
    if "esm2_t33_650M_UR50D" not in ids:
        snaps = sorted([p.name for p in ESM_SNAP_ROOT.iterdir() if p.is_dir()]) if ESM_SNAP_ROOT.exists() else []
        snap = snaps[0] if snaps else None
        entry = {
            "id": "esm2_t33_650M_UR50D",
            "status": "ok" if snap else "missing",
            "model_id": ESM_ID,
            "hub": f"https://huggingface.co/{ESM_ID}",
            "snapshot_dir": snap,
            "snapshot_path": str(ESM_SNAP_ROOT / snap) if snap else str(ESM_SNAP_ROOT),
            "n_snapshots": len(snaps),
        }
        doc["entries"].append(entry)
        added.append("esm2_t33_650M_UR50D")
    if "mmseqs2_docker" not in ids:
        digest = _digest()
        entry = {
            "id": "mmseqs2_docker",
            "status": "ok" if digest else "missing",
            "image": "soedinglab/mmseqs2",
            "entry_point": "/usr/local/bin/mmseqs",
            "digest": digest,
        }
        doc["entries"].append(entry)
        added.append("mmseqs2_docker")
    doc["updated_at"] = utc_now()
    MANIFEST.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"added": added, "n_entries": len(doc["entries"])}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
