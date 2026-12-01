from __future__ import annotations

import json
from datetime import datetime, timezone
from typing import Any

from pipeline.paths import MANIFEST


def load() -> dict[str, Any]:
    if not MANIFEST.exists():
        return {"status": "empty", "milestone": "M1", "entries": []}
    text = MANIFEST.read_text(encoding="utf-8")
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        obj, _end = json.JSONDecoder().raw_decode(text)
        if isinstance(obj, dict):
            return obj
        return {"status": "empty", "milestone": "M1", "entries": []}


def save(doc: dict[str, Any]) -> None:
    doc["updated_at"] = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    MANIFEST.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def upsert(entry: dict[str, Any]) -> dict[str, Any]:
    doc = load()
    entries = [e for e in doc.get("entries", []) if e.get("id") != entry.get("id")]
    entries.append(entry)
    doc["entries"] = entries
    statuses = {e.get("status") for e in entries}
    if not entries:
        doc["status"] = "empty"
    elif "unverified" in statuses or "failed" in statuses:
        doc["status"] = "partial"
    else:
        doc["status"] = "ok"
    doc["milestone"] = "M1"
    save(doc)
    return doc
