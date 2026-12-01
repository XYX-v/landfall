"""Named sub-regions of the ABL1 kinase domain. The 17.264 Å domain RMSD is kept."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.align_partial import _load, _rmsd  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS  # noqa: E402

DOMAIN = set(range(242, 494))


def main() -> int:
    payload = _load(ROOT / "data" / "cache" / "uniprot" / "P00519.json").get("payload") or {}
    rows = []
    for feat in payload.get("features") or []:
        begin = ((feat.get("location") or {}).get("start") or {}).get("value")
        end = ((feat.get("location") or {}).get("end") or {}).get("value")
        if not begin or not end:
            continue
        span = set(range(int(begin), int(end) + 1))
        if not span or not span <= DOMAIN or len(span) < 8:
            continue
        rec = _rmsd("P00519", "5mo4", "2fo0", span)
        rec["type"] = feat.get("type")
        rec["description"] = feat.get("description")
        rec["begin"] = int(begin)
        rec["end"] = int(end)
        rows.append(rec)
    aligned = [r for r in rows if r.get("rmsd_ca") is not None and r["rmsd_ca"] <= 8 and r.get("n_pairs", 0) >= 40]
    local = [r for r in rows if r.get("rmsd_ca") is not None and r["rmsd_ca"] <= 8 and 8 <= r.get("n_pairs", 0) < 40]
    if aligned:
        reading = "core segment aligns"
    elif local:
        reading = "局部螺旋可以叠上，整段激酶域未对齐"
    else:
        reading = "未对齐"
    out = {
        "retrieved_at": utc_now(),
        "full_length_rmsd_ca": 21.168184499135148,
        "kinase_domain_rmsd_ca": 17.264440692027115,
        "kinase_domain_range": [242, 493],
        "subregions": rows,
        "reading": reading,
        "note": "Full-length and kinase-domain RMSD values are unchanged. A sub-region is reported only when it is a UniProt feature inside 242-493.",
    }
    (RESULTS / "superposition_abl1_core.json").write_text(json.dumps(out, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n": len(rows), "aligned": len(aligned), "reading": out["reading"]}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
