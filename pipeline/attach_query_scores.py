"""Put a precomputed GBDT probability on a gene evidence row.

The original BRAF, EGFR, and KRAS demo sites keep their existing evidence row.
Other genes get a row only when they do not already have one.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline.paths import DEMO, WEB_DEMO  # noqa: E402

PRIMARY = {"BRAF": (600, "E"), "EGFR": (858, "R"), "KRAS": (12, "C")}


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def main() -> int:
    queries = _load(DEMO / "queries.json").get("queries") or []
    by_gene: dict[str, dict] = {}
    for doc in queries:
        if doc.get("status") != "resolved":
            continue
        parsed = doc.get("parsed") or {}
        symbol = parsed.get("gene")
        if not symbol or parsed.get("aa_pos") is None or not parsed.get("aa_alt"):
            continue
        pos, alt = int(parsed["aa_pos"]), str(parsed["aa_alt"])
        wanted = PRIMARY.get(symbol)
        if wanted and (pos, alt) != wanted:
            continue
        if symbol not in by_gene:
            by_gene[symbol] = parsed
    updated = []
    for symbol, parsed in by_gene.items():
        score_path = DEMO / "scores" / f"l1_{symbol}.json"
        if not score_path.exists():
            continue
        pos, alt = int(parsed["aa_pos"]), str(parsed["aa_alt"])
        ref = str(parsed.get("aa_ref") or "")
        hit = next(
            (
                c
                for c in _load(score_path).get("cells") or []
                if int(c.get("pos") or 0) == pos and c.get("alt") == alt
            ),
            None,
        )
        if not hit:
            continue
        for folder in (DEMO, WEB_DEMO):
            path = folder / "genes" / f"{symbol}.json"
            if not path.exists():
                continue
            gene = _load(path)
            l1 = gene.setdefault("models", {}).setdefault("l1", {})
            at = dict(l1.get("at_query") or {})
            if int(at.get("protein_pos") or 0) == pos and at.get("p_gnn") is not None:
                continue
            if int(at.get("protein_pos") or 0) == pos and at.get("p_gbdt") is not None and symbol not in PRIMARY:
                continue
            keep = {k: v for k, v in at.items() if k not in {"protein_pos", "aa_ref", "aa_alt", "p_gbdt"}}
            at = {
                **keep,
                "protein_pos": pos,
                "aa_ref": ref,
                "aa_alt": alt,
                "p_gbdt": hit["p_gbdt"],
                "origin": at.get("origin") or "unlabelled",
                "interval_note": at.get("interval_note") or "区间未校准",
            }
            l1["at_query"] = at
            l1.setdefault("model_version", "l1-small-0.3")
            path.write_text(json.dumps(gene, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        updated.append(f"{symbol} {ref}{pos}{alt}")
    print(json.dumps({"updated": updated}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
