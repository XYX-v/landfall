"""Map missing 250-list symbols to Swiss-Prot accessions. No structures are downloaded."""

from __future__ import annotations

import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS  # noqa: E402


def _search(ids: list[str]) -> list[dict]:
    terms = " OR ".join(f"gene_exact:{symbol}" for symbol in ids)
    query = f"({terms}) AND organism_id:9606 AND reviewed:true"
    url = "https://rest.uniprot.org/uniprotkb/search?" + urllib.parse.urlencode(
        {"query": query, "fields": "accession,gene_primary", "size": "500"}
    )
    with urllib.request.urlopen(url, timeout=60) as resp:
        body = json.loads(resp.read().decode("utf-8"))
    return list(body.get("results") or [])


def main() -> int:
    path = RESULTS / "gene_panel_250.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    missing = [g["symbol"] for g in doc["genes"] if not g.get("uniprot")]
    found: dict[str, str] = {}
    errors = []
    for start in range(0, len(missing), 20):
        batch = missing[start : start + 20]
        try:
            rows = _search(batch)
            for row in rows:
                gene_block = row.get("genes") or []
                genes = ((gene_block[0].get("geneName") or {}).get("value")) if gene_block else None
                acc = row.get("primaryAccession")
                reviewed = "reviewed" in str(row.get("entryType") or "").lower()
                if genes and acc and reviewed and genes not in found:
                    found[genes] = acc
        except Exception as exc:  # noqa: BLE001
            errors.append(f"{type(exc).__name__}: {exc}")
            break
        time.sleep(1)
    for gene in doc["genes"]:
        if not gene.get("uniprot") and gene["symbol"] in found:
            gene["uniprot"] = found[gene["symbol"]]
            gene["uniprot_source"] = "uniprot_search_reviewed"
    doc["n_with_uniprot"] = sum(1 for g in doc["genes"] if g.get("uniprot"))
    doc["idmapping_retrieved_at"] = utc_now()
    doc["idmapping_errors"] = errors
    path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"missing": len(missing), "mapped": len(found), "with_uniprot": doc["n_with_uniprot"], "errors": errors}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
