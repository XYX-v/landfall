"""Fetch gnomAD v4 frequencies for demo SNVs via GraphQL. No genome VCF."""

from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.gnomad import from_graphql_constraint, from_graphql_variant, variant_id  # noqa: E402
from pipeline.manifest import upsert  # noqa: E402
from pipeline.net import post_json, probe, utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402

URL = "https://gnomad.broadinstitute.org/api"
DATASET = "gnomad_r4"

VARIANT_Q = """
query V($id: String!) {
  variant(variantId: $id, dataset: gnomad_r4) {
    variant_id
    exome { ac an filters populations { id ac an } }
    genome { ac an filters populations { id ac an } }
  }
}
"""
GENE_Q = """
query G($symbol: String!) {
  gene(gene_symbol: $symbol, reference_genome: GRCh38) {
    gene_id
    symbol
    gnomad_constraint {
      exp_lof
      obs_lof
      oe_lof
      oe_lof_lower
      oe_lof_upper
      lof_z
      mis_z
      pLI
    }
  }
}
"""


def _site_from_query(doc: dict[str, Any]) -> dict[str, Any] | None:
    active = doc.get("active_transcript_id")
    for row in doc.get("consequences") or []:
        if row.get("transcript_id") == active and row.get("in_cds") and row.get("pos"):
            return row
    for row in doc.get("consequences") or []:
        if row.get("in_cds") and row.get("pos"):
            return row
    return None


def fetch_variant(vid: str) -> tuple[dict[str, Any], dict[str, Any]]:
    payload, meta = post_json(URL, {"query": VARIANT_Q, "variables": {"id": vid}}, timeout=45)
    return from_graphql_variant(payload, variant_id_query=vid, dataset=DATASET), meta


def fetch_constraint(symbol: str) -> tuple[dict[str, Any], dict[str, Any]]:
    payload, meta = post_json(URL, {"query": GENE_Q, "variables": {"symbol": symbol}}, timeout=45)
    return from_graphql_constraint(payload, symbol), meta


def main() -> int:
    ensure_dirs()
    probed = probe(URL, timeout=30)
    upsert({"id": "gnomad_graphql", "status": "ok" if probed.get("ok") else "unverified", "url": URL, "probe": probed, "dataset": DATASET})
    queries_path = DEMO / "queries.json"
    queries_doc = json.loads(queries_path.read_text(encoding="utf-8"))
    genes_cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    summary: dict[str, Any] = {"retrieved_at": utc_now(), "dataset": DATASET, "url": URL, "queries": [], "genes": []}
    cache = CACHE / "gnomad"
    cache.mkdir(parents=True, exist_ok=True)

    for q in queries_doc.get("queries") or []:
        site = _site_from_query(q)
        if not site:
            q["gnomad_at_site"] = {"found": False, "error": "no genomic SNV on active transcript"}
            continue
        vid = variant_id(str(site["chrom"]), int(site["pos"]), str(site["ref"]), str(site["alt"]))
        doc, meta = fetch_variant(vid)
        doc["query"] = q.get("query")
        doc["meta"] = {"status": meta.get("status"), "retrieved_at": meta.get("retrieved_at")}
        (cache / f"{vid}.json").write_text(json.dumps({"payload": doc, "meta": meta}, indent=2) + "\n", encoding="utf-8")
        q["gnomad_at_site"] = doc
        summary["queries"].append(
            {
                "query": q.get("query"),
                "variant_id": vid,
                "found": doc.get("found"),
                "chosen": doc.get("chosen"),
                "ac": (doc.get(doc.get("chosen")) or {}).get("ac") if doc.get("chosen") else None,
                "an": (doc.get(doc.get("chosen")) or {}).get("an") if doc.get("chosen") else None,
                "af": (doc.get(doc.get("chosen")) or {}).get("af") if doc.get("chosen") else None,
                "error": doc.get("error"),
            }
        )
        print(json.dumps(summary["queries"][-1], ensure_ascii=False), flush=True)

    for gene in genes_cfg["demo_genes"]:
        symbol = gene["symbol"]
        doc, meta = fetch_constraint(symbol)
        doc["meta"] = {"status": meta.get("status"), "retrieved_at": meta.get("retrieved_at")}
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        prev = bundle.get("gnomad") or {}
        bundle["gnomad"] = {**prev, "dataset": DATASET, "constraint": doc}
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        shutil.copy2(path, WEB_DEMO / "genes" / path.name)
        summary["genes"].append(
            {
                "symbol": symbol,
                "found": doc.get("found"),
                "oe_lof_upper": doc.get("oe_lof_upper"),
                "pLI": doc.get("pLI"),
            }
        )
        print(json.dumps(summary["genes"][-1], ensure_ascii=False), flush=True)

    queries_path.write_text(json.dumps(queries_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    shutil.copy2(queries_path, WEB_DEMO / "queries.json")
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "gnomad_slice.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
