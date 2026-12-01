"""Add the nine gold genes that do not yet have a workbench bundle.

Existing BRAF, EGFR, and KRAS bundles are left in place. The metrics already
stored on demo-data/index.json are kept.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.build_demo import build_gene_bundle, build_query, write_json  # noqa: E402
from pipeline.fetch_genes import fetch_ensembl_gene, fetch_uniprot, pick_base  # noqa: E402
from pipeline.fetch_structures import structure_bundle  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.slice import iter_clinvar_records, slice_clinvar_vcf  # noqa: E402

NEW = [
    {"symbol": "TP53", "uniprot": "P04637"},
    {"symbol": "PIK3CA", "uniprot": "P42336"},
    {"symbol": "ABL1", "uniprot": "P00519"},
    {"symbol": "CFTR", "uniprot": "P13569"},
    {"symbol": "HRAS", "uniprot": "P01112"},
    {"symbol": "MET", "uniprot": "P08581"},
    {"symbol": "ALK", "uniprot": "Q9UM73"},
    {"symbol": "PTEN", "uniprot": "P60484"},
    {"symbol": "IDH1", "uniprot": "O75874"},
    {"symbol": "BRCA1", "uniprot": "P38398"},
    {"symbol": "BRCA2", "uniprot": "P51587"},
    {"symbol": "SOD1", "uniprot": "P00441"},
    {"symbol": "GBA", "uniprot": "P04062"},
    {"symbol": "LDLR", "uniprot": "P01130"},
    {"symbol": "F8", "uniprot": "P00451"},
]


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _copy(path: Path) -> None:
    dest = WEB_DEMO / path.relative_to(DEMO)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(path.read_text(encoding="utf-8"), encoding="utf-8")


def run() -> dict[str, Any]:
    ensure_dirs()
    missing = [g for g in NEW if not (DEMO / "genes" / f"{g['symbol']}.json").exists()]
    summary: dict[str, Any] = {"retrieved_at": utc_now(), "missing": [g["symbol"] for g in missing], "built": [], "errors": []}
    if not missing:
        summary["status"] = "already_present"
        print(json.dumps(summary, ensure_ascii=False), flush=True)
        return summary
    clinvar = SLICES / "clinvar_gold9.vcf"
    slice_clinvar_vcf(RAW / "clinvar.vcf.gz", [g["symbol"] for g in missing], clinvar)
    records = list(iter_clinvar_records(clinvar))
    ensembl_base, _ = pick_base("ensembl_rest")
    uniprot_base, _ = pick_base("uniprot_rest")
    bundles: dict[str, dict[str, Any]] = {}
    for gene in missing:
        symbol, acc = gene["symbol"], gene["uniprot"]
        try:
            ens = fetch_ensembl_gene(ensembl_base, {"GBA": "GBA1"}.get(symbol, symbol))
            up = fetch_uniprot(uniprot_base, acc)
            bundle = build_gene_bundle(
                symbol=symbol,
                uniprot_acc=acc,
                ensembl=ens,
                uniprot=up,
                clinvar_records=records,
                gtex=None,
            )
            gold = _load(RESULTS / "gold_standard.json")
            positions = [
                int(row["protein_pos"])
                for row in gold.get("rows") or []
                if row.get("symbol") == symbol and row.get("status") == "mapped" and row.get("protein_pos")
            ]
            try:
                bundle["structure"] = structure_bundle(acc, bundle["uniprot"].get("length"), positions or [1])
            except Exception as exc:  # noqa: BLE001
                bundle["structure"] = {"status": "unverified", "error": f"{type(exc).__name__}: {exc}"}
            path = DEMO / "genes" / f"{symbol}.json"
            write_json(path, bundle)
            _copy(path)
            bundles[symbol] = bundle
            summary["built"].append(symbol)
            print(json.dumps({"built": symbol}, ensure_ascii=False), flush=True)
        except Exception as exc:  # noqa: BLE001
            summary["errors"].append({"symbol": symbol, "error": f"{type(exc).__name__}: {exc}"})
            print(json.dumps(summary["errors"][-1], ensure_ascii=False), flush=True)
    for symbol in [g["symbol"] for g in _load(ROOT / "config" / "genes.json")["demo_genes"]]:
        path = DEMO / "genes" / f"{symbol}.json"
        if path.exists() and symbol not in bundles:
            bundles[symbol] = _load(path)
    queries_path = DEMO / "queries.json"
    qdoc = _load(queries_path) if queries_path.exists() else {"queries": []}
    have = {q.get("query") for q in qdoc.get("queries") or []}
    gold = _load(RESULTS / "gold_standard.json")
    for row in gold.get("rows") or []:
        if row.get("status") != "mapped":
            continue
        text = f"{row['symbol']} {row['mutation']}"
        if text in have or row["symbol"] not in bundles:
            continue
        built = build_query(text, bundles, ensembl_base)
        qdoc.setdefault("queries", []).append(built)
        have.add(text)
    for gene in missing:
        symbol = gene["symbol"]
        bundle = bundles.get(symbol)
        if not bundle or any(str(q).startswith(symbol + " ") for q in have):
            continue
        pick = None
        for row in (bundle.get("clinvar") or {}).get("lollipops") or []:
            sig = str(row.get("clnsig") or "").lower()
            if not (row.get("aa_ref") and row.get("aa_alt") and row.get("protein_pos")):
                continue
            if "pathogenic" in sig and "conflicting" not in sig and "benign" not in sig:
                pick = row
                break
        if pick is None:
            continue
        text = f"{symbol} {pick['aa_ref']}{pick['protein_pos']}{pick['aa_alt']}"
        built = build_query(text, bundles, ensembl_base)
        built["opener"] = "first mapped pathogenic missense in the local ClinVar slice"
        qdoc.setdefault("queries", []).append(built)
        have.add(text)
    write_json(queries_path, qdoc)
    _copy(queries_path)
    index_path = DEMO / "index.json"
    index = _load(index_path)
    order = [g["symbol"] for g in _load(ROOT / "config" / "genes.json")["demo_genes"]]
    present = [s for s in order if (DEMO / "genes" / f"{s}.json").exists()]
    index["genes"] = present
    index["queries"] = [q.get("query") for q in qdoc.get("queries") or [] if q.get("query")]
    write_json(index_path, index)
    _copy(index_path)
    summary["n_genes"] = len(present)
    summary["n_queries"] = len(index["queries"])
    write_json(RESULTS / "gold_workbench.json", summary)
    print(json.dumps({k: summary[k] for k in ("built", "errors", "n_genes", "n_queries")}, ensure_ascii=False), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
