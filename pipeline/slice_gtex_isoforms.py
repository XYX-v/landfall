"""Compute GTEx v8 isoform tissue medians for demo genes from the open transcript TPM GCT."""

from __future__ import annotations

import gzip
import json
import shutil
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.gtex_isoform import (  # noqa: E402
    compact_transcript,
    merge_gene_isoforms,
    parse_sample_tissues,
    sample_tissue_index,
    strip_version,
    tissues_from_row,
)
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402

GCT = RAW / "GTEx_Analysis_2017-06-05_v8_RSEMv1.3.0_transcript_tpm.gct.gz"
ATTR = RAW / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"
SOURCE_NAME = GCT.name


def _load_wanted() -> tuple[dict[str, str], dict[str, list[str]]]:
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    gene_to_symbol: dict[str, str] = {}
    transcripts: dict[str, list[str]] = {}
    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        ensembl_gene = strip_version((bundle.get("gene") or {}).get("id"))
        if ensembl_gene:
            gene_to_symbol[ensembl_gene] = symbol
        txs = [strip_version(tx.get("transcript_id")) for tx in bundle.get("transcripts") or []]
        transcripts[symbol] = [tx for tx in txs if tx]
    return gene_to_symbol, transcripts


def scan_gct(wanted_genes: dict[str, str], sample_tissues: dict[str, str]) -> dict[str, list[dict[str, Any]]]:
    hits: dict[str, list[dict[str, Any]]] = {symbol: [] for symbol in set(wanted_genes.values())}
    with gzip.open(GCT, "rt", encoding="utf-8", errors="replace") as handle:
        version = handle.readline().rstrip("\n")
        dims = handle.readline().rstrip("\n")
        header = handle.readline().rstrip("\n").split("\t")
        samples = header[2:]
        tissue_index = sample_tissue_index(samples, sample_tissues)
        n_scanned = 0
        n_kept = 0
        for line in handle:
            n_scanned += 1
            tab1 = line.find("\t")
            if tab1 < 0:
                continue
            tab2 = line.find("\t", tab1 + 1)
            if tab2 < 0:
                continue
            gtex_id = line[:tab1]
            gene_id = line[tab1 + 1 : tab2]
            symbol = wanted_genes.get(strip_version(gene_id))
            if not symbol:
                if n_scanned % 20000 == 0:
                    print(f"  gtex isoform scanned {n_scanned} kept {n_kept}", flush=True)
                continue
            values = line[tab2 + 1 :].rstrip("\n").split("\t")
            tissues, n_mapped = tissues_from_row(values, tissue_index)
            hits[symbol].append(
                compact_transcript(gtex_id=gtex_id, gene_id=gene_id, tissues=tissues, n_samples=n_mapped)
            )
            n_kept += 1
            print(f"  kept {gtex_id} {symbol} tissues={len(tissues)} samples={n_mapped}", flush=True)
            if n_scanned % 20000 == 0:
                print(f"  gtex isoform scanned {n_scanned} kept {n_kept}", flush=True)
    return {
        "meta": {
            "version_line": version,
            "dims": dims,
            "n_gct_samples": len(samples),
            "n_samples_with_tissue": sum(1 for t in tissue_index if t),
            "n_scanned": n_scanned,
            "n_kept": n_kept,
        },
        "hits": hits,
    }


def attach(symbol: str, ensembl_ids: list[str], gct_rows: list[dict[str, Any]], meta: dict[str, Any]) -> dict[str, Any]:
    by_id = {row["transcript_id"]: row for row in gct_rows}
    isoforms = merge_gene_isoforms(ensembl_ids, by_id)
    payload = {
        "source": SOURCE_NAME,
        "release": "v8",
        "quantification": "RSEM transcript TPM",
        "sample_attributes": ATTR.name,
        "n_gct_samples": meta["n_gct_samples"],
        "n_samples_with_tissue": meta["n_samples_with_tissue"],
        "n_gct_rows_for_gene": len(gct_rows),
        "n_ensembl_found": sum(1 for row in isoforms if row.get("found") and row["transcript_id"] in set(ensembl_ids)),
        "n_ensembl_missing": sum(1 for tx in ensembl_ids if tx not in by_id),
        "transcripts": isoforms,
    }
    path = DEMO / "genes" / f"{symbol}.json"
    bundle = json.loads(path.read_text(encoding="utf-8"))
    gtex = dict(bundle.get("gtex") or {})
    gtex["isoforms"] = payload
    bundle["gtex"] = gtex
    text = json.dumps(bundle, indent=2, ensure_ascii=False) + "\n"
    path.write_text(text, encoding="utf-8")
    dest = WEB_DEMO / "genes" / path.name
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, dest)
    (SLICES / "gtex").mkdir(parents=True, exist_ok=True)
    (SLICES / "gtex" / f"{symbol}.isoforms.json").write_text(
        json.dumps(
            {
                "symbol": symbol,
                "n_gct_rows_for_gene": payload["n_gct_rows_for_gene"],
                "n_ensembl_found": payload["n_ensembl_found"],
                "n_ensembl_missing": payload["n_ensembl_missing"],
                "transcripts": [
                    {
                        "transcript_id": row["transcript_id"],
                        "gtex_id": row.get("gtex_id"),
                        "found": row.get("found"),
                        "n_tissues": row.get("n_tissues"),
                        "top_tissue": (row.get("tissues") or [None])[0],
                    }
                    for row in isoforms
                ],
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )
    return {
        "symbol": symbol,
        "n_gct_rows_for_gene": payload["n_gct_rows_for_gene"],
        "n_ensembl_found": payload["n_ensembl_found"],
        "n_ensembl_missing": payload["n_ensembl_missing"],
        "n_isoforms": len(isoforms),
    }


def main() -> int:
    ensure_dirs()
    if not GCT.exists() or not ATTR.exists():
        print("missing GTEx transcript TPM or sample attributes", flush=True)
        return 2
    wanted_genes, ensembl_by_symbol = _load_wanted()
    print(f"wanted genes {wanted_genes}", flush=True)
    sample_tissues = parse_sample_tissues(ATTR)
    print(f"sample tissues {len(sample_tissues)}", flush=True)
    scanned = scan_gct(wanted_genes, sample_tissues)
    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "source": str(GCT),
        "sample_attributes": str(ATTR),
        "note": "Isoform medians are statistics.median of per-sample RSEM TPM grouped by SMTSD. Not the gene-median RNA-SeQC file.",
        **scanned["meta"],
        "genes": [],
    }
    for symbol, ensembl_ids in ensembl_by_symbol.items():
        row = attach(symbol, ensembl_ids, scanned["hits"].get(symbol) or [], scanned["meta"])
        summary["genes"].append(row)
        print(json.dumps(row, ensure_ascii=False), flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "gtex_isoform_slice.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n_scanned": scanned["meta"]["n_scanned"], "n_kept": scanned["meta"]["n_kept"]}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
