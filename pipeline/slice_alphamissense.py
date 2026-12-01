"""Slice AlphaMissense hg38 to demo UniProt accessions. No aa_substitutions file."""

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

from landfall.alphamissense import compact_strip, parse_row, pick_variant  # noqa: E402
from landfall.parse import parse_query  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402

AM_PATH = RAW / "AlphaMissense_hg38.tsv.gz"


def _mutation(symbol: str, queries: list[str]) -> str | None:
    for raw in queries:
        parsed = parse_query(raw)
        if parsed.gene == symbol and parsed.aa_ref and parsed.aa_pos and parsed.aa_alt:
            return f"{parsed.aa_ref}{parsed.aa_pos}{parsed.aa_alt}"
    return None


def _site_from_query(doc: dict[str, Any]) -> dict[str, Any] | None:
    active = doc.get("active_transcript_id")
    for row in doc.get("consequences") or []:
        if row.get("transcript_id") == active and row.get("in_cds") and row.get("pos"):
            return row
    for row in doc.get("consequences") or []:
        if row.get("in_cds") and row.get("pos"):
            return row
    return None


def compact_hit(row: dict[str, Any] | None) -> dict[str, Any]:
    if not row:
        return {"found": False}
    return {
        "found": True,
        "protein_variant": row.get("protein_variant"),
        "protein_pos": row.get("protein_pos"),
        "am_pathogenicity": row.get("am_pathogenicity"),
        "am_class": row.get("am_class"),
        "transcript_id": row.get("transcript_id"),
        "uniprot_id": row.get("uniprot_id"),
        "chrom": row.get("chrom"),
        "pos": row.get("pos"),
        "ref": row.get("ref"),
        "alt": row.get("alt"),
    }


def main() -> int:
    ensure_dirs()
    if not AM_PATH.exists():
        print("missing AlphaMissense_hg38.tsv.gz", flush=True)
        return 2
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    acc_by_symbol = {g["symbol"]: g["uniprot"] for g in cfg["demo_genes"]}
    wanted = {g["uniprot"]: g["symbol"] for g in cfg["demo_genes"]}
    buckets: dict[str, list[dict[str, Any]]] = {acc: [] for acc in wanted}
    n_kept = 0
    header_license = None
    with gzip.open(AM_PATH, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") and "Licensed" in line:
                header_license = line.strip("# ").strip()
            row = parse_row(line)
            if not row:
                continue
            acc = row.get("uniprot_id")
            if acc not in buckets:
                continue
            buckets[acc].append(row)
            n_kept += 1
    slice_dir = SLICES / "alphamissense"
    slice_dir.mkdir(parents=True, exist_ok=True)
    queries_path = DEMO / "queries.json"
    queries_doc = json.loads(queries_path.read_text(encoding="utf-8"))
    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "source": "AlphaMissense_hg38.tsv.gz",
        "source_bytes": AM_PATH.stat().st_size,
        "tsv_header_license": header_license,
        "license_followed": "CC BY 4.0 (github.com/google-deepmind/alphamissense, 2024-03)",
        "n_rows_kept": n_kept,
        "genes": [],
    }
    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        acc = gene["uniprot"]
        rows = buckets.get(acc) or []
        mutation = _mutation(symbol, cfg["demo_queries"])
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        genomic = None
        for q in queries_doc.get("queries") or []:
            if q.get("gene") != symbol:
                continue
            genomic = _site_from_query(q)
            if genomic:
                break
        hit = pick_variant(
            rows,
            protein_variant=mutation,
            chrom=str(genomic["chrom"]) if genomic else None,
            pos=int(genomic["pos"]) if genomic else None,
            ref=str(genomic["ref"]) if genomic else None,
            alt=str(genomic["alt"]) if genomic else None,
        )
        strip = compact_strip(rows)
        (slice_dir / f"{symbol}.json").write_text(
            json.dumps({"symbol": symbol, "uniprot": acc, "n_rows": len(rows), "at_query": compact_hit(hit)}, indent=2)
            + "\n",
            encoding="utf-8",
        )
        bundle["alphamissense"] = {
            "source": "AlphaMissense_hg38.tsv.gz",
            "uniprot": acc,
            "n_snv": len(rows),
            "n_positions": len(strip),
            "transcript_id": rows[0].get("transcript_id") if rows else None,
            "strip": strip,
            "at_query": compact_hit(hit),
        }
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        row_out = {
            "symbol": symbol,
            "uniprot": acc,
            "n_snv": len(rows),
            "n_positions": len(strip),
            "mutation": mutation,
            "at_query_found": bool(hit),
            "am_pathogenicity": None if not hit else hit.get("am_pathogenicity"),
            "am_class": None if not hit else hit.get("am_class"),
            "am_transcript_id": None if not rows else rows[0].get("transcript_id"),
        }
        summary["genes"].append(row_out)
        print(json.dumps(row_out, ensure_ascii=False), flush=True)

    for q in queries_doc.get("queries") or []:
        symbol = q.get("gene")
        acc = acc_by_symbol.get(symbol or "")
        rows = buckets.get(acc or "") or []
        parsed = parse_query(q.get("query") or "")
        mutation = (
            f"{parsed.aa_ref}{parsed.aa_pos}{parsed.aa_alt}"
            if parsed.aa_ref and parsed.aa_pos and parsed.aa_alt
            else None
        )
        genomic = _site_from_query(q)
        hit = pick_variant(
            rows,
            protein_variant=mutation,
            chrom=str(genomic["chrom"]) if genomic else None,
            pos=int(genomic["pos"]) if genomic else None,
            ref=str(genomic["ref"]) if genomic else None,
            alt=str(genomic["alt"]) if genomic else None,
        )
        q["alphamissense_at_site"] = compact_hit(hit)

    queries_path.write_text(json.dumps(queries_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    shutil.copy2(queries_path, WEB_DEMO / "queries.json")
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "alphamissense_slice.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
