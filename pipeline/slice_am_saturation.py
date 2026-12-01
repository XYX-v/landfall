"""Slice AlphaMissense aa_substitutions into 20xL maps for demo UniProt ids."""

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

from landfall.alphamissense import compact_saturation, parse_aa_row  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402

AM_PATH = RAW / "AlphaMissense_aa_substitutions.tsv.gz"


def main() -> int:
    ensure_dirs()
    if not AM_PATH.exists():
        print("missing AlphaMissense_aa_substitutions.tsv.gz", flush=True)
        return 2
    cfg = json.loads(CONFIG.joinpath("genes.json").read_text(encoding="utf-8"))
    wanted = {g["uniprot"]: g["symbol"] for g in cfg["demo_genes"]}
    max_acc = max(wanted)
    buckets: dict[str, list[dict[str, Any]]] = {acc: [] for acc in wanted}
    prev = ""
    sorted_ok = True
    n_kept = 0
    header_license = None
    with gzip.open(AM_PATH, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") and "Licensed" in line:
                header_license = line.strip("# ").strip()
            row = parse_aa_row(line)
            if not row:
                continue
            acc = str(row.get("uniprot_id") or "")
            if prev and acc < prev:
                sorted_ok = False
            prev = acc
            if acc in buckets:
                buckets[acc].append(row)
                n_kept += 1
            elif sorted_ok and acc > max_acc:
                break
    slice_dir = SLICES / "alphamissense"
    slice_dir.mkdir(parents=True, exist_ok=True)
    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "source": "AlphaMissense_aa_substitutions.tsv.gz",
        "source_bytes": AM_PATH.stat().st_size,
        "tsv_header_license": header_license,
        "license_followed": "CC BY 4.0 (github.com/google-deepmind/alphamissense, 2024-03)",
        "sorted_uniprot": sorted_ok,
        "n_rows_kept": n_kept,
        "genes": [],
    }
    for gene in cfg["demo_genes"]:
        symbol = gene["symbol"]
        acc = gene["uniprot"]
        rows = buckets.get(acc) or []
        sat = compact_saturation(rows)
        path = DEMO / "genes" / f"{symbol}.json"
        bundle = json.loads(path.read_text(encoding="utf-8"))
        prev_am = bundle.get("alphamissense") or {}
        bundle["alphamissense"] = {
            **prev_am,
            "uniprot": acc,
            "saturation": {
                "source": "AlphaMissense_aa_substitutions.tsv.gz",
                **sat,
            },
        }
        path.write_text(json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        dest = WEB_DEMO / "genes" / path.name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(path, dest)
        (slice_dir / f"{symbol}.saturation.json").write_text(
            json.dumps({"symbol": symbol, "uniprot": acc, "n_cells": sat["n_cells"], "length": sat["length"]}, indent=2)
            + "\n",
            encoding="utf-8",
        )
        row_out = {
            "symbol": symbol,
            "uniprot": acc,
            "n_cells": sat["n_cells"],
            "length": sat["length"],
            "n_rows": len(rows),
        }
        summary["genes"].append(row_out)
        print(json.dumps(row_out, ensure_ascii=False), flush=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "alphamissense_saturation.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
