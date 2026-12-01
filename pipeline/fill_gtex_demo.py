"""Fill empty demo GTEx blocks from the local gene-median GCT. Missing genes stay empty."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.build_demo import _gtex_for_gene  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RAW, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.slice import gtex_rows, slice_gtex_gct  # noqa: E402


def main() -> int:
    ensure_dirs()
    genes = json.loads((ROOT / "config" / "genes.json").read_text(encoding="utf-8"))["demo_genes"]
    symbols = []
    for gene in genes:
        path = DEMO / "genes" / f"{gene['symbol']}.json"
        if not path.exists():
            continue
        doc = json.loads(path.read_text(encoding="utf-8"))
        if not doc.get("gtex"):
            symbols.append(gene["symbol"])
    src = RAW / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
    summary = {"retrieved_at": utc_now(), "symbols": symbols, "filled": [], "missing": []}
    if not src.exists() or not symbols:
        summary["status"] = "nothing_to_fill" if not symbols else "no_local_gct"
        (RESULTS / "gtex_demo_fill.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        print(json.dumps(summary, ensure_ascii=False), flush=True)
        return 0
    dest = SLICES / "gtex_gene_median_gold.gct"
    slice_gtex_gct(src, symbols, dest)
    rows = gtex_rows(dest)
    for symbol in symbols:
        path = DEMO / "genes" / f"{symbol}.json"
        doc = json.loads(path.read_text(encoding="utf-8"))
        ens = ((doc.get("gene") or {}).get("id"))
        hit = _gtex_for_gene(rows, symbol, ens)
        if not hit:
            summary["missing"].append(symbol)
            continue
        doc["gtex"] = hit
        text = json.dumps(doc, indent=2, ensure_ascii=False) + "\n"
        path.write_text(text, encoding="utf-8")
        web = WEB_DEMO / "genes" / path.name
        if web.parent.exists():
            web.write_text(text, encoding="utf-8")
        summary["filled"].append(symbol)
    summary["status"] = "ok"
    (RESULTS / "gtex_demo_fill.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: summary[k] for k in ("filled", "missing")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
