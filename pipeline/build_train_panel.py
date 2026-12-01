"""Build an expanded L1/L2 training panel from ClinVar counts + UniProt mapping.

Numbers come from the local ClinVar VCF and UniProt REST. Demo genes stay in the panel.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.clinvar_l1 import clinvar_binary_label  # noqa: E402
from pipeline.net import get_json, utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.slice import clinvar_stars, geneinfo_symbols, parse_info  # noqa: E402

import gzip

KEEP = [
    ("BRAF", "P15056"),
    ("EGFR", "P00533"),
    ("KRAS", "P01116"),
    ("HRAS", "P01112"),
    ("TP53", "P04637"),
    ("PIK3CA", "P42336"),
    ("ABL1", "P00519"),
    ("CFTR", "P13569"),
    ("BRCA1", "P38398"),
    ("MET", "P08581"),
    ("ALK", "Q9UM73"),
    ("PTEN", "P60484"),
    ("IDH1", "O75874"),
    ("SOD1", "P00441"),
    ("GBA", "P04062"),
]
MAX_GENES = 120
MIN_POS = 5
MIN_NEG = 5


def _path(value: str) -> Path:
    p = Path(value)
    return p if p.is_absolute() else ROOT / p


def clinvar_counts(vcf_gz: Path) -> dict[str, dict[str, int]]:
    counts: dict[str, dict[str, int]] = defaultdict(lambda: {"n_pos": 0, "n_neg": 0, "n": 0})
    with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            ref = fields[3].upper()
            alts = fields[4].upper().split(",")
            if len(alts) != 1 or len(ref) != 1 or len(alts[0]) != 1:
                continue
            info = parse_info(fields[7])
            if "missense_variant" not in (info.get("MC") or ""):
                continue
            stars = clinvar_stars(info.get("CLNREVSTAT", ""))
            if stars is None or stars < 2:
                continue
            label = clinvar_binary_label(info.get("CLNSIG"))
            if label is None:
                continue
            symbols = geneinfo_symbols(info.get("GENEINFO", ""))
            if not symbols:
                continue
            symbol = sorted(symbols)[0]
            rec = counts[symbol]
            rec["n"] += 1
            if label == 1:
                rec["n_pos"] += 1
            else:
                rec["n_neg"] += 1
    return dict(counts)


def sifts_uniprots(path: Path) -> set[str]:
    out: set[str] = set()
    if not path.exists():
        return out
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#") or line.startswith("PDB"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            acc = fields[2].strip()
            if acc:
                out.add(acc)
    return out


def _primary_gene(rec: dict[str, Any]) -> str:
    genes = rec.get("genes") or []
    if not genes:
        return ""
    name = (genes[0].get("geneName") or {}).get("value") or ""
    return str(name).upper()


def map_uniprot(symbol: str) -> str | None:
    cache = CACHE / "uniprot" / f"{symbol}.search.json"
    cache.parent.mkdir(parents=True, exist_ok=True)
    want = symbol.upper()
    if cache.exists():
        doc = json.loads(cache.read_text(encoding="utf-8"))
        acc = (doc.get("primaryAccession") or doc.get("accession")) if isinstance(doc, dict) else None
        gene = str(doc.get("gene_primary") or "").upper()
        if acc and gene == want:
            return str(acc)
    queries = [
        f"(gene_exact:{symbol}) AND (organism_id:9606) AND (reviewed:true)",
        f"(gene:{symbol}) AND (organism_id:9606) AND (reviewed:true)",
    ]
    for q in queries:
        url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + quote(q)
            + "&fields=accession,gene_primary,protein_name&format=json&size=10"
        )
        try:
            payload, meta = get_json(url, timeout=45, retries=2)
        except Exception as exc:  # noqa: BLE001
            print(f"  uniprot {symbol} fail {type(exc).__name__}: {exc}", flush=True)
            continue
        results = payload.get("results") if isinstance(payload, dict) else None
        if not results:
            continue
        picked = None
        for rec in results:
            if _primary_gene(rec) == want and rec.get("primaryAccession"):
                picked = rec
                break
        if picked is None:
            continue
        acc = picked["primaryAccession"]
        cache.write_text(
            json.dumps(
                {
                    "primaryAccession": acc,
                    "gene_primary": _primary_gene(picked),
                    "meta": meta,
                    "query": q,
                },
                indent=2,
                ensure_ascii=False,
            )
            + "\n",
            encoding="utf-8",
        )
        return str(acc)
    return None


def run() -> dict[str, Any]:
    ensure_dirs()
    panel_path = CONFIG / "train_panel.json"
    prev = json.loads(panel_path.read_text(encoding="utf-8"))
    vcf = _path(prev["clinvar_vcf"])
    sifts = RAW / "pdb_chain_uniprot.tsv.gz"
    print("== ClinVar gene counts ==", flush=True)
    counts = clinvar_counts(vcf)
    print(f"  genes with >=2-star missense P/LP or B/LB: {len(counts)}", flush=True)
    ranked = sorted(counts.items(), key=lambda kv: (-kv[1]["n"], kv[0]))
    eligible = [(g, c) for g, c in ranked if c["n_pos"] >= MIN_POS and c["n_neg"] >= MIN_NEG]
    print(f"  eligible (>= {MIN_POS} pos and >= {MIN_NEG} neg): {len(eligible)}", flush=True)
    keep_map = {s: a for s, a in KEEP}
    chosen: list[dict[str, Any]] = []
    seen: set[str] = set()
    for symbol, acc in KEEP:
        rec = counts.get(symbol) or {"n_pos": 0, "n_neg": 0, "n": 0}
        chosen.append({"symbol": symbol, "uniprot": acc, **rec, "keep": True})
        seen.add(symbol)
    print("== UniProt mapping ==", flush=True)
    for symbol, rec in eligible:
        if len(chosen) >= MAX_GENES:
            break
        if symbol in seen:
            continue
        acc = map_uniprot(symbol)
        print(f"  {symbol} n={rec['n']} pos={rec['n_pos']} neg={rec['n_neg']} uniprot={acc}", flush=True)
        if not acc:
            continue
        if acc in {g["uniprot"] for g in chosen}:
            continue
        chosen.append({"symbol": symbol, "uniprot": acc, **rec, "keep": False})
        seen.add(symbol)
    sifts_acc = sifts_uniprots(sifts)
    for gene in chosen:
        gene["in_sifts"] = gene["uniprot"] in sifts_acc
    out_panel = {
        "notes": (
            f"Expanded CPU panel from ClinVar >=2-star missense with both classes "
            f"(min {MIN_POS}/{MIN_NEG}). Demo genes are kept. Not a proteome-wide set."
        ),
        "assembly": prev.get("assembly") or "GRCh38",
        "gencode_gtf": prev["gencode_gtf"],
        "cds_fasta": prev["cds_fasta"],
        "af_proteome_tar": prev["af_proteome_tar"],
        "constraint_tsv": prev["constraint_tsv"],
        "am_hg38": prev["am_hg38"],
        "clinvar_vcf": prev["clinvar_vcf"],
        "genes": [{"symbol": g["symbol"], "uniprot": g["uniprot"]} for g in chosen],
    }
    panel_path.write_text(json.dumps(out_panel, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    summary = {
        "retrieved_at": utc_now(),
        "n_genes": len(chosen),
        "n_keep": sum(1 for g in chosen if g.get("keep")),
        "n_sifts": sum(1 for g in chosen if g.get("in_sifts")),
        "n_clinvar_genes_scanned": len(counts),
        "n_eligible": len(eligible),
        "min_pos": MIN_POS,
        "min_neg": MIN_NEG,
        "max_genes": MAX_GENES,
        "genes": chosen,
    }
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "train_panel_counts.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"n_genes": len(chosen), "n_sifts": summary["n_sifts"]}, ensure_ascii=False), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
