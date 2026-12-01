"""Build an L2 training panel from SIFTS + PDB compound index. Drug-like ligands only."""

from __future__ import annotations

import gzip
import json
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from pipeline.extract_af_panel import human_af_accessions  # noqa: E402
from pipeline.net import post_json, utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RAW, RESULTS, ensure_dirs  # noqa: E402

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
SP_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]$")


def _demo_genes() -> list[dict[str, str]]:
    return json.loads((CONFIG / "genes.json").read_text(encoding="utf-8"))["demo_genes"]


def _train_symbols() -> dict[str, str]:
    path = CONFIG / "train_panel.json"
    if not path.exists():
        return {}
    return {g["uniprot"]: g["symbol"] for g in json.loads(path.read_text(encoding="utf-8")).get("genes") or []}


def fetch_ligand_pdb_ids() -> set[str]:
    """Protein PDB entries that RCSB indexes with a chemical component MW > 200."""
    cache = CACHE / "rcsb_ligand_protein_pdbs.json"
    cache.parent.mkdir(parents=True, exist_ok=True)
    if cache.exists() and cache.stat().st_size > 1000 and "--refetch-rcsb" not in sys.argv:
        doc = json.loads(cache.read_text(encoding="utf-8"))
        ids = {str(x).lower() for x in doc.get("pdb_ids") or []}
        if ids:
            print(f"  reusing {cache} n={len(ids)}", flush=True)
            return ids
    ids: list[str] = []
    start = 0
    rows = 10000
    total = None
    while True:
        body = {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {"attribute": "chem_comp.formula_weight", "operator": "greater", "value": 200},
                    },
                    {
                        "type": "terminal",
                        "service": "text",
                        "parameters": {
                            "attribute": "entity_poly.rcsb_entity_polymer_type",
                            "operator": "exact_match",
                            "value": "Protein",
                        },
                    },
                ],
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": start, "rows": rows},
                "results_content_type": ["experimental"],
            },
        }
        data, meta = post_json(RCSB_SEARCH, body, timeout=120)
        batch = [str(r.get("identifier") or "").lower() for r in data.get("result_set") or []]
        batch = [b for b in batch if b]
        ids.extend(batch)
        total = int(data.get("total_count") or 0)
        print(f"  rcsb {len(ids)}/{total} status={meta.get('status')}", flush=True)
        start += rows
        if not batch or start >= total:
            break
    unique = sorted(set(ids))
    cache.write_text(
        json.dumps({"retrieved_at": utc_now(), "n": len(unique), "pdb_ids": unique}, indent=2) + "\n",
        encoding="utf-8",
    )
    return set(unique)


def parse_sifts(path: Path) -> dict[str, dict[str, Any]]:
    """UniProt -> pdb spans. Swiss-Prot accessions only, no isoforms."""
    recs: dict[str, dict[str, Any]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("#") or line.startswith("PDB"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            pdb_id, _chain, acc = parts[0].lower(), parts[1], parts[2]
            if "-" in acc or not SP_RE.match(acc):
                continue
            try:
                sp_beg, sp_end = int(parts[7]), int(parts[8])
            except ValueError:
                continue
            cover = max(0, sp_end - sp_beg + 1)
            rec = recs.setdefault(acc, {"uniprot": acc, "pdbs": {}, "max_end": 0, "best_cover": 0})
            prev = rec["pdbs"].get(pdb_id, 0)
            rec["pdbs"][pdb_id] = max(prev, cover)
            rec["max_end"] = max(rec["max_end"], sp_end)
            rec["best_cover"] = max(rec["best_cover"], cover)
    return recs


def rank_proteins(sifts: dict[str, dict[str, Any]], ligand_pdbs: set[str], *, limit: int) -> list[dict[str, Any]]:
    scored: list[dict[str, Any]] = []
    for acc, rec in sifts.items():
        if rec["max_end"] < 60 or rec["max_end"] > 2500:
            continue
        lig_pdbs = []
        for pdb_id, cover in rec["pdbs"].items():
            if pdb_id not in ligand_pdbs:
                continue
            if cover < 60 or cover > 1200:
                continue
            lig_pdbs.append((pdb_id, cover))
        if not lig_pdbs:
            continue
        lig_pdbs.sort(key=lambda t: (-int(80 <= t[1] <= 500), -t[1], t[0]))
        domainish = sum(1 for t in lig_pdbs if 80 <= t[1] <= 500)
        score = 10 * min(len(lig_pdbs), 20) + 5 * min(domainish, 10) + (2 if 80 <= rec["best_cover"] <= 500 else 0)
        if rec["max_end"] > 1500:
            score -= 15
        scored.append(
            {
                "uniprot": acc,
                "score": score,
                "n_ligand_pdb": len(lig_pdbs),
                "best_cover": rec["best_cover"],
                "max_end": rec["max_end"],
                "pdb_ids": [t[0] for t in lig_pdbs[:8]],
            }
        )
    scored.sort(key=lambda r: (-r["score"], -r["n_ligand_pdb"], r["uniprot"]))
    return scored[:limit]


def run(*, max_proteins: int = 400) -> dict[str, Any]:
    ensure_dirs()
    sifts_path = RAW / "pdb_chain_uniprot.tsv.gz"
    if not sifts_path.exists():
        raise FileNotFoundError(sifts_path)
    print("== RCSB ligand protein entries ==", flush=True)
    ligand_pdbs = fetch_ligand_pdb_ids()
    print(f"  ligand_pdbs={len(ligand_pdbs)}", flush=True)
    print("== parse SIFTS ==", flush=True)
    sifts = parse_sifts(sifts_path)
    print(f"  uniprot={len(sifts)}", flush=True)
    tar_path = RAW / "UP000005640_9606_HUMAN_v6.tar"
    human = human_af_accessions(tar_path) if tar_path.exists() else set()
    print(f"  human_af={len(human)}", flush=True)
    ranked = rank_proteins(sifts, ligand_pdbs, limit=max(max_proteins * 8, 2000))
    if human:
        ranked = [r for r in ranked if r["uniprot"] in human]
        print(f"  ranked_human={len(ranked)}", flush=True)
    symbols = _train_symbols()
    demo = _demo_genes()
    demo_acc = {g["uniprot"] for g in demo}
    by_acc = {r["uniprot"]: r for r in ranked}
    chosen: list[dict[str, Any]] = []
    seen: set[str] = set()
    for gene in demo:
        acc = gene["uniprot"]
        rec = by_acc.get(acc) or {
            "uniprot": acc,
            "pdb_ids": list((sifts.get(acc) or {}).get("pdbs") or {}),
            "n_ligand_pdb": 0,
            "best_cover": (sifts.get(acc) or {}).get("best_cover", 0),
            "max_end": (sifts.get(acc) or {}).get("max_end", 0),
                "score": 99,
        }
        rec = {**rec, "symbol": gene["symbol"], "demo": True}
        chosen.append(rec)
        seen.add(acc)
    for rec in ranked:
        if rec["uniprot"] in seen:
            continue
        rec = {**rec, "symbol": symbols.get(rec["uniprot"], rec["uniprot"]), "demo": False}
        chosen.append(rec)
        seen.add(rec["uniprot"])
        if len(chosen) >= max_proteins:
            break
    panel = {
        "retrieved_at": utc_now(),
        "schema": "l2-druglike-panel-v1",
        "notes": "Proteins with SIFTS-mapped PDBs that RCSB indexes as protein plus chemical component MW>200. Demo genes are kept. Training is not limited to ClinVar genes. CIF-level BioLiP-like filters drop sugars/metals/solvent.",
        "n_proteins": len(chosen),
        "sifts": str(sifts_path),
        "genes": [
            {
                "symbol": g["symbol"],
                "uniprot": g["uniprot"],
                "pdb_ids": g.get("pdb_ids") or [],
                "n_ligand_pdb": g.get("n_ligand_pdb"),
                "best_cover": g.get("best_cover"),
                "max_end": g.get("max_end"),
                "demo": bool(g.get("demo")),
            }
            for g in chosen
        ],
    }
    CONFIG.mkdir(parents=True, exist_ok=True)
    (CONFIG / "l2_panel.json").write_text(json.dumps(panel, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "l2_panel_build.json").write_text(
        json.dumps(
            {
                "retrieved_at": utc_now(),
                "n_proteins": len(chosen),
                "n_demo": len(demo_acc),
                "n_ligand_pdb": len(ligand_pdbs),
                "n_sifts_uniprot": len(sifts),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"n_proteins": len(chosen), "first": [g["symbol"] for g in chosen[:8]]}, ensure_ascii=False), flush=True)
    return panel


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
