"""Close the partial spec gaps that can be computed from local files."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.metrics import precision_recall_curve, roc_curve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.clinvar_l1 import clinvar_binary_label  # noqa: E402
from landfall.pockets import experimental_pockets  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.fetch_genes import fetch_uniprot, pick_base  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RAW, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.slice import clinvar_stars, geneinfo_symbols, parse_info  # noqa: E402
from pipeline.train_l2 import _cif_path  # noqa: E402
from landfall.structure_features import kabsch, apply_rt  # noqa: E402
from landfall.mmcif import read_atoms  # noqa: E402
import gzip

NAMED = [
    ("EGFR ATP", "EGFR", "P00533", ["4wd5"]),
    ("BRAF ATP", "BRAF", "P15056", ["1uwh"]),
    ("ABL1 ATP", "ABL1", "P00519", ["5mo4"]),
    ("KRAS switch II", "KRAS", "P01116", ["7kyz", "7rov", "7vvb"]),
    ("HRAS", "HRAS", "P01112", ["8elr"]),
    ("TP53", "TP53", "P04637", ["2vuk"]),
    ("IDH1", "IDH1", "O75874", ["5l57"]),
    ("ABL1 imatinib", "ABL1", "P00519", ["2fo0"]),
]


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _pdb_for(symbol: str, preferred: str) -> str | None:
    if _cif_path(preferred):
        return preferred
    labels = _load(RESULTS / "l2_labels.json")
    for gene in labels.get("genes") or []:
        if gene.get("symbol") != symbol and gene.get("uniprot") != symbol:
            continue
        for pdb_id in gene.get("pdb_ids") or []:
            if _cif_path(str(pdb_id)):
                return str(pdb_id)
    return None


def enrich_gold() -> dict[str, Any]:
    gold = _load(RESULTS / "gold_standard.json")
    labels = {g.get("uniprot"): g for g in _load(RESULTS / "l2_labels.json").get("genes") or []}
    panel = {g["symbol"]: g["uniprot"] for g in _load(CONFIG / "train_panel.json")["genes"]}
    pairs = _load(ROOT / "data" / "slices" / "l3" / "pairs.json")
    by_mut: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for row in pairs:
        key = (row.get("accession"), row.get("mutation"))
        by_mut.setdefault(key, []).append(row)
    for row in gold.get("rows") or []:
        acc = panel.get(row.get("symbol"))
        gene = labels.get(acc) or {}
        pdbs = [pdb for pdb in (gene.get("pdb_ids") or []) if _cif_path(str(pdb))]
        row["uniprot"] = acc
        row["structure_ids"] = pdbs[:4]
        row["structure_note"] = None if pdbs else "no local mmCIF in the L2 label list"
        linked = []
        for pair in by_mut.get((acc, row.get("mutation")), [])[:5]:
            linked.append(
                {
                    "molregno": pair.get("molregno"),
                    "doc_id": pair.get("doc_id"),
                    "standard_type": pair.get("standard_type"),
                    "source": "data/slices/l3/pairs.json",
                }
            )
        row["chembl_pairs"] = linked
        if row.get("drugs_in_local_chembl_slice"):
            row["drug_source"] = "demo-data chembl activities"
        elif linked:
            row["drug_source"] = "l3 pairs molregno+doc_id; pref_name not in that file"
        else:
            row["drug_source"] = "no local ChEMBL pair for this mutation"
        row["manual_check"] = "mapped" if row.get("status") == "mapped" and row.get("protein_pos") else row.get("status")
    gold["retrieved_at"] = utc_now()
    _write(RESULTS / "gold_standard.json", gold)
    return {"n": gold.get("n_queries"), "with_structure": sum(1 for r in gold["rows"] if r.get("structure_ids"))}


def _positions(cif: Path, acc: str) -> set[int]:
    out = set()
    for pocket in experimental_pockets(cif, mutation_uniprot=None, uniprot_acc=acc, max_residues=None, druglike=True).get("pockets") or []:
        for res in pocket.get("residues") or []:
            if res.get("uniprot_pos") is not None:
                out.add(int(res["uniprot_pos"]))
    return out


def _landfall(symbol: str) -> set[int]:
    path = DEMO / "scores" / f"l2_{symbol}.json"
    if not path.exists():
        return set()
    rows = _load(path).get("residues") or []
    if not rows:
        return set()
    ordered = sorted(rows, key=lambda r: -float(r.get("p_gbdt") or 0))
    k = max(1, len(ordered) // 10)
    return {int(r["pos"]) for r in ordered[:k]}


def _tool_positions(symbol: str, source: str) -> set[int] | None:
    path = DEMO / "genes" / f"{symbol}.json"
    if not path.exists():
        return None
    block = (((_load(path).get("structure") or {}).get("predicted") or {}).get(source) or {})
    residues = []
    for pocket in block.get("pockets") or []:
        residues.extend(pocket.get("residues") or [])
    if not residues and block.get("residues"):
        residues = block["residues"]
    if not residues:
        return None
    return {int(r["uniprot_pos"]) for r in residues if r.get("uniprot_pos") is not None}


def _recall(pred: set[int] | None, truth: set[int]) -> float | None:
    if pred is None or not truth:
        return None
    return len(pred & truth) / len(truth)


def named_pockets() -> dict[str, Any]:
    rows = []
    for label, symbol, acc, pdbs in NAMED:
        chosen = None
        truth: set[int] = set()
        for pdb in pdbs:
            used = _pdb_for(symbol, pdb)
            if used is None:
                continue
            got = _positions(_cif_path(used), acc)  # type: ignore[arg-type]
            if chosen is None or len(got) > len(truth):
                chosen, truth = used, got
            if got:
                break
        rec: dict[str, Any] = {"label": label, "symbol": symbol, "uniprot": acc, "pdb_id": chosen}
        if chosen is None:
            rec["status"] = "missing_cif"
            rows.append(rec)
            continue
        rec["n_experimental"] = len(truth)
        rec["status"] = "ok" if truth else "no_ligand_residues"
        rec["landfall_recall"] = _recall(_landfall(symbol), truth)
        rec["fpocket_recall"] = _recall(_tool_positions(symbol, "fpocket"), truth)
        rec["p2rank_recall"] = _recall(_tool_positions(symbol, "p2rank"), truth)
        rows.append(rec)
    payload = {
        "retrieved_at": utc_now(),
        "pockets": rows,
        "note": "Recall is residue overlap with the drug-like ligand 5 Å set in that local mmCIF. A null tool recall means that tool has no residue list for the gene.",
    }
    _write(RESULTS / "pocket_recall_drugs.json", payload)
    return {"n": len(rows), "ok": sum(1 for r in rows if r.get("status") == "ok")}


def _ca(cif: Path, acc: str) -> dict[int, list[float]]:
    out: dict[int, list[float]] = {}
    for atom in read_atoms(cif):
        if atom.group != "ATOM" or atom.atom_id.strip() != "CA" or atom.sifts_num is None:
            continue
        if atom.sifts_acc and acc not in str(atom.sifts_acc):
            continue
        out[int(atom.sifts_num)] = [atom.x, atom.y, atom.z]
    return out


def _rmsd(acc: str, pdb_a: str, pdb_b: str, keep: set[int] | None) -> dict[str, Any]:
    pa, pb = _cif_path(pdb_a), _cif_path(pdb_b)
    rec: dict[str, Any] = {"pdb_a": pdb_a, "pdb_b": pdb_b}
    if pa is None or pb is None:
        rec["status"] = "missing_cif"
        return rec
    a, b = _ca(pa, acc), _ca(pb, acc)
    shared = sorted(set(a) & set(b))
    if keep is not None:
        shared = [i for i in shared if i in keep]
    if len(shared) < 8:
        rec.update({"status": "too_few", "n_pairs": len(shared)})
        return rec
    p = [a[i] for i in shared]
    q = [b[i] for i in shared]
    rt = kabsch(p, q)
    if rt is None:
        rec["status"] = "kabsch_failed"
        return rec
    moved = [[apply_rt(pt, rt[0], rt[1])[k] for k in ("x", "y", "z")] for pt in p]
    err = sum(sum((m[i] - qq[i]) ** 2 for i in range(3)) for m, qq in zip(moved, q)) / len(shared)
    rec.update({"status": "ok", "n_pairs": len(shared), "rmsd_ca": err ** 0.5})
    return rec


def ab1_domain() -> dict[str, Any]:
    domain: set[int] = set()
    source = "missing"
    cache = ROOT / "data" / "cache" / "uniprot" / "P00519.json"
    payload = None
    if cache.exists():
        payload = _load(cache).get("payload")
        source = "cache"
    else:
        try:
            base, _ = pick_base("uniprot_rest")
            doc = fetch_uniprot(base, "P00519")
            payload = doc.get("payload")
            source = "uniprot_rest"
        except Exception as exc:  # noqa: BLE001
            source = f"unverified:{type(exc).__name__}"
    for feat in (payload or {}).get("features") or []:
        if str(feat.get("type") or "") != "Domain":
            continue
        text = str(feat.get("description") or "").lower()
        if "protein kinase" not in text:
            continue
        begin = ((feat.get("location") or {}).get("start") or {}).get("value")
        end = ((feat.get("location") or {}).get("end") or {}).get("value")
        if begin and end and int(end) - int(begin) < 400:
            domain.update(range(int(begin), int(end) + 1))
    full = _rmsd("P00519", "5mo4", "2fo0", None)
    restricted = _rmsd("P00519", "5mo4", "2fo0", domain or None)
    reading = "unaligned"
    if restricted.get("rmsd_ca") is not None and full.get("rmsd_ca") is not None and restricted["rmsd_ca"] < full["rmsd_ca"] - 1:
        reading = "different coverage; still unaligned" if restricted["rmsd_ca"] > 8 else "different coverage"
    out = {
        "retrieved_at": utc_now(),
        "domain_source": source,
        "n_domain_residues": len(domain),
        "domain_range": [min(domain), max(domain)] if domain else None,
        "full_length": full,
        "kinase_domain": restricted,
        "reading": reading,
        "note": "Full-length RMSD is kept. The domain row uses the UniProt Domain feature named Protein kinase, not the full chain.",
    }
    _write(RESULTS / "superposition_abl1_domain.json", out)
    return {"full": full.get("rmsd_ca"), "domain": restricted.get("rmsd_ca"), "n_domain": len(domain)}


def _thin(xs: np.ndarray, ys: np.ndarray, n: int = 48) -> list[dict[str, float]]:
    if len(xs) == 0:
        return []
    idx = np.linspace(0, len(xs) - 1, min(n, len(xs))).astype(int)
    return [{"x": float(xs[i]), "y": float(ys[i])} for i in idx]


def curves() -> dict[str, Any]:
    rows = [r for r in _load(RESULTS / "models" / "l1" / "rows.json") if r.get("split") == "test" and r.get("p_gbdt") is not None]
    y = np.array([int(r["y"]) for r in rows])
    p = np.array([float(r["p_gbdt"]) for r in rows])
    fpr, tpr, _ = roc_curve(y, p)
    rec, prec, _ = precision_recall_curve(y, p)
    payload = {"retrieved_at": utc_now(), "n": int(len(rows)), "source": "stored test p_gbdt", "roc": _thin(fpr, tpr), "pr": _thin(rec, prec)}
    _write(RESULTS / "l1_curves.json", payload)
    for path in (DEMO / "index.json", WEB_DEMO / "index.json"):
        if not path.exists():
            continue
        index = _load(path)
        block = dict(index.get("l1") or {})
        block["roc"] = payload["roc"]
        block["pr"] = payload["pr"]
        index["l1"] = block
        _write(path, index)
    return {"n": payload["n"], "roc_points": len(payload["roc"])}


def panel_250() -> dict[str, Any]:
    import gzip as _gz

    counts: dict[str, list[int]] = {}
    with _gz.open(RAW / "clinvar.vcf.gz", "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line[0] == "#":
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8 or len(fields[3]) != 1 or len(fields[4]) != 1:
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
            for symbol in geneinfo_symbols(info.get("GENEINFO", "")):
                bucket = counts.setdefault(symbol, [0, 0])
                bucket[label] += 1
    known = {g["symbol"]: g["uniprot"] for g in _load(CONFIG / "train_panel.json")["genes"]}
    ranked = sorted(counts, key=lambda s: min(counts[s]), reverse=True)
    chosen = [s for s in ranked if min(counts[s]) >= 5][:250]
    genes = [
        {
            "symbol": s,
            "uniprot": known.get(s),
            "n_pathogenic": counts[s][1],
            "n_benign": counts[s][0],
        }
        for s in chosen
    ]
    payload = {
        "retrieved_at": utc_now(),
        "rule": "ClinVar >=2 star missense, both classes, at least 5 each, ranked by the smaller class count",
        "n": len(genes),
        "n_with_uniprot": sum(1 for g in genes if g["uniprot"]),
        "genes": genes,
        "note": "UniProt is filled only when the accession is already in config/train_panel.json. Missing accessions are not invented. No structures were downloaded.",
    }
    _write(RESULTS / "gene_panel_250.json", payload)
    return {"n": len(genes), "with_uniprot": payload["n_with_uniprot"]}


def run() -> dict[str, Any]:
    ensure_dirs()
    summary = {
        "gold": enrich_gold(),
        "pockets": named_pockets(),
        "abl1": ab1_domain(),
        "curves": curves(),
        "panel": panel_250(),
    }
    print(json.dumps(summary, ensure_ascii=False), flush=True)
    return summary


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
