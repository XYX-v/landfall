"""Train L2 ligand-binding residue predictors. fpocket/P2Rank stay external baselines."""

from __future__ import annotations

import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import conservation_method, per_site_conservation  # noqa: E402
from landfall.gnn import NodeNet, edges_to_tensors  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci, per_group_metrics, summarize_repeats  # noqa: E402
from landfall.pockets import experimental_pockets, pocket_center_hit, residue_overlap  # noqa: E402
from landfall.pocket_geometry import add_pocket_features, ligsite_grid_pockets  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    L2_NEIGHBOR_FEATURES,
    L2_TABLE_FEATURES,
    MAX_GEOMETRY_LEN,
    add_geometry,
    apply_rt,
    attach_conservation,
    cluster_sequences,
    kabsch,
    knn_edges,
    l2_neighbor_row,
    l2_node_vec,
    l2_table_row,
    read_ca_trace,
    sequence_from_trace,
    split_clusters,
)
from landfall.versioning import stamp  # noqa: E402
from pipeline.build_l2_panel import parse_sifts, run as build_l2_panel  # noqa: E402
from pipeline.extract_af_panel import ensure_af_models, l2_panel_config  # noqa: E402
from pipeline.fetch_structures import fetch_pdb_mmcif, fetch_pdbe_mapping, pdb_cif_bytes  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import DEMO, RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l1 import search_gbdt  # noqa: E402

import torch

L2_FEATURES = L2_TABLE_FEATURES
MAX_CIF_BYTES = 8 * 1024 * 1024
_SIFTS_MAP: dict[str, dict[str, Any]] | None = None


def _cfg() -> dict[str, Any]:
    cfg = json.loads((ROOT / "configs" / "l2_small.yaml").read_text(encoding="utf-8"))
    if "--version" in sys.argv:
        i = sys.argv.index("--version")
        if i + 1 < len(sys.argv):
            cfg["model_version"] = sys.argv[i + 1]
    return cfg


def _feature_cols(version: str) -> list[str]:
    cols = list(L2_TABLE_FEATURES)
    if "0.5" in (version or ""):
        cols = cols + list(L2_NEIGHBOR_FEATURES)
    return cols


def _is_05(version: str) -> bool:
    return "0.5" in (version or "")


def _residues_from_pockets(pockets: list[dict[str, Any]] | None) -> set[int]:
    pos: set[int] = set()
    for pocket in pockets or []:
        for row in pocket.get("residues") or []:
            if row.get("uniprot_pos") is not None:
                pos.add(int(row["uniprot_pos"]))
    return pos


def _load_tool_residues(symbols: list[str] | None = None) -> dict[str, dict[str, set[int]]]:
    """fpocket / P2Rank residue sets from demo JSON or cached slices. External baselines only."""
    out: dict[str, dict[str, set[int]]] = {}
    wanted = symbols or ["BRAF", "EGFR", "KRAS"]
    for symbol in wanted:
        rec: dict[str, set[int]] = {"fpocket": set(), "p2rank": set()}
        path = DEMO / "genes" / f"{symbol}.json"
        if path.exists():
            doc = json.loads(path.read_text(encoding="utf-8"))
            pred = (doc.get("structure") or {}).get("predicted") or {}
            rec["fpocket"] = _residues_from_pockets((pred.get("fpocket") or {}).get("pockets"))
            rec["p2rank"] = _residues_from_pockets((pred.get("p2rank") or {}).get("pockets"))
        out[symbol] = rec
    return out


def _fill_tools_from_slices(symbol: str, acc: str, rec: dict[str, set[int]]) -> dict[str, set[int]]:
    from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv

    if not rec.get("fpocket"):
        fp_dir = SLICES / "pockets" / f"{acc}_out"
        if fp_dir.exists():
            rec["fpocket"] = _residues_from_pockets(parse_fpocket_dir(fp_dir))
    if not rec.get("p2rank"):
        pr_dir = SLICES / "pockets" / "p2rank" / acc
        csv_hits = list(pr_dir.glob("*_predictions.csv")) if pr_dir.exists() else []
        if csv_hits:
            rec["p2rank"] = _residues_from_pockets(parse_p2rank_csv(csv_hits[0]))
    return rec


def _sifts_map() -> dict[str, dict[str, Any]]:
    global _SIFTS_MAP
    if _SIFTS_MAP is None:
        path = RAW / "pdb_chain_uniprot.tsv.gz"
        _SIFTS_MAP = parse_sifts(path) if path.exists() else {}
    return _SIFTS_MAP


def _labels_from_cif(path: Path, accession: str, atoms: list | None = None) -> dict[str, Any]:
    from landfall.mmcif import read_atoms

    atoms = atoms if atoms is not None else read_atoms(path)
    pockets = experimental_pockets(
        path,
        mutation_uniprot=None,
        uniprot_acc=accession,
        max_residues=None,
        druglike=True,
        atoms=atoms,
        load_names=False,
    )
    positives: dict[str, set[int]] = {"ligand": set(), "cofactor": set(), "all": set()}
    for pocket in pockets.get("pockets") or []:
        kind = pocket.get("kind") or "ligand"
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            acc = row.get("uniprot_acc")
            if pos is None:
                continue
            if acc and accession not in str(acc):
                continue
            positives["all"].add(int(pos))
            bucket = "cofactor" if kind == "cofactor" else "ligand"
            positives[bucket].add(int(pos))
    construct: set[int] = set()
    for atom in atoms:
        if atom.group != "ATOM" or atom.sifts_num is None:
            continue
        if atom.sifts_acc and accession not in str(atom.sifts_acc):
            continue
        construct.add(int(atom.sifts_num))
    return {
        "positives": {k: sorted(v) for k, v in positives.items()},
        "construct": sorted(construct),
        "n_pockets": pockets.get("n_ligand_groups"),
        "has_ligand": bool(positives["all"]),
        "atoms": atoms,
        "pockets": pockets,
        "n_polymer_atoms": pockets.get("n_polymer_atoms") or 0,
    }


def _local_pdb_ids() -> set[str]:
    out: set[str] = set()
    folder = RAW / "pdb"
    if not folder.exists():
        return out
    for path in folder.glob("*.cif"):
        name = path.name.lower().replace("_updated.cif", "").replace(".cif", "")
        if len(name) == 4:
            out.add(name)
    return out


def _cif_path(pdb_id: str) -> Path | None:
    folder = RAW / "pdb"
    updated = folder / f"{pdb_id}_updated.cif"
    plain = folder / f"{pdb_id}.cif"
    if updated.exists() and updated.stat().st_size > 0:
        return updated
    if plain.exists() and plain.stat().st_size > 0:
        return plain
    return None


def _ranked_pdbs(accession: str, preferred: list[str] | None = None) -> list[str]:
    """Local SIFTS PDBs first (smallest CIF), then panel preferred, then remaining SIFTS."""
    local_first = {"P15056": ["1uwh"], "P00533": ["4wd5"], "P01116": ["7kyz"]}
    sifts_pdbs = dict((_sifts_map().get(accession) or {}).get("pdbs") or {})
    local_sifts: list[tuple[int, str]] = []
    for pdb_id in sifts_pdbs:
        path = _cif_path(str(pdb_id).lower())
        if path is None:
            continue
        size = path.stat().st_size
        if size > MAX_CIF_BYTES:
            continue
        local_sifts.append((size, str(pdb_id).lower()))
    local_sifts.sort()
    ordered: list[str] = []
    seen: set[str] = set()

    def add(pdb_id: str) -> None:
        key = str(pdb_id).lower()
        if key in seen or len(key) != 4:
            return
        ordered.append(key)
        seen.add(key)

    for pdb_id in local_first.get(accession, []):
        add(pdb_id)
    for _size, pdb_id in local_sifts:
        add(pdb_id)
    for pdb_id in preferred or []:
        add(pdb_id)
    for pdb_id, _cover in sorted(sifts_pdbs.items(), key=lambda kv: -int(kv[1])):
        add(pdb_id)
    if not ordered:
        mapping = fetch_pdbe_mapping(accession)
        spans = mapping.get("spans") or []
        ranked: dict[str, int] = {}
        for span in spans:
            pdb_id = getattr(span, "pdb_id", None) or (span.get("pdb_id") if isinstance(span, dict) else None)
            unp_start = getattr(span, "unp_start", None) if not isinstance(span, dict) else span.get("unp_start")
            unp_end = getattr(span, "unp_end", None) if not isinstance(span, dict) else span.get("unp_end")
            if not pdb_id or unp_start is None or unp_end is None:
                continue
            ranked[str(pdb_id).lower()] = max(ranked.get(str(pdb_id).lower(), 0), int(unp_end) - int(unp_start) + 1)
        for pdb_id, _cover in sorted(ranked.items(), key=lambda kv: -kv[1]):
            add(pdb_id)
    return ordered


def _ligand_centers_af(cif_path: Path, accession: str, af_trace: list[dict[str, Any]], parsed: dict[str, Any]) -> list[dict[str, Any]]:
    from landfall.mmcif import read_atoms

    atoms = parsed.get("atoms") or read_atoms(cif_path)
    p_pts: list[list[float]] = []
    q_pts: list[list[float]] = []
    af_by = {int(t["pos"]): t for t in af_trace}
    for atom in atoms:
        if atom.group != "ATOM" or atom.atom_id.strip() != "CA":
            continue
        if atom.sifts_num is None:
            continue
        if atom.sifts_acc and accession not in str(atom.sifts_acc):
            continue
        af = af_by.get(int(atom.sifts_num))
        if af is None:
            continue
        p_pts.append([atom.x, atom.y, atom.z])
        q_pts.append([af["x"], af["y"], af["z"]])
    rt = kabsch(p_pts, q_pts)
    centers: list[dict[str, Any]] = []
    pockets = parsed.get("pockets") or experimental_pockets(
        cif_path,
        mutation_uniprot=None,
        uniprot_acc=accession,
        max_residues=None,
        druglike=True,
        atoms=atoms,
        load_names=False,
    )
    for pocket in pockets.get("pockets") or []:
        kind = pocket.get("kind") or "ligand"
        c = pocket.get("center")
        mapped = None
        if c and rt is not None:
            mapped = apply_rt([c["x"], c["y"], c["z"]], rt[0], rt[1])
        else:
            pos = [
                int(r["uniprot_pos"])
                for r in pocket.get("residues") or []
                if r.get("uniprot_pos") is not None and (not r.get("uniprot_acc") or accession in str(r.get("uniprot_acc")))
            ]
            xs = [af_by[p]["x"] for p in pos if p in af_by]
            if xs:
                mapped = {
                    "x": sum(xs) / len(xs),
                    "y": sum(af_by[p]["y"] for p in pos if p in af_by) / len(xs),
                    "z": sum(af_by[p]["z"] for p in pos if p in af_by) / len(xs),
                }
        if mapped:
            centers.append({**mapped, "kind": kind, "comp_id": pocket.get("comp_id")})
    return centers


def pick_ligand_structure(
    accession: str,
    *,
    max_attempts: int,
    af_trace: list[dict[str, Any]] | None = None,
    max_keep: int | None = None,
    preferred_pdbs: list[str] | None = None,
) -> dict[str, Any]:
    """Union of drug-like / organic-cofactor contacts across several PDBs for one UniProt."""
    keep_n = int(max_keep or max(1, min(int(max_attempts), 3)))
    attempts: list[dict[str, Any]] = []
    union = {"ligand": set(), "cofactor": set(), "all": set()}
    construct: set[int] = set()
    kept: list[dict[str, Any]] = []
    centers: list[dict[str, Any]] = []
    ranked = _ranked_pdbs(accession, preferred_pdbs)
    for pdb_id in ranked[: max(int(max_attempts), keep_n)]:
        rec: dict[str, Any] = {"pdb_id": pdb_id}
        attempts.append(rec)
        try:
            local = _cif_path(pdb_id)
            size = local.stat().st_size if local is not None else pdb_cif_bytes(pdb_id)
            if size is not None and int(size) > MAX_CIF_BYTES:
                rec["ok"] = False
                rec["skip"] = "cif_too_large"
                rec["bytes"] = int(size)
                continue
            got = fetch_pdb_mmcif(pdb_id)
            rec["ok"] = bool(got.get("ok"))
            rec["path"] = got.get("path")
            rec["reused"] = got.get("reused") or local is not None
            if not got.get("ok"):
                rec["skip"] = "fetch_failed"
                continue
            path = Path(got["path"])
            if not path.exists():
                rec["skip"] = "missing_path"
                rec["ok"] = False
                continue
            if path.stat().st_size > MAX_CIF_BYTES:
                rec["skip"] = "cif_too_large"
                rec["ok"] = False
                continue
            parsed = _labels_from_cif(path, accession)
            rec["n_pockets"] = parsed.get("n_pockets")
            rec["n_pos"] = len((parsed.get("positives") or {}).get("all") or [])
            rec["n_polymer"] = parsed.get("n_polymer_atoms")
            if not parsed.get("has_ligand"):
                rec["skip"] = "no_mapped_ligand"
                continue
            pos = parsed.get("positives") or {}
            for key in ("ligand", "cofactor", "all"):
                union[key].update(int(x) for x in pos.get(key) or [])
            construct.update(int(x) for x in parsed.get("construct") or [])
            if af_trace:
                try:
                    centers.extend(_ligand_centers_af(path, accession, af_trace, parsed))
                except Exception as exc:  # noqa: BLE001
                    rec["center_error"] = f"{type(exc).__name__}: {exc}"
            parsed.pop("atoms", None)
            parsed.pop("pockets", None)
            kept.append({"pdb_id": pdb_id, "path": str(path), "n_pos": len(pos.get("all") or []), "n_pockets": parsed.get("n_pockets")})
            if len(kept) >= keep_n:
                break
        except Exception as exc:  # noqa: BLE001
            rec["ok"] = False
            rec["skip"] = f"{type(exc).__name__}: {exc}"
            continue
    if not kept:
        return {"ok": False, "attempts": attempts, "positives": {"all": [], "ligand": [], "cofactor": []}, "construct": [], "schema": "druglike-v1"}
    return {
        "ok": True,
        "schema": "druglike-v1",
        "pdb_id": kept[0]["pdb_id"],
        "pdb_ids": [k["pdb_id"] for k in kept],
        "path": kept[0]["path"],
        "kept": kept,
        "attempts": attempts,
        "positives": {k: sorted(v) for k, v in union.items()},
        "construct": sorted(construct),
        "ligand_centers_af": centers,
        "n_pockets": sum(k.get("n_pockets") or 0 for k in kept),
        "has_ligand": bool(union["all"]),
    }


def _set(doc: dict[str, Any], *keys: str) -> set[int]:
    cur: Any = doc
    for key in keys:
        if not isinstance(cur, dict):
            cur = None
            break
        cur = cur.get(key)
    if cur is None and len(keys) == 1:
        cur = doc.get(keys[0])
    return {int(x) for x in (cur or [])}


def residue_rows(symbol: str, acc: str, trace: list[dict[str, Any]], label_doc: dict[str, Any], tools: dict[str, set[int]]) -> list[dict[str, Any]]:
    positives = _set(label_doc, "positives", "all") or _set(label_doc, "positive_positions")
    ligand = _set(label_doc, "positives", "ligand") or _set(label_doc, "ligand_positions")
    cofactor = _set(label_doc, "positives", "cofactor") or _set(label_doc, "cofactor_positions")
    construct = _set(label_doc, "construct")
    if not construct and positives:
        construct = {int(atom["pos"]) for atom in trace}
    if not construct:
        return []
    rows = []
    for atom in trace:
        pos = int(atom["pos"])
        if pos not in construct:
            continue
        aa = atom.get("aa") or "X"
        row = {
            "symbol": symbol,
            "uniprot": acc,
            "protein_pos": pos,
            "aa": aa,
            "y": 1 if pos in positives else 0,
            "ligand_type": "ligand" if pos in ligand else "cofactor" if pos in cofactor else "none",
            "b1_fpocket": 1.0 if pos in tools.get("fpocket", set()) else 0.0,
            "b1_p2rank": 1.0 if pos in tools.get("p2rank", set()) else 0.0,
            "has_fpocket": 1.0 if tools.get("fpocket") else 0.0,
            "has_p2rank": 1.0 if tools.get("p2rank") else 0.0,
        }
        row.update(l2_table_row(atom))
        row.update(l2_neighbor_row(atom))
        for name in ("sasa", "ligsite", "burial", "pocketness", "hemisphere"):
            row[name] = atom.get(name)
        rows.append(row)
    return rows


def cluster_pockets(
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    threshold: float,
    center_mode: str = "mean",
) -> list[dict[str, Any]]:
    by_pos = {int(t["pos"]): t for t in trace}
    seeds = sorted((p for p, s in scores.items() if s >= threshold), key=lambda p: -scores[p])
    pockets: list[list[int]] = []
    for pos in seeds:
        atom = by_pos.get(pos)
        if atom is None:
            continue
        placed = False
        for group in pockets:
            if any(
                (atom["x"] - by_pos[q]["x"]) ** 2 + (atom["y"] - by_pos[q]["y"]) ** 2 + (atom["z"] - by_pos[q]["z"]) ** 2
                <= 36.0
                for q in group
                if q in by_pos
            ):
                group.append(pos)
                placed = True
                break
        if not placed:
            pockets.append([pos])
    out = []
    for i, group in enumerate(pockets, start=1):
        uniq = sorted(set(group))
        mean = float(np.mean([scores[p] for p in uniq]))
        residues = [{"uniprot_pos": p, "comp": by_pos.get(p, {}).get("comp")} for p in uniq]
        center = _pocket_center(by_pos, scores, uniq, center_mode)
        out.append(
            {
                "source": "landfall",
                "id": f"landfall_{i}",
                "score": round(mean, 4),
                "probability": round(mean, 4),
                "n_residues": len(uniq),
                "residues": residues[:80],
                "center": center,
            }
        )
    out.sort(key=lambda r: -(r["score"] or 0))
    return out


def _pocket_center(
    by_pos: dict[int, dict[str, Any]],
    scores: dict[int, float],
    uniq: list[int],
    center_mode: str,
) -> dict[str, float] | None:
    pts = [p for p in uniq if p in by_pos]
    if not pts:
        return None
    if center_mode == "argmax":
        best = max(pts, key=lambda p: scores.get(p, 0.0))
        atom = by_pos[best]
        return {"x": round(float(atom["x"]), 3), "y": round(float(atom["y"]), 3), "z": round(float(atom["z"]), 3)}
    xs, ys, zs, ws = [], [], [], []
    for p in pts:
        atom = by_pos[p]
        w = float(scores.get(p, 0.0)) if center_mode == "weighted" else 1.0
        if center_mode == "weighted":
            w = max(w, 1e-6)
        xs.append(float(atom["x"]) * w)
        ys.append(float(atom["y"]) * w)
        zs.append(float(atom["z"]) * w)
        ws.append(w)
    wsum = sum(ws) or 1.0
    return {"x": round(sum(xs) / wsum, 3), "y": round(sum(ys) / wsum, 3), "z": round(sum(zs) / wsum, 3)}


def pockets_from_scores(
    trace: list[dict[str, Any]],
    scores: dict[int, float],
    *,
    top_frac: float,
    min_res: int = 12,
    center_mode: str = "mean",
    min_sasa: float | None = None,
) -> list[dict[str, Any]]:
    if not scores:
        return []
    use = scores
    if min_sasa is not None:
        by_pos = {int(t["pos"]): t for t in trace}
        use = {p: s for p, s in scores.items() if float((by_pos.get(p) or {}).get("sasa") or 0.0) >= min_sasa}
        if not use:
            use = scores
    n = max(min_res, int(round(len(use) * top_frac)))
    n = min(n, len(use))
    top = sorted(use, key=lambda p: -use[p])[:n]
    thresh = min(use[p] for p in top)
    return cluster_pockets(trace, use, threshold=thresh, center_mode=center_mode)


def _protein_graph(symbol: str, rows: list[dict[str, Any]], traces: dict[str, list], cfg: dict[str, Any]) -> dict[str, Any] | None:
    trace = traces.get(symbol) or []
    if len(trace) < 12 or len(trace) > int(cfg.get("max_gnn_residues") or 1200):
        return None
    pos_to_idx = {int(t["pos"]): i for i, t in enumerate(trace)}
    mask = []
    y = np.zeros(len(trace), dtype=np.float32)
    for row in rows:
        idx = pos_to_idx.get(int(row["protein_pos"]))
        if idx is None:
            continue
        mask.append(idx)
        y[idx] = float(row["y"])
    if len(mask) < 8:
        return None
    x = np.asarray([l2_node_vec(a) for a in trace], dtype=np.float32)
    w = np.ones(len(trace), dtype=np.float32)
    for atom in trace:
        if atom.get("plddt_low"):
            w[pos_to_idx[int(atom["pos"])]] = 0.3
    edges, dist = knn_edges(trace, k=int(cfg["knn"]))
    return {"x": x, "y": y, "w": w, "mask": np.asarray(mask, dtype=np.int64), "edges": edges, "dist": dist, "symbol": symbol}


def train_node_gnn(train_rows: list[dict[str, Any]], traces: dict[str, list], cfg: dict[str, Any], *, seed: int):
    device = torch.device("cpu")
    torch.manual_seed(seed)
    by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in train_rows:
        by_gene[row["symbol"]].append(row)
    graphs = [g for g in (_protein_graph(sym, rows, traces, cfg) for sym, rows in by_gene.items()) if g]
    cap = int(cfg.get("gnn_max_proteins") or 80)
    if len(graphs) > cap:
        import random as _random

        rng = _random.Random(seed)
        rng.shuffle(graphs)
        graphs = graphs[:cap]
    if len(graphs) < 2:
        return None
    val_graphs = []
    if len(graphs) >= 4:
        val_graphs = [graphs[-1]]
        graphs = graphs[:-1]
    n_in = graphs[0]["x"].shape[1]
    model = NodeNet(
        n_in=n_in,
        hidden=int(cfg["hidden"]),
        dropout=float(cfg["dropout"]),
        n_layers=int(cfg.get("gnn_layers") or 3),
    )
    opt = torch.optim.Adam(model.parameters(), lr=float(cfg["gnn_lr"]), weight_decay=1e-4)
    n_pos = sum(float(g["y"][g["mask"]].sum()) for g in graphs)
    n_lab = sum(int(g["mask"].size) for g in graphs)
    pos_weight = torch.tensor([(n_lab - n_pos) / max(n_pos, 1.0)])
    bce = torch.nn.BCEWithLogitsLoss(pos_weight=pos_weight, reduction="none")
    patience = int(cfg.get("gnn_patience") or 10)
    best_state = None
    best_score = -1.0
    bad = 0
    for _epoch in range(int(cfg["gnn_epochs"])):
        model.train()
        opt.zero_grad()
        loss = 0.0
        k = 0
        for g in graphs:
            x = torch.tensor(g["x"], dtype=torch.float32)
            src, dst, ed = edges_to_tensors(g["edges"], g["dist"], device)
            logit = model(x, src, dst, ed)
            mask = torch.tensor(g["mask"], dtype=torch.long)
            y = torch.tensor(g["y"][g["mask"]], dtype=torch.float32)
            w = torch.tensor(g["w"][g["mask"]], dtype=torch.float32)
            loss = loss + (bce(logit[mask], y) * w).mean()
            k += 1
        if k:
            (loss / k).backward()
            opt.step()
        if val_graphs:
            model.eval()
            with torch.no_grad():
                ys = []
                ps = []
                for g in val_graphs:
                    x = torch.tensor(g["x"], dtype=torch.float32)
                    src, dst, ed = edges_to_tensors(g["edges"], g["dist"], device)
                    logit = model(x, src, dst, ed)
                    mask = g["mask"]
                    ys.extend(g["y"][mask].tolist())
                    ps.extend(torch.sigmoid(logit[torch.tensor(mask, dtype=torch.long)]).cpu().tolist())
            rec = auroc_auprc(ys, ps)
            score = -1.0 if rec.get("auprc") is None else float(rec["auprc"])
            if score > best_score:
                best_score = score
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                bad = 0
            else:
                bad += 1
                if bad >= patience:
                    break
    if best_state is not None:
        model.load_state_dict(best_state)
    model._landfall_n_in = n_in  # noqa: SLF001
    return model


@torch.no_grad()
def predict_node_gnn(model, symbol: str, rows: list[dict[str, Any]], traces: dict[str, list], cfg: dict[str, Any]) -> list[float | None]:
    if model is None:
        return [None] * len(rows)
    model.eval()
    trace = traces.get(symbol) or []
    pos_index = {int(t["pos"]): i for i, t in enumerate(trace)}
    if len(trace) < 12:
        return [None] * len(rows)
    x = np.asarray([l2_node_vec(a) for a in trace], dtype=np.float32)
    edges, dist = knn_edges(trace, k=int(cfg["knn"]))
    src, dst, ed = edges_to_tensors(edges, dist, torch.device("cpu"))
    logit = model(torch.tensor(x, dtype=torch.float32), src, dst, ed)
    prob = torch.sigmoid(logit).cpu().numpy()
    out: list[float | None] = []
    for row in rows:
        idx = pos_index.get(int(row["protein_pos"]))
        out.append(None if idx is None else float(prob[idx]))
    return out


def matrix(rows: list[dict[str, Any]], cols: list[str]) -> np.ndarray:
    x = np.full((len(rows), len(cols)), np.nan, dtype=float)
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            val = row.get(col)
            if val is None:
                continue
            try:
                x[i, j] = float(val)
            except (TypeError, ValueError):
                continue
    return x


def write_card(metrics: dict[str, Any], path: Path) -> None:
    t = metrics.get("test") or {}
    lines = [
        "# Model card L2 — ligand-binding residue prediction",
        "",
        f"- model_version: `{metrics.get('model_version')}`",
        f"- data_version: `{metrics.get('data_version')}`",
        f"- git_commit: `{metrics.get('git_commit')}`",
        f"- config: `configs/l2_small.yaml`",
        f"- trained_at: {metrics.get('retrieved_at')}",
        "",
        "## Task",
        "On AlphaFold models (no ligand in the input), predict which UniProt residues contact a small molecule. Labels are experimental PDB drug-like / organic-cofactor atoms within 5 Å, SIFTS-mapped. Sugars, metals, and crystallisation artifacts are excluded.",
        "",
        "## Split",
        "Sequence-cluster hold-out. All residues of one UniProt stay on one side. Same as L1 clustering threshold.",
        json.dumps(metrics.get("split") or {}, indent=2, ensure_ascii=False),
        "",
        "## Test (once)",
        json.dumps(t, indent=2, ensure_ascii=False, default=str),
        "",
        "## Labels",
        "Positives are the union of residues within 5 Å of a drug-like ligand or organic cofactor across multiple SIFTS-mapped PDBs for the same UniProt. Sugars, metals, and crystallisation artifacts are excluded.",
        json.dumps(metrics.get("label_summary") or {}, indent=2, ensure_ascii=False),
        "",
        "## Conservation",
        json.dumps(metrics.get("conservation") or {}, indent=2, ensure_ascii=False),
        "",
        "## External baselines",
        "fpocket and P2Rank are tool outputs, never Landfall features. Comparison uses the same test proteins where residue sets exist.",
        "",
        "## Limits",
        "If GBDT still trails P2Rank after the union labels, that is reported as-is. Test metrics are from one cluster hold-out.",
        "",
        "Research/teaching only.",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def _java_home() -> Path | None:
    ascii_jre = Path("E:/jdk17-jre")
    if (ascii_jre / "bin" / "java.exe").exists():
        return ascii_jre
    vendor = ROOT / "vendor"
    for cand in (
        list(vendor.glob("jdk-17*"))
        + list(vendor.glob("jdk-*"))
        + list(vendor.glob("jre-*"))
        + list(vendor.glob("*/bin/java.exe"))
    ):
        if cand.name.lower() == "java.exe":
            return cand.parent.parent
        if (cand / "bin" / "java.exe").exists():
            return cand
    return None


def _run_p2rank_local(pdb: Path, out_dir: Path) -> dict[str, Any]:
    import os
    import subprocess

    prank_dir = Path("E:/p2rank_2.5.1")
    if not (prank_dir / "bin" / "p2rank.jar").exists():
        prank_dir = ROOT / "vendor" / "p2rank_2.5.1"
    java = _java_home()
    java_exe = (java / "bin" / "java.exe") if java is not None else None
    jar = prank_dir / "bin" / "p2rank.jar"
    if java_exe is None or not java_exe.exists() or not jar.exists():
        return {"ok": False, "error": "p2rank or jdk missing"}
    if out_dir.exists():
        import shutil

        shutil.rmtree(out_dir, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    tmp = Path("E:/landfall-tmp")
    tmp.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["JAVA_HOME"] = str(java)
    env["PATH"] = str(java / "bin") + os.pathsep + env.get("PATH", "")
    env["TMP"] = str(tmp)
    env["TEMP"] = str(tmp)
    classpath = f"{jar};{prank_dir / 'bin' / 'lib' / '*'}"
    proc = subprocess.run(
        [
            str(java_exe),
            f"-Djava.io.tmpdir={tmp}",
            f"-Duser.home={tmp}",
            "-Xmx2048m",
            "-cp",
            classpath,
            "cz.siret.prank.program.Main",
            "predict",
            "-f",
            str(pdb),
            "-o",
            str(out_dir),
        ],
        capture_output=True,
        text=True,
        timeout=300,
        cwd=str(tmp),
        env=env,
    )
    return {"ok": proc.returncode == 0, "returncode": proc.returncode, "stdout": (proc.stdout or "")[-600:], "stderr": (proc.stderr or "")[-600:]}


def _attach_tools_to_test(test: list[dict[str, Any]], traces: dict[str, list], af_paths: dict[str, str], cfg: dict[str, Any]) -> None:
    """Run P2Rank (local JDK) and fpocket (Docker if up) on test proteins. External baselines only."""
    from landfall.mmcif import read_atoms, write_pdb
    from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv
    from pipeline.predict_pockets import WORKDIR, _ensure_image, run_fpocket

    work = WORKDIR / "l2_test"
    work.mkdir(parents=True, exist_ok=True)
    fp_image = None
    try:
        import subprocess

        info = subprocess.run(["docker", "info"], capture_output=True, timeout=8)
        if info.returncode == 0:
            fp_image = _ensure_image(["fpocket/fpocket:latest", "ezequieljsosa/fpocket:latest"])
        else:
            print("  docker daemon down; skip fpocket", flush=True)
    except Exception as exc:  # noqa: BLE001
        print(f"  fpocket docker skipped: {exc}", flush=True)
    by_sym: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in test:
        by_sym[row["symbol"]].append(row)
    for symbol, rows in by_sym.items():
        acc = rows[0]["uniprot"]
        cif = Path(af_paths.get(acc) or "")
        if not cif.exists():
            continue
        pdb = work / f"{acc}.pdb"
        try:
            write_pdb(read_atoms(cif), pdb)
        except Exception as exc:  # noqa: BLE001
            print(f"  tool pdb fail {symbol}: {exc}", flush=True)
            continue
        rec = {"fpocket": set(), "p2rank": set()}
        pr_dir = work / "p2rank" / acc
        try:
            log = _run_p2rank_local(pdb, pr_dir)
            csvs = list(pr_dir.glob("*predictions.csv")) + list(pr_dir.glob("**/*predictions.csv"))
            if csvs:
                rec["p2rank"] = _residues_from_pockets(parse_p2rank_csv(csvs[0]))
            print(f"  p2rank {symbol} n={len(rec['p2rank'])} ok={log.get('ok')}", flush=True)
        except Exception as exc:  # noqa: BLE001
            print(f"  p2rank fail {symbol}: {exc}", flush=True)
        if fp_image:
            try:
                out_dir, log = run_fpocket(fp_image, pdb)
                if out_dir.exists():
                    rec["fpocket"] = _residues_from_pockets(parse_fpocket_dir(out_dir))
                print(f"  fpocket {symbol} n={len(rec['fpocket'])}", flush=True)
            except Exception as exc:  # noqa: BLE001
                print(f"  fpocket fail {symbol}: {exc}", flush=True)
        for row in rows:
            pos = int(row["protein_pos"])
            row["b1_fpocket"] = 1.0 if pos in rec["fpocket"] else 0.0
            row["b1_p2rank"] = 1.0 if pos in rec["p2rank"] else 0.0
            row["has_fpocket"] = 1.0 if rec["fpocket"] else 0.0
            row["has_p2rank"] = 1.0 if rec["p2rank"] else 0.0


def _feature_gate(train: list[dict[str, Any]]) -> dict[str, Any]:
    from sklearn.metrics import roc_auc_score

    y = np.array([r["y"] for r in train], dtype=int)
    gate: dict[str, Any] = {"n_train": len(train), "n_pos": int(y.sum())}
    feats = ["ligsite_z", "pocketness_z", "sasa_z", "hemisphere_z", "cleft_z", "burial_z", "win_ligsite_z"]
    for feat in feats:
        v = np.array([float(r[feat]) if r.get(feat) is not None else 0.0 for r in train], dtype=float)
        if 0 < int(y.sum()) < len(y):
            try:
                gate[feat] = float(roc_auc_score(y, v))
            except ValueError:
                gate[feat] = None
        else:
            gate[feat] = None
    return gate


def run() -> dict[str, Any]:
    ensure_dirs()
    cfg = _cfg()
    version = str(cfg.get("model_version") or "")
    feature_cols = _feature_cols(version)
    print(f"  model_version={version} n_features={len(feature_cols)}", flush=True)
    panel_path = ROOT / "config" / "l2_panel.json"
    if not panel_path.exists() or "--rebuild-panel" in sys.argv:
        print("== L2 panel ==", flush=True)
        build_l2_panel(max_proteins=int(cfg.get("max_proteins") or 400))
    panel = l2_panel_config()
    seed = int(cfg["seed"])
    accessions = [g["uniprot"] for g in panel["genes"]]
    print("== AF models ==", flush=True)
    tar = ROOT / "data" / "raw" / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models(accessions, tar_path=tar if tar.exists() else None)
    traces: dict[str, list] = {}
    seqs: dict[str, str] = {}
    af_paths: dict[str, str] = dict(af.get("paths") or {})
    max_len = int(cfg.get("max_residues") or MAX_GEOMETRY_LEN)
    for gene in panel["genes"]:
        path = Path(af_paths.get(gene["uniprot"], ""))
        if not path.exists():
            continue
        raw = read_ca_trace(path, keep_heavy=False)
        if len(raw) > max_len:
            print(f"  skip {gene['symbol']} {gene['uniprot']} L={len(raw)} > {max_len}", flush=True)
            continue
        print(f"  ca-geometry {gene['symbol']} L={len(raw)}", flush=True)
        tr = add_geometry(raw)
        traces[gene["symbol"]] = tr
        seqs[gene["symbol"]] = sequence_from_trace(tr)
    cluster_of = cluster_sequences(seqs, k=int(cfg["cluster_k"]), threshold=float(cfg["cluster_containment"]))
    print("== conservation ==", flush=True)
    evo_method = conservation_method()
    cons_docs = per_site_conservation(seqs, cluster_of, max_homologs=int(cfg.get("max_homologs") or 6))
    for symbol, rec in cons_docs.items():
        attach_conservation(traces.get(symbol) or [], rec.get("cons"), rec.get("wt_freq"))
    print(f"  method={evo_method.get('tool')} homolog_genes={sum(1 for r in cons_docs.values() if r.get('n_homologs'))}", flush=True)
    tools: dict[str, dict[str, set[int]]] = defaultdict(lambda: {"fpocket": set(), "p2rank": set()})
    labels = []
    all_rows: list[dict[str, Any]] = []
    saved = RESULTS / "l2_labels.json"
    saved_doc = json.loads(saved.read_text(encoding="utf-8")) if saved.exists() else {}
    saved_by = {
        g.get("uniprot"): g
        for g in saved_doc.get("genes") or []
        if g.get("schema") == "druglike-v1" and g.get("ok")
    }
    print("== experimental ligand labels ==", flush=True)
    pdb_lookup = {g["uniprot"]: g.get("pdb_ids") or [] for g in panel["genes"]}
    min_pos = int(cfg.get("min_positives") or 8)

    def _from_saved(gene: dict[str, Any]) -> dict[str, Any]:
        pos_all = gene.get("positive_positions") or (gene.get("positives") or {}).get("all") or []
        return {
            "ok": True,
            "schema": "druglike-v1",
            "pdb_id": gene.get("pdb_id"),
            "pdb_ids": gene.get("pdb_ids") or ([gene.get("pdb_id")] if gene.get("pdb_id") else []),
            "positives": {
                "all": pos_all,
                "ligand": gene.get("ligand_positions") or (gene.get("positives") or {}).get("ligand") or pos_all,
                "cofactor": gene.get("cofactor_positions") or (gene.get("positives") or {}).get("cofactor") or [],
            },
            "construct": gene.get("construct") or [],
            "ligand_centers_af": gene.get("ligand_centers_af") or [],
            "n_pockets": gene.get("n_pockets"),
            "kept": gene.get("kept"),
            "attempts": gene.get("attempts"),
            "symbol": gene.get("symbol"),
            "uniprot": gene.get("uniprot"),
        }

    def _dump_labels(rows_labels: list[dict[str, Any]]) -> None:
        label_doc = {
            "retrieved_at": utc_now(),
            "schema": "druglike-v1",
            "genes": [
                {
                    "symbol": d.get("symbol"),
                    "uniprot": d.get("uniprot"),
                    "ok": d.get("ok"),
                    "schema": "druglike-v1",
                    "pdb_id": d.get("pdb_id"),
                    "pdb_ids": d.get("pdb_ids") or ([d.get("pdb_id")] if d.get("pdb_id") else []),
                    "positive_positions": (d.get("positives") or {}).get("all") or d.get("positive_positions") or [],
                    "ligand_positions": (d.get("positives") or {}).get("ligand") or d.get("ligand_positions") or [],
                    "cofactor_positions": (d.get("positives") or {}).get("cofactor") or d.get("cofactor_positions") or [],
                    "construct": d.get("construct") or [],
                    "ligand_centers_af": d.get("ligand_centers_af") or [],
                    "n_pockets": d.get("n_pockets"),
                    "kept": d.get("kept"),
                    "attempts": d.get("attempts"),
                }
                for d in rows_labels
            ],
        }
        saved.write_text(json.dumps(label_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    for gene in panel["genes"]:
        symbol, acc = gene["symbol"], gene["uniprot"]
        if symbol not in traces:
            continue
        print(f"  {symbol} {acc}", flush=True)
        prev = saved_by.get(acc)
        if prev and "--refetch" not in sys.argv and (prev.get("positive_positions") or (prev.get("positives") or {}).get("all")):
            doc = _from_saved(prev)
            print(f"    reused pdb={doc.get('pdb_ids')} pos={len((doc.get('positives') or {}).get('all') or [])}", flush=True)
        else:
            try:
                doc = pick_ligand_structure(
                    acc,
                    max_attempts=int(cfg["max_pdb_attempts"]),
                    af_trace=traces[symbol],
                    max_keep=int(cfg.get("max_pdb_per_gene") or 2),
                    preferred_pdbs=pdb_lookup.get(acc) or [],
                )
            except Exception as exc:  # noqa: BLE001
                print(f"    fail {type(exc).__name__}: {exc}", flush=True)
                doc = {"ok": False, "error": f"{type(exc).__name__}: {exc}", "positives": {"all": []}, "construct": []}
            skips = [a for a in (doc.get("attempts") or []) if a.get("skip")]
            if skips and not doc.get("ok"):
                print(f"    skips={[{'pdb': a.get('pdb_id'), 'skip': a.get('skip')} for a in skips[:6]]}", flush=True)
        doc["symbol"] = symbol
        doc["uniprot"] = acc
        labels.append(doc)
        n_pos = len((doc.get("positives") or {}).get("all") or doc.get("positive_positions") or [])
        rows: list[dict[str, Any]] = []
        if doc.get("ok") and n_pos >= min_pos:
            af_path = Path(af_paths.get(acc) or "")
            if af_path.exists():
                try:
                    raw = read_ca_trace(af_path, keep_heavy=True)
                    tr = add_pocket_features(add_geometry(raw))
                    rec = cons_docs.get(symbol) or {}
                    attach_conservation(tr, rec.get("cons"), rec.get("wt_freq"))
                    traces[symbol] = tr
                except Exception as exc:  # noqa: BLE001
                    print(f"    pocket-geometry fail {type(exc).__name__}: {exc}", flush=True)
            rows = residue_rows(symbol, acc, traces[symbol], doc, tools.get(symbol) or {})
        print(f"    ok={doc.get('ok')} pdb={doc.get('pdb_ids') or doc.get('pdb_id')} n={len(rows)} pos={n_pos}", flush=True)
        if doc.get("ok") and n_pos >= min_pos and len(rows) >= 60:
            all_rows.extend(rows)
        if (not _is_05(version)) and len(labels) % 5 == 0:
            _dump_labels(labels)
    if not _is_05(version):
        _dump_labels(labels)
    keep_sym = {r["symbol"] for r in all_rows}
    traces = {k: v for k, v in traces.items() if k in keep_sym}
    # cluster_of already computed above
    split_of = split_clusters(cluster_of, test_fraction=float(cfg["test_cluster_fraction"]), seed=seed)
    for row in all_rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
        row["split"] = split_of.get(row["symbol"], "train")
    labelled_symbols = {r["symbol"] for r in all_rows}
    train = [r for r in all_rows if r["split"] == "train"]
    test = [r for r in all_rows if r["split"] == "test"]
    print(f"  rows train {len(train)} test {len(test)} labelled_genes {sorted(labelled_symbols)}", flush=True)
    print("== feature gate (train only) ==", flush=True)
    gate = _feature_gate(train) if train else {}
    if train and (gate.get("ligsite_z") is not None) and float(gate["ligsite_z"]) < 0.5:
        print("  invert ligsite/pocketness/win_ligsite using train AUROC < 0.5", flush=True)
        for row in all_rows:
            for key in ("ligsite_z", "pocketness_z", "win_ligsite_z"):
                if row.get(key) is not None:
                    row[key] = -float(row[key])
        gate["inverted"] = True
        gate["after_invert"] = _feature_gate(train)
    gate_path = RESULTS / ("l2_feature_gate_0.5.json" if _is_05(version) else "l2_feature_gate.json")
    gate_path.write_text(json.dumps(gate, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(gate, default=str), flush=True)
    print("== GBDT ==", flush=True)
    searched = search_gbdt(train, feature_cols, seed=seed) if train else {"model": None, "params": {}, "search": []}
    gbdt = searched.get("model")
    if gbdt is not None and train:
        y_tr = np.array([r["y"] for r in train], dtype=int)
        n_pos = max(int(y_tr.sum()), 1)
        n_neg = max(int(len(y_tr) - n_pos), 1)
        sw = np.where(y_tr == 1, n_neg / n_pos, 1.0)
        gbdt.fit(matrix(train, feature_cols), y_tr, sample_weight=sw)
    p_gbdt = gbdt.predict_proba(matrix(test, feature_cols))[:, 1] if gbdt is not None and test else np.array([])
    no_evo_cols = [c for c in feature_cols if c not in {"cons", "cons_missing", "wt_freq"}]
    fit_no_evo = search_gbdt(train, no_evo_cols, seed=seed) if train else {"model": None}
    pred_no_evo = (
        fit_no_evo["model"].predict_proba(matrix(test, no_evo_cols))[:, 1]
        if fit_no_evo.get("model") is not None and test
        else np.array([])
    )
    train_lig = [{**r, "y": 1 if r.get("ligand_type") == "ligand" else 0} for r in train]
    test_lig = [{**r, "y": 1 if r.get("ligand_type") == "ligand" else 0} for r in test]
    lig_model = search_gbdt(train_lig, feature_cols, seed=seed).get("model") if train_lig else None
    p_lig = lig_model.predict_proba(matrix(test_lig, feature_cols))[:, 1] if lig_model is not None and test_lig else np.array([])
    b0 = np.array(
        [float(r.get("pocketness_z") if r.get("pocketness_z") is not None else r.get("cleft_z") or 0.0) for r in test],
        dtype=float,
    )
    b0_cleft = np.array([float(r.get("cleft_z") if r.get("cleft_z") is not None else 0.0) for r in test], dtype=float)
    print("== external pocket tools on test ==", flush=True)
    if _is_05(version):
        print("  skip P2Rank/fpocket for 0.5; frozen external numbers stay in l2_external_baselines.json", flush=True)
    else:
        try:
            _attach_tools_to_test(test, traces, af_paths, cfg)
        except Exception as exc:  # noqa: BLE001
            print(f"  tools failed: {type(exc).__name__}: {exc}", flush=True)
    fp_idx = [i for i, r in enumerate(test) if r.get("has_fpocket")]
    pr_idx = [i for i, r in enumerate(test) if r.get("has_p2rank")]
    print("== GNN ==", flush=True)
    gnn = train_node_gnn(train, traces, cfg, seed=seed) if train else None

    def gnn_on(rows: list[dict[str, Any]]) -> list[float | None]:
        if gnn is None:
            return [None] * len(rows)
        by_sym: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for row in rows:
            by_sym[row["symbol"]].append(row)
        mapped: dict[tuple[str, int], float | None] = {}
        for symbol, group in by_sym.items():
            preds = predict_node_gnn(gnn, symbol, group, traces, cfg)
            for row, pred in zip(group, preds):
                mapped[(symbol, int(row["protein_pos"]))] = pred
        return [mapped.get((r["symbol"], int(r["protein_pos"]))) for r in rows]

    p_gnn = gnn_on(test)
    y_test = [r["y"] for r in test]
    for i, row in enumerate(test):
        row["p_gbdt"] = float(p_gbdt[i]) if i < len(p_gbdt) else None
        row["p_gnn"] = p_gnn[i] if i < len(p_gnn) else None
        row["p_b0"] = float(b0[i]) if i < len(b0) else None
    val_clusters = sorted({r["cluster"] for r in train})
    product = "B2_gbdt"
    inner_note = "default GBDT"
    if len(val_clusters) >= 2:
        hold = max(val_clusters, key=lambda c: (sum(1 for r in train if r["cluster"] == c), c))
        inner_train = [r for r in train if r["cluster"] != hold]
        inner_val = [r for r in train if r["cluster"] == hold]
        if inner_train and inner_val:
            inner_gbdt = search_gbdt(inner_train, feature_cols, seed=seed).get("model")
            inner_gnn = train_node_gnn(inner_train, traces, cfg, seed=seed)
            p_val = inner_gbdt.predict_proba(matrix(inner_val, feature_cols))[:, 1] if inner_gbdt is not None else []
            rec_c = auroc_auprc([r["y"] for r in inner_val], p_val)
            inner_preds: list[float | None] = [None] * len(inner_val)
            if inner_gnn is not None:
                by_sym: dict[str, list[int]] = defaultdict(list)
                for i, row in enumerate(inner_val):
                    by_sym[row["symbol"]].append(i)
                for symbol, idxs in by_sym.items():
                    group = [inner_val[i] for i in idxs]
                    preds = predict_node_gnn(inner_gnn, symbol, group, traces, cfg)
                    for i, pred in zip(idxs, preds):
                        inner_preds[i] = pred
            rec_g = auroc_auprc([r["y"] for r in inner_val], inner_preds)
            rec_b = auroc_auprc([r["y"] for r in inner_val], [r.get("pocketness_z") for r in inner_val])
            rec_cleft = auroc_auprc([r["y"] for r in inner_val], [r.get("cleft_z") for r in inner_val])
            ranked = sorted(
                [
                    ("B0_pocketness", rec_b.get("auprc") or 0.0),
                    ("B0_cleft", rec_cleft.get("auprc") or 0.0),
                    ("B2_gbdt", rec_c.get("auprc") or 0.0),
                    ("D_gnn", rec_g.get("auprc") or 0.0),
                ],
                key=lambda kv: -kv[1],
            )
            product = ranked[0][0]
            inner_note = json.dumps({"hold_cluster": hold, "ranked": ranked}, ensure_ascii=False)
            print(f"  inner val pick {product} {inner_note}", flush=True)
    used = {"B0_cleft": "p_b0", "B0_pocketness": "p_b0", "B2_gbdt": "p_gbdt", "D_gnn": "p_gnn"}[product]
    pocket_eval = []
    top_frac = float(cfg.get("top_frac") or 0.1)
    for symbol in sorted({r["symbol"] for r in test}):
        group = [r for r in test if r["symbol"] == symbol]
        scores = {int(r["protein_pos"]): float(r.get(used) or 0.0) for r in group if r.get(used) is not None}
        pockets = pockets_from_scores(traces[symbol], scores, top_frac=top_frac, center_mode="weighted" if _is_05(version) else "mean")
        experimental = {int(r["protein_pos"]) for r in group if r["y"] == 1}
        overlap = residue_overlap(pockets, experimental, top_n=int(cfg["top_n_pockets"]))
        ranked_pos = sorted(scores, key=lambda p: -scores[p])
        top20 = set(ranked_pos[:20])
        hit20 = len(top20 & experimental) / len(experimental) if experimental else None
        label_rec = next((d for d in labels if d.get("symbol") == symbol), {})
        centers = label_rec.get("ligand_centers_af") or []
        if _is_05(version):
            grid = ligsite_grid_pockets(traces.get(symbol) or [], top_n=int(cfg["top_n_pockets"]))
            center_hit = pocket_center_hit(grid, centers, radius=4.0, top_n=int(cfg["top_n_pockets"]))
            overlap = residue_overlap(grid, experimental, top_n=int(cfg["top_n_pockets"])) if experimental else overlap
        else:
            center_hit = pocket_center_hit(pockets, centers, radius=4.0, top_n=int(cfg["top_n_pockets"]))
        pocket_eval.append(
            {
                "symbol": symbol,
                "n_pred_pockets": len(pockets),
                "used": used,
                "top20_hit": None if hit20 is None else round(hit20, 6),
                "center_hit_4A": center_hit,
                **overlap,
            }
        )
    strata = {}
    for kind in ("ligand", "cofactor"):
        yy = [1 if r["ligand_type"] == kind else 0 for r in test]
        pp = [r.get(used) for r in test]
        strata[kind] = auroc_auprc(yy, pp)
    test_report = {
        "B0_pocketness": bootstrap_ci(y_test, b0, n_boot=int(cfg["bootstrap"]), seed=seed),
        "B0_cleft": bootstrap_ci(y_test, b0_cleft, n_boot=int(cfg["bootstrap"]), seed=seed),
        "B1_fpocket": bootstrap_ci(
            [test[i]["y"] for i in fp_idx],
            [test[i].get("b1_fpocket") for i in fp_idx],
            n_boot=int(cfg["bootstrap"]),
            seed=seed,
        ),
        "B1_p2rank": bootstrap_ci(
            [test[i]["y"] for i in pr_idx],
            [test[i].get("b1_p2rank") for i in pr_idx],
            n_boot=int(cfg["bootstrap"]),
            seed=seed,
        ),
        "B2_gbdt": bootstrap_ci(y_test, p_gbdt, n_boot=int(cfg["bootstrap"]), seed=seed),
        "D_gnn": bootstrap_ci(y_test, p_gnn, n_boot=int(cfg["bootstrap"]), seed=seed),
        "B2_gbdt_no_evo": auroc_auprc(y_test, pred_no_evo),
        "B2_gbdt_ligand_only": auroc_auprc([r["y"] for r in test_lig], p_lig),
        "product_model": product,
        "inner_val": inner_note,
        "pocket_recall": pocket_eval,
        "ligand_type_strata": strata,
        "per_gene_B2": per_group_metrics(
            [{**r, "p_gbdt": r.get("p_gbdt")} for r in test],
            score_key="p_gbdt",
        ),
        "tool_coverage": {
            "n_test_with_fpocket": len({test[i]["symbol"] for i in fp_idx}),
            "n_test_with_p2rank": len({test[i]["symbol"] for i in pr_idx}),
            "n_test_genes": len({r["symbol"] for r in test}),
        },
    }
    out_dir = RESULTS / "models" / ("l2-small-0.5" if _is_05(version) else "l2")
    out_dir.mkdir(parents=True, exist_ok=True)
    if gbdt is not None:
        pickle.dump(gbdt, (out_dir / "gbdt.pkl").open("wb"))
    if gnn is not None:
        torch.save(
            {
                "state_dict": gnn.state_dict(),
                "n_in": int(getattr(gnn, "_landfall_n_in", 0) or 0),
                "hidden": int(cfg["hidden"]),
                "dropout": float(cfg["dropout"]),
                "n_layers": int(cfg.get("gnn_layers") or 3),
            },
            out_dir / "gnn.pt",
        )
    if not _is_05(version):
        _dump_labels(labels)
    meta = stamp(ROOT, model_version=cfg["model_version"], data_paths=[ROOT / "config" / "l2_panel.json", RESULTS / "l2_labels.json"])
    payload = {
        "retrieved_at": utc_now(),
        **meta,
        "config": cfg,
        "n_residues": len(all_rows),
        "n_train": len(train),
        "n_test": len(test),
        "n_pos_train": sum(r["y"] for r in train),
        "n_pos_test": sum(r["y"] for r in test),
        "labelled_symbols": sorted(labelled_symbols),
        "features": feature_cols,
        "leakage": {
            "fpocket_in_B2": False,
            "p2rank_in_B2": False,
            "uniprot_overlap": sorted({r["uniprot"] for r in train} & {r["uniprot"] for r in test}),
        },
        "split": {
            "train_symbols": sorted({r["symbol"] for r in train}),
            "test_symbols": sorted({r["symbol"] for r in test}),
            "clusters": {c: sorted(s for s, cc in cluster_of.items() if cc == c) for c in sorted(set(cluster_of.values()))},
        },
        "search": {k: searched[k] for k in searched if k != "model"},
        "conservation": {
            **evo_method,
            "n_genes_with_homologs": sum(1 for r in cons_docs.values() if r.get("n_homologs")),
        },
        "label_summary": {
            "schema": "druglike-v1",
            "feature_gate": gate,
            "n_labelled_genes": len({d.get("symbol") for d in labels if d.get("ok")}),
            "n_pos_all": sum(r["y"] for r in all_rows),
            "n_pos_ligand": sum(1 for r in all_rows if r.get("ligand_type") == "ligand"),
            "n_pos_cofactor": sum(1 for r in all_rows if r.get("ligand_type") == "cofactor"),
            "n_pdb_used": sum(len(d.get("pdb_ids") or ([d.get("pdb_id")] if d.get("pdb_id") else [])) for d in labels),
        },
        "test": test_report,
        "note": "fpocket/P2Rank are external baselines, never features. Test reported once. Labels are drug-like/organic-cofactor multi-PDB unions.",
    }
    (out_dir / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    write_card(payload, ROOT / "docs" / ("model-card-L2-0.5.md" if _is_05(version) else "model-card-L2.md"))
    print(json.dumps({"n_train": len(train), "n_test": len(test), "B2": test_report["B2_gbdt"], "D": test_report["D_gnn"]}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
