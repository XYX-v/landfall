"""Attach L3 experimental pairs and volume/GBDT predictions to demo gene JSON."""

from __future__ import annotations

import json
import pickle
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import FEATURE_C, parse_mutation  # noqa: E402
from landfall.structure_features import substitution_features as sub_feats  # noqa: E402
from pipeline.l3_feasibility import find_sqlite  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, DEMO, RESULTS, SLICES, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l3 import matrix  # noqa: E402

# Demo UniProt → mutations to show. BRAF is the frozen L3 target hold-out: GBDT off.
GENE_MUTS = {
    "BRAF": ("P15056", ["V600E"]),
    "EGFR": ("P00533", ["L858R", "T790M"]),
    "KRAS": ("P01116", ["G12C"]),
}
EXAMPLES = (("ABL1", "P00519", "T315I"), ("EGFR", "P00533", "T790M"))
MAX_EXPERIMENT = 12
MAX_PREDICTION = 4
TRAIN_ONLY_GBDT = True


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _mol_map(molregnos: list[int]) -> dict[int, dict[str, Any]]:
    sqlite = find_sqlite()
    if sqlite is None or not molregnos:
        return {}
    import sqlite3

    con = sqlite3.connect(f"file:{sqlite.as_posix()}?mode=ro", uri=True)
    out: dict[int, dict[str, Any]] = {}
    chunk = 400
    uniq = sorted(set(molregnos))
    for i in range(0, len(uniq), chunk):
        part = uniq[i : i + chunk]
        marks = ",".join("?" * len(part))
        for molregno, chembl_id, pref_name in con.execute(
            f"SELECT molregno, chembl_id, pref_name FROM molecule_dictionary WHERE molregno IN ({marks})",
            part,
        ):
            out[int(molregno)] = {"chembl_id": chembl_id, "pref_name": pref_name}
    con.close()
    return out


def _pick(rows: list[dict[str, Any]], n: int) -> list[dict[str, Any]]:
    pos = sorted([r for r in rows if int(r.get("y") or 0) == 1], key=lambda r: -abs(float(r.get("delta_pchembl") or 0)))
    neg = sorted([r for r in rows if int(r.get("y") or 0) == 0], key=lambda r: -abs(float(r.get("delta_pchembl") or 0)))
    n_pos = min(len(pos), max(3, n // 3))
    chosen = pos[:n_pos] + neg[: max(0, n - n_pos)]
    return chosen[:n]


def _volume(row: dict[str, Any]) -> float | None:
    val = row.get("delta_volume")
    if val is None:
        subs = parse_mutation(row.get("mutation"))
        if not subs:
            return None
        val = sub_feats(subs[0]["wt"], subs[0]["mut"]).get("delta_volume")
    if val is None:
        return None
    return abs(float(val))


def _impact(
    row: dict[str, Any],
    mol: dict[str, Any],
    *,
    source: str,
    p_gbdt: float | None,
    split: str,
) -> dict[str, Any]:
    vol = _volume(row)
    wt = row.get("wt_pchembl")
    mut = row.get("mutant_pchembl")
    delta = row.get("delta_pchembl")
    y = row.get("y")
    return {
        "chembl_id": mol.get("chembl_id"),
        "pref_name": mol.get("pref_name"),
        "molregno": row.get("molregno"),
        "mutation": row.get("mutation"),
        "standard_type": row.get("standard_type"),
        "wt_pchembl": None if wt is None else round(float(wt), 3),
        "mut_pchembl": None if mut is None else round(float(mut), 3),
        "delta_pchembl": None if delta is None else round(float(delta), 3),
        "y": None if y is None else int(y),
        "abs_delta_volume": None if vol is None else round(float(vol), 2),
        "p_gbdt": None if p_gbdt is None else round(float(p_gbdt), 4),
        "source": source,
        "split": split,
        "predictor": "gbdt" if p_gbdt is not None else "volume",
    }


def _score_gbdt(clf: Any, rows: list[dict[str, Any]]) -> list[float | None]:
    if clf is None or not rows:
        return [None] * len(rows)
    pred = clf.predict_proba(matrix(rows, FEATURE_C))[:, 1]
    return [float(p) for p in pred]


def _train_accessions() -> set[str]:
    path = RESULTS / "models" / "l3" / "rows_target.json"
    if not path.exists():
        return set()
    rows = _load(path)
    return {str(r["accession"]) for r in rows if r.get("split") == "train"}


def apply_l3(index: dict[str, Any] | None = None, *, copy_web: bool = True) -> dict[str, Any]:
    ensure_dirs()
    pairs_path = SLICES / "l3" / "pairs.json"
    if not pairs_path.exists():
        return {"status": "blocked", "reason": "no pairs.json"}
    all_pairs = _load(pairs_path)
    by_acc_mut: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in all_pairs:
        by_acc_mut[(str(row.get("accession")), str(row.get("mutation")))].append(row)
    train_acc = _train_accessions()
    gbdt_path = RESULTS / "models" / "l3" / "gbdt.pkl"
    clf = pickle.load(gbdt_path.open("rb")) if gbdt_path.exists() else None
    metrics = _load(RESULTS / "models" / "l3" / "metrics.json") if (RESULTS / "models" / "l3" / "metrics.json").exists() else {}
    wanted_mols: list[int] = []
    selected: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for _symbol, (acc, muts) in GENE_MUTS.items():
        for mut in muts:
            picked = _pick(by_acc_mut.get((acc, mut), []), MAX_EXPERIMENT)
            selected[(acc, mut)] = picked
            wanted_mols.extend(int(r["molregno"]) for r in picked if r.get("molregno") is not None)
    example_rows: list[dict[str, Any]] = []
    for symbol, acc, mut in EXAMPLES:
        picked = _pick(by_acc_mut.get((acc, mut), []), MAX_EXPERIMENT)
        selected.setdefault((acc, mut), picked)
        wanted_mols.extend(int(r["molregno"]) for r in picked if r.get("molregno") is not None)
    mols = _mol_map(wanted_mols)
    genes_cfg = json.loads((CONFIG / "genes.json").read_text(encoding="utf-8"))
    attached = []
    for gene in genes_cfg["demo_genes"]:
        symbol = gene["symbol"]
        acc, muts = GENE_MUTS[symbol]
        split = "train" if acc in train_acc else "test"
        use_gbdt = bool(clf is not None and (not TRAIN_ONLY_GBDT or acc in train_acc))
        path = DEMO / "genes" / f"{symbol}.json"
        if not path.exists():
            continue
        doc = _load(path)
        impacts: list[dict[str, Any]] = []
        for mut in muts:
            rows = selected.get((acc, mut), [])
            scores = _score_gbdt(clf, rows) if use_gbdt else [None] * len(rows)
            for row, p in zip(rows, scores):
                mol = mols.get(int(row["molregno"]), {})
                impacts.append(_impact(row, mol, source="experiment", p_gbdt=p, split=split))
            paired_ids = {mols.get(int(r["molregno"]), {}).get("chembl_id") for r in rows}
            extras = 0
            for act in (doc.get("chembl") or {}).get("activities") or []:
                if extras >= MAX_PREDICTION:
                    break
                if act.get("mutation"):
                    continue
                cid = act.get("chembl_id")
                if not cid or cid in paired_ids:
                    continue
                proto = dict(rows[0]) if rows else {"mutation": mut, "delta_volume": None}
                proto = {
                    **proto,
                    "molregno": None,
                    "wt_pchembl": act.get("pchembl"),
                    "mutant_pchembl": None,
                    "delta_pchembl": None,
                    "y": None,
                    "standard_type": act.get("standard_type"),
                    "mutation": mut,
                }
                if not rows:
                    subs = parse_mutation(mut)
                    if subs:
                        proto["delta_volume"] = sub_feats(subs[0]["wt"], subs[0]["mut"]).get("delta_volume")
                impacts.append(
                    _impact(
                        proto,
                        {"chembl_id": cid, "pref_name": act.get("pref_name")},
                        source="prediction",
                        p_gbdt=None,
                        split=split,
                    )
                )
                extras += 1
        n_exp = sum(1 for r in impacts if r["source"] == "experiment")
        n_drop = sum(1 for r in impacts if r.get("y") == 1)
        l3_block = {
            "status": "ok",
            "model_version": metrics.get("model_version"),
            "data_version": metrics.get("data_version"),
            "git_commit": metrics.get("git_commit"),
            "split": split,
            "predictor": "gbdt" if use_gbdt else "volume",
            "n_impacts": len(impacts),
            "n_experiment": n_exp,
            "n_drop10": n_drop,
            "mutations": muts,
            "note": (
                "Experimental pairs are ChEMBL pChEMBL on the same document. "
                "GBDT is shown only for UniProt accessions that were in the L3 train split. "
                "Held-out targets use the volume rule only. Not for clinical use."
            ),
        }
        doc.setdefault("models", {})
        doc["models"]["l3"] = l3_block
        doc.setdefault("chembl", {})
        doc["chembl"]["impacts"] = impacts
        _write(path, doc)
        attached.append({"symbol": symbol, "split": split, "n_impacts": len(impacts), "n_experiment": n_exp})
    for symbol, acc, mut in EXAMPLES:
        split = "train" if acc in train_acc else "test"
        use_gbdt = bool(clf is not None and acc in train_acc)
        rows = selected.get((acc, mut), [])
        scores = _score_gbdt(clf, rows) if use_gbdt else [None] * len(rows)
        items = []
        for row, p in zip(rows, scores):
            mol = mols.get(int(row["molregno"]), {})
            items.append(_impact(row, mol, source="experiment", p_gbdt=p, split=split))
        example_rows.append(
            {
                "symbol": symbol,
                "accession": acc,
                "mutation": mut,
                "split": split,
                "n_pairs_all": len(by_acc_mut.get((acc, mut), [])),
                "n_pos_all": int(sum(int(r.get("y") or 0) for r in by_acc_mut.get((acc, mut), []))),
                "impacts": items,
            }
        )
    index_path = DEMO / "index.json"
    index = index if index is not None else (_load(index_path) if index_path.exists() else {})
    tgt = ((metrics.get("protocols") or {}).get("target_holdout") or {}).get("test") or {}
    scf = ((metrics.get("protocols") or {}).get("scaffold_holdout") or {}).get("test") or {}
    extract = metrics.get("extract") or {}
    counts = extract.get("counts") or {}
    index["l3"] = {
        "model_version": metrics.get("model_version"),
        "n_labelled": metrics.get("n_labelled"),
        "n_targets": counts.get("n_targets"),
        "n_scaffolds": counts.get("n_scaffolds"),
        "target_rule_auroc": (tgt.get("rule") or {}).get("auroc"),
        "target_rule_auprc": (tgt.get("rule") or {}).get("auprc"),
        "target_gbdt_auroc": (tgt.get("gbdt") or {}).get("auroc"),
        "target_gbdt_auprc": (tgt.get("gbdt") or {}).get("auprc"),
        "scaffold_gbdt_auroc": (scf.get("gbdt") or {}).get("auroc"),
        "scaffold_gbdt_auprc": (scf.get("gbdt") or {}).get("auprc"),
        "note": metrics.get("note"),
    }
    index["l3_examples"] = example_rows
    index["l3_gate"] = {
        "n_triplets": counts.get("n_pairs") or (index.get("l3_gate") or {}).get("n_triplets"),
        "result": "pass",
        "rule": extract.get("label") or (index.get("l3_gate") or {}).get("rule"),
    }
    index["models_attached_at"] = utc_now()
    _write(index_path, index)
    if copy_web:
        if WEB_DEMO.exists():
            shutil.copytree(DEMO, WEB_DEMO, dirs_exist_ok=True)
        else:
            shutil.copytree(DEMO, WEB_DEMO)
    summary = {"retrieved_at": utc_now(), "attached": attached, "n_examples": len(example_rows), "l3": index.get("l3")}
    (RESULTS / "l3_attached.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return summary


def run() -> dict[str, Any]:
    return apply_l3()


def main() -> int:
    print(json.dumps(run(), ensure_ascii=False, default=str), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
