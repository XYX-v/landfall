"""Train-only L3 geometry probe. Never scores the frozen 55 test accessions."""

from __future__ import annotations

import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import (  # noqa: E402
    FEATURE_MUT_GEOM,
    GEOM_FEATURES,
    MUT_FEATURES,
    mean_geom_features,
    parse_mutation,
    site_geom_features,
)
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402

GATE_AUPRC = 0.03
GBDT_PARAMS = {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120, "seed": 20261120}


def matrix(rows: list[dict[str, Any]], cols: list[str]) -> np.ndarray:
    x = np.full((len(rows), len(cols)), np.nan, dtype=float)
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            val = row.get(col)
            if val is None or (isinstance(val, float) and math.isnan(val)):
                continue
            x[i, j] = float(val)
    return x


def _gbdt() -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        random_state=GBDT_PARAMS["seed"],
        max_depth=GBDT_PARAMS["max_depth"],
        learning_rate=GBDT_PARAMS["learning_rate"],
        max_iter=GBDT_PARAMS["max_iter"],
        min_samples_leaf=8,
    )


def oof_predict(rows: list[dict[str, Any]], cols: list[str]) -> np.ndarray:
    x = matrix(rows, cols)
    y = np.array([int(r["y"]) for r in rows], dtype=int)
    groups = np.array([str(r["accession"]) for r in rows])
    oof = np.full(len(rows), np.nan, dtype=float)
    uniq = np.unique(groups)
    n_splits = min(3, len(uniq))
    if n_splits < 2 or len(set(y.tolist())) < 2:
        return oof
    gkf = GroupKFold(n_splits=n_splits)
    for tr, va in gkf.split(x, y, groups):
        if len(set(y[tr].tolist())) < 2:
            continue
        clf = _gbdt()
        clf.fit(x[tr], y[tr])
        oof[va] = clf.predict_proba(x[va])[:, 1]
    return oof


def load_train_rows() -> list[dict[str, Any]]:
    split_rows = json.loads((RESULTS / "models" / "l3" / "rows_target.json").read_text(encoding="utf-8"))
    train_acc = {str(r["accession"]) for r in split_rows if r.get("split") == "train"}
    test_acc = {str(r["accession"]) for r in split_rows if r.get("split") == "test"}
    leaked = train_acc & test_acc
    if leaked:
        raise SystemExit(f"train/test accession leak: {sorted(leaked)[:8]}")
    pairs = json.loads((SLICES / "l3" / "pairs.json").read_text(encoding="utf-8"))
    train = [dict(r) for r in pairs if str(r.get("accession")) in train_acc]
    if any(str(r.get("accession")) in test_acc for r in train):
        raise SystemExit("pair row from a frozen test accession")
    if not train:
        raise SystemExit("no L3 train rows")
    return train


def needed_positions(rows: list[dict[str, Any]]) -> dict[str, set[int]]:
    out: dict[str, set[int]] = defaultdict(set)
    for row in rows:
        for sub in parse_mutation(row.get("mutation")):
            out[str(row["accession"])].add(int(sub["pos"]))
        pos = row.get("first_pos")
        if pos is not None:
            out[str(row["accession"])].add(int(pos))
    return out


def build_site_index(path: Path, positions: set[int]) -> tuple[dict[int, dict[str, Any]], dict[str, Any]]:
    t0 = time.time()
    raw = read_ca_trace(path, keep_heavy=True)
    n_raw = len(raw)
    if n_raw > 1800:
        raw = read_ca_trace(path, keep_heavy=False)
    add_geometry(raw)
    add_pocket_features(raw)
    by_pos = {int(a["pos"]): a for a in raw}
    sites = {}
    for pos in positions:
        atom = by_pos.get(pos)
        if atom is None:
            continue
        sites[pos] = {
            "aa": atom.get("aa"),
            **{k: atom.get(k) for k in GEOM_FEATURES if k not in {"af_aa_mismatch", "geom_missing"}},
        }
    meta = {
        "n_residues": n_raw,
        "n_after": len(raw),
        "keep_heavy": n_raw <= 1800,
        "n_sites": len(sites),
        "seconds": round(time.time() - t0, 2),
    }
    return sites, meta


def attach_geom(rows: list[dict[str, Any]], sites_by_acc: dict[str, dict[int, dict[str, Any]]]) -> dict[str, int]:
    n_ok = n_miss = n_part = 0
    for row in rows:
        acc = str(row["accession"])
        sites = sites_by_acc.get(acc) or {}
        subs = parse_mutation(row.get("mutation")) or [
            {"wt": row.get("first_wt"), "pos": row.get("first_pos"), "mut": row.get("first_mut")}
        ]
        feats = []
        for sub in subs:
            pos = sub.get("pos")
            if pos is None:
                feats.append(site_geom_features(None))
                continue
            atom = sites.get(int(pos))
            feats.append(site_geom_features(atom, sub.get("wt")))
        merged = mean_geom_features(feats)
        row.update(merged)
        if merged.get("geom_missing") == 0.0:
            n_ok += 1
        elif merged.get("geom_missing") == 1.0:
            n_miss += 1
        else:
            n_part += 1
    return {"n_geom_ok": n_ok, "n_geom_missing": n_miss, "n_geom_partial": n_part}


def rec_of(y: list[int], p: np.ndarray | list[float]) -> dict[str, Any]:
    return auroc_auprc(y, p)


def run() -> dict[str, Any]:
    ensure_dirs()
    train = load_train_rows()
    wanted = sorted({str(r["accession"]) for r in train})
    print(json.dumps({"n_train": len(train), "n_acc": len(wanted)}), flush=True)
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models(wanted, tar_path=tar, result_name="af_l3_train_extract.json")
    pos_needed = needed_positions(train)
    cache_dir = SLICES / "l3_site_geom"
    cache_dir.mkdir(parents=True, exist_ok=True)
    sites_by_acc: dict[str, dict[int, dict[str, Any]]] = {}
    geom_log: list[dict[str, Any]] = []
    for i, acc in enumerate(wanted, 1):
        cache = cache_dir / f"{acc}.json"
        if cache.exists():
            doc = json.loads(cache.read_text(encoding="utf-8"))
            sites_by_acc[acc] = {int(k): v for k, v in (doc.get("sites") or {}).items()}
            geom_log.append({"accession": acc, "cached": True, **(doc.get("meta") or {})})
            continue
        path = af["paths"].get(acc)
        if not path:
            geom_log.append({"accession": acc, "ok": False, "reason": "no_af"})
            continue
        try:
            sites, meta = build_site_index(Path(path), pos_needed.get(acc) or set())
        except Exception as exc:
            geom_log.append({"accession": acc, "ok": False, "reason": type(exc).__name__, "error": str(exc)[:200]})
            print(f"  geom fail {acc} {type(exc).__name__}", flush=True)
            continue
        cache.write_text(json.dumps({"sites": {str(k): v for k, v in sites.items()}, "meta": meta}, ensure_ascii=False) + "\n", encoding="utf-8")
        sites_by_acc[acc] = sites
        geom_log.append({"accession": acc, "ok": True, **meta})
        print(f"  geom {i}/{len(wanted)} {acc} sites={meta['n_sites']} {meta['seconds']}s", flush=True)
    coverage = attach_geom(train, sites_by_acc)
    y = [int(r["y"]) for r in train]
    rule = np.array([abs(float(r.get("delta_volume") or 0.0)) for r in train], dtype=float)
    lig = []
    for r in train:
        val = r.get("ligsite")
        lig.append(float(val) if val is not None else None)
    pocket = []
    for r in train:
        val = r.get("pocketness")
        pocket.append(float(val) if val is not None else None)
    oof_mut = oof_predict(train, MUT_FEATURES)
    oof_geom = oof_predict(train, FEATURE_MUT_GEOM)
    oof_gonly = oof_predict(train, GEOM_FEATURES)
    rule_rec = rec_of(y, rule)
    geom_rec = rec_of(y, oof_geom)
    rule_auprc = rule_rec.get("auprc")
    geom_auprc = geom_rec.get("auprc")
    delta = None
    if rule_auprc is not None and geom_auprc is not None:
        delta = float(geom_auprc) - float(rule_auprc)
    passed = bool(delta is not None and delta >= GATE_AUPRC)
    payload = {
        "retrieved_at": utc_now(),
        "status": "pass" if passed else "stop",
        "gate": {
            "rule": "train GroupKFold OOF AUPRC(mut+geom GBDT) - AUPRC(|delta_volume|) >= 0.03",
            "threshold": GATE_AUPRC,
            "delta_auprc": delta,
            "result": "pass" if passed else "fail",
        },
        "n_train": len(train),
        "n_train_accessions": len(wanted),
        "n_af_found": af.get("n_found"),
        "af_missing": af.get("missing") or [],
        "coverage": coverage,
        "gbdt_params": GBDT_PARAMS,
        "features_mut_geom": FEATURE_MUT_GEOM,
        "leakage": {
            "test_accessions_used": False,
            "p2rank_in_features": False,
            "compound_fingerprints_in_candidate": False,
            "pchembl_in_features": False,
        },
        "train_oof": {
            "volume_rule": rule_rec,
            "ligsite_rule": rec_of(y, lig),
            "pocketness_rule": rec_of(y, pocket),
            "gbdt_mutation_only": rec_of(y, oof_mut),
            "gbdt_geom_only": rec_of(y, oof_gonly),
            "gbdt_mut_geom": geom_rec,
        },
        "geom_log_n": len(geom_log),
        "geom_fail": [g for g in geom_log if g.get("ok") is False],
        "note": "Frozen l3-small-0.1 test accessions were not scored. No l3-small-0.2 unless gate passes.",
    }
    (RESULTS / "l3_geom_train.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    (RESULTS / "l3_geom_train_log.json").write_text(json.dumps(geom_log, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": payload["status"], "gate": payload["gate"], "train_oof": payload["train_oof"]}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
