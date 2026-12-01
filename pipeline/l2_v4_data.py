"""Shared L2 v4 train-pack + v3-best OOF. Frozen 32 not scored. ESM hidden cache reused."""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import cols_for  # noqa: E402
from landfall.l2_v3_features import attach_l2_v3_row_features, cols_for_v3, embedding_matrix  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO  # noqa: E402
from pipeline.l2_v2_gate import _frozen_gbdt_params, build_train  # noqa: E402
from pipeline.l2_v3_embed import ensure_hidden, load_hidden  # noqa: E402
from pipeline.l2_v3_gate import _logp_tables, _oof_v3  # noqa: E402
from pipeline.paths import RESULTS  # noqa: E402
from pipeline.train_l2 import matrix  # noqa: E402

BEST_V3_ID = "spatial+rankz+embed32+pocket2s"
OOF_PATH = RESULTS / "l2_v4_oof_v3best.npz"


def v3_best_cols() -> list[str]:
    return list(L2_EVO) + cols_for(seq=True, struct=True, zscore=True) + cols_for_v3(spatial=True, rankz=True, pocket2s=False)


def residue_feature_cols() -> list[str]:
    """Geometry + evolution columns for C/D without fpocket/P2Rank and without filling 0."""
    return list(L2_EVO) + cols_for(seq=True, struct=True, zscore=True) + cols_for_v3(spatial=True, rankz=True, pocket2s=False)


def load_pack() -> dict[str, Any]:
    params = _frozen_gbdt_params()
    pack = build_train()
    rows = pack["rows"]
    logp_by_acc = _logp_tables(rows)
    attach_l2_v3_row_features(rows, logp_by_acc)
    accs = sorted({str(r.get("uniprot") or "") for r in rows if r.get("uniprot")})
    embed_info = ensure_hidden(accs)
    hidden_by_acc = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            hidden_by_acc[acc] = arr
    embed = embedding_matrix(rows, hidden_by_acc)
    pack["params"] = params
    pack["embed"] = embed
    pack["embed_info"] = embed_info
    pack["y"] = np.array([int(r["y"]) for r in rows], dtype=np.int32)
    pack["groups"] = np.array([r["symbol"] for r in rows])
    return pack


def compute_v3_best_oof(pack: dict[str, Any]) -> np.ndarray:
    rows = pack["rows"]
    y = pack["y"]
    groups = pack["groups"]
    traces = pack["traces"]
    params = pack["params"]
    embed = pack["embed"]
    cols = v3_best_cols()
    leak = [c for c in cols if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    print({"stage": "v3_best_oof", "n": len(rows), "n_cols": len(cols), "n_pca": 32, "pocket2s": True}, flush=True)
    oof, fold_params = _oof_v3(
        rows,
        y,
        groups,
        traces,
        cols=cols,
        embed=embed,
        n_pca=32,
        pocket2s=True,
        search=True,
        params=params,
    )
    pack["v3_fold_params"] = fold_params
    return oof


def save_oof(pack: dict[str, Any], oof: np.ndarray) -> Path:
    RESULTS.mkdir(parents=True, exist_ok=True)
    symbols = np.array([str(r["symbol"]) for r in pack["rows"]])
    positions = np.array([int(r["protein_pos"]) for r in pack["rows"]], dtype=np.int32)
    np.savez_compressed(
        OOF_PATH,
        oof=np.asarray(oof, dtype=np.float64),
        y=np.asarray(pack["y"], dtype=np.int32),
        positions=positions,
        symbols=symbols,
    )
    return OOF_PATH


def load_cached_oof(pack: dict[str, Any]) -> np.ndarray | None:
    if not OOF_PATH.exists():
        return None
    data = np.load(OOF_PATH, allow_pickle=True)
    oof = np.asarray(data["oof"], dtype=np.float64)
    if oof.shape[0] != len(pack["rows"]):
        return None
    cached_sym = np.asarray(data["symbols"]).astype(str)
    cached_pos = np.asarray(data["positions"], dtype=np.int32)
    symbols = np.array([str(r["symbol"]) for r in pack["rows"]])
    positions = np.array([int(r["protein_pos"]) for r in pack["rows"]], dtype=np.int32)
    if not np.array_equal(cached_sym, symbols) or not np.array_equal(cached_pos, positions):
        return None
    return oof


def load_or_compute_v3_oof(pack: dict[str, Any]) -> np.ndarray:
    cached = load_cached_oof(pack)
    if cached is not None:
        print({"stage": "v3_best_oof", "cache": str(OOF_PATH)}, flush=True)
        return cached
    oof = compute_v3_best_oof(pack)
    save_oof(pack, oof)
    return oof


def scores_by_symbol(pack: dict[str, Any], pred: np.ndarray) -> dict[str, dict[int, float]]:
    out: dict[str, dict[int, float]] = defaultdict(dict)
    for i, row in enumerate(pack["rows"]):
        if not np.isfinite(pred[i]):
            continue
        out[str(row["symbol"])][int(row["protein_pos"])] = float(pred[i])
    return dict(out)


def feature_matrix(pack: dict[str, Any], cols: list[str] | None = None) -> np.ndarray:
    use = cols if cols is not None else residue_feature_cols()
    leak = [c for c in use if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    return matrix(pack["rows"], use)
