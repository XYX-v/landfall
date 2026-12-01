"""L3 v3 train-fold rows, denoise cache, design matrix. Frozen test never scored."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_v3_labels import (  # noqa: E402
    N_BOOT,
    SEED,
    clean_subset_mask,
    delta_pchembl,
    mutation_aggregate_target,
    sample_weights_C,
    training_keep_A,
    volume_scores,
)
from pipeline.l3_v2_data import frozen_test_accessions, load_train_rows, matrix  # noqa: E402
from pipeline.l3_v3_chembl import attach_local_denoise, load_local_measurements, sqlite_path_from_extract  # noqa: E402
from pipeline.paths import RESULTS  # noqa: E402

PHYS_COLS = ["blosum62", "delta_hydro", "delta_volume", "delta_charge", "n_subs", "abs_delta_volume"]
MUT_ONLY_COLS = ["blosum62", "delta_hydro", "delta_volume", "delta_charge", "n_subs"]


def attach_abs_volume(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    for row in rows:
        v = row.get("delta_volume")
        if v is None:
            row["abs_delta_volume"] = None
        else:
            try:
                row["abs_delta_volume"] = abs(float(v))
            except (TypeError, ValueError):
                row["abs_delta_volume"] = None
    return rows


def load_denoise(rows: list[dict[str, Any]]) -> dict[str, Any]:
    cache_path = RESULTS / "l3_v3_row_denoise.json"
    if cache_path.exists():
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
        n = len(rows)
        if isinstance(raw.get("median_delta_per_doc"), list) and len(raw["median_delta_per_doc"]) == n:
            return raw
    sqlite_path = sqlite_path_from_extract()
    empty = {
        "median_delta_per_doc": [None] * len(rows),
        "spread_val": [None] * len(rows),
        "per_doc_straddle": [False] * len(rows),
        "high_spread": [False] * len(rows),
        "status": "missing_sqlite" if sqlite_path is None else "recomputed",
    }
    if sqlite_path is None:
        return empty
    extra = load_local_measurements(rows, sqlite_path)
    attached = attach_local_denoise(rows, extra)
    out = {
        "median_delta_per_doc": attached["median_delta_per_doc"],
        "spread_val": attached["spread_val"],
        "per_doc_straddle": attached["per_doc_straddle"],
        "high_spread": attached["high_spread"],
        "status": "ok",
        "stats": attached.get("stats"),
    }
    cache_path.write_text(json.dumps(out, ensure_ascii=False) + "\n", encoding="utf-8")
    return out


def pack_train_bundle() -> dict[str, Any]:
    test = frozen_test_accessions()
    rows = attach_abs_volume(load_train_rows())
    if any(str(r.get("accession")) in test for r in rows):
        raise SystemExit("L3 v3 train rows leaked a frozen test accession")
    denoise = load_denoise(rows)
    spec_a = training_keep_A(rows)
    weights = sample_weights_C(rows, extra_spread=denoise.get("spread_val"))
    clean = clean_subset_mask(
        rows,
        per_doc_straddle=denoise.get("per_doc_straddle"),
        high_spread=denoise.get("high_spread"),
    )
    y = np.array([int(r["y"]) for r in rows], dtype=int)
    groups = np.array([str(r["accession"]) for r in rows])
    scaffolds = np.array([str(r.get("scaffold") or r.get("molregno") or i) for i, r in enumerate(rows)])
    delta = np.array([delta_pchembl(r) if delta_pchembl(r) is not None else np.nan for r in rows], dtype=float)
    med = denoise.get("median_delta_per_doc") or []
    delta_doc = np.array(
        [float(med[i]) if i < len(med) and med[i] is not None else delta[i] for i in range(len(rows))],
        dtype=float,
    )
    y_mut = np.array(mutation_aggregate_target(rows), dtype=float)
    keep_a = np.array(spec_a["keep"], dtype=bool)
    keep_clean = np.array(clean["keep"], dtype=bool)
    volume = np.array(volume_scores(rows), dtype=float)
    return {
        "rows": rows,
        "test": test,
        "y": y,
        "groups": groups,
        "scaffolds": scaffolds,
        "volume": volume,
        "delta": delta,
        "delta_doc": delta_doc,
        "y_mut": y_mut,
        "weights": np.array(weights, dtype=float),
        "keep_a": keep_a,
        "keep_clean": keep_clean,
        "spec_a": {k: spec_a[k] for k in spec_a if k not in {"keep", "y_train"}},
        "clean": {k: clean[k] for k in clean if k != "keep"},
        "denoise_status": denoise.get("status"),
        "x_phys": matrix(rows, PHYS_COLS),
        "x_mut": matrix(rows, MUT_ONLY_COLS),
        "phys_cols": list(PHYS_COLS),
        "mut_cols": list(MUT_ONLY_COLS),
        "seed": SEED,
        "n_boot": N_BOOT,
    }
