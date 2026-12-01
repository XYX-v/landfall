"""Score l2-small-0.5 on the frozen l2-small-0.4 test proteins. Does not retrain or retune."""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.conservation import conservation_method, per_site_conservation  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import (  # noqa: E402
    add_geometry,
    attach_conservation,
    cluster_sequences,
    read_ca_trace,
    sequence_from_trace,
)
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _feature_cols, matrix, residue_rows  # noqa: E402


def run() -> dict[str, Any]:
    ensure_dirs()
    m04 = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    frozen = list((m04.get("split") or {}).get("test_symbols") or [])
    labels = {g["symbol"]: g for g in json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8")).get("genes") or []}
    gbdt = pickle.load((RESULTS / "models" / "l2-small-0.5" / "gbdt.pkl").open("rb"))
    cols = _feature_cols("l2-small-0.5")
    genes = [labels[s] for s in frozen if s in labels]
    accs = [g["uniprot"] for g in genes if g.get("uniprot")]
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models(accs, tar_path=tar if tar.exists() else None)
    paths = af.get("paths") or {}
    seqs: dict[str, str] = {}
    traces: dict[str, list] = {}
    for gene in genes:
        cif = Path(paths.get(gene["uniprot"]) or "")
        raw = read_ca_trace(cif, keep_heavy=False)
        tr = add_geometry(raw)
        seqs[gene["symbol"]] = sequence_from_trace(tr)
        traces[gene["symbol"]] = tr
    cluster_of = cluster_sequences(seqs, k=4, threshold=0.12)
    cons = per_site_conservation(seqs, cluster_of, max_homologs=6)
    rows: list[dict[str, Any]] = []
    for gene in genes:
        symbol, acc = gene["symbol"], gene["uniprot"]
        print(f"  {symbol}", flush=True)
        cif = Path(paths.get(acc) or "")
        raw = read_ca_trace(cif, keep_heavy=True)
        tr = add_pocket_features(add_geometry(raw))
        rec = cons.get(symbol) or {}
        attach_conservation(tr, rec.get("cons"), rec.get("wt_freq"))
        rec_rows = residue_rows(symbol, acc, tr, gene, {"fpocket": set(), "p2rank": set()})
        rows.extend(rec_rows)
    y = [r["y"] for r in rows]
    p = gbdt.predict_proba(matrix(rows, cols))[:, 1]
    payload = {
        "retrieved_at": utc_now(),
        "note": "l2-small-0.5 GBDT scored on the frozen l2-small-0.4 test proteins. Not a new test split. No hyperparameter search.",
        "model_version": "l2-small-0.5",
        "frozen_from": "l2-small-0.4",
        "n_proteins": len(frozen),
        "n_scored": len({r["symbol"] for r in rows}),
        "features": cols,
        "conservation": conservation_method(),
        "B2_gbdt": bootstrap_ci(y, p, n_boot=200, seed=20261119),
        "B2_gbdt_point": auroc_auprc(y, p),
    }
    out = RESULTS / "l2_05_on_frozen32.json"
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"out": str(out), "B2": payload["B2_gbdt"]}, default=str), flush=True)
    return payload


if __name__ == "__main__":
    run()
    raise SystemExit(0)
