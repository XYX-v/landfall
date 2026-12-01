"""Read-only diagnosis of l1-evo-0.1 vs AlphaMissense from stored predictions.

Does not score the frozen L1 test again.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pipeline.paths import RESULTS  # noqa: E402


def _load(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def auc(y, p):
    y = np.asarray(y)
    p = np.asarray(p, dtype=float)
    if len(y) == 0 or len(set(y.tolist())) < 2:
        return None
    mask = np.isfinite(p)
    if int(mask.sum()) < 2 or len(set(y[mask].tolist())) < 2:
        return None
    return float(roc_auc_score(y[mask], p[mask]))


def _fmt(v, digits=3):
    if v is None:
        return "NA"
    return f"{float(v):.{digits}f}"


def main() -> int:
    evo = _load(RESULTS / "l1_evo_test.json")
    rows = _load(RESULTS / "models" / "l1" / "rows.json")
    test = [r for r in rows if r.get("split") == "test"]
    both = [r for r in test if r.get("am_pathogenicity") is not None]
    y_am = [int(r["y"]) for r in both]
    am_overall = auc(y_am, [r["am_pathogenicity"] for r in both])
    gbdt_overall = auc([int(r["y"]) for r in test if r.get("p_gbdt") is not None], [r["p_gbdt"] for r in test if r.get("p_gbdt") is not None])
    evo_test = evo.get("test") or {}
    per_gene = {str(g.get("group")): g for g in (evo.get("per_gene") or [])}

    by = defaultdict(list)
    for r in both:
        by[str(r["symbol"])].append(r)

    gene_rows = []
    within_evo = []
    within_am = []
    for symbol, rs in by.items():
        yy = [int(r["y"]) for r in rs]
        am_g = auc(yy, [r["am_pathogenicity"] for r in rs])
        evo_g = (per_gene.get(symbol) or {}).get("auroc")
        n = len(rs)
        n_pos = sum(yy)
        gene_rows.append(
            {
                "symbol": symbol,
                "n": n,
                "n_pos": n_pos,
                "pos_frac": n_pos / n if n else None,
                "evo_auroc": evo_g,
                "am_auroc": am_g,
                "gap": None if evo_g is None or am_g is None else float(evo_g) - float(am_g),
            }
        )
        if evo_g is not None:
            within_evo.append((n, float(evo_g)))
        if am_g is not None:
            within_am.append((n, float(am_g)))

    w_evo = np.array([x[0] for x in within_evo], dtype=float)
    w_am = np.array([x[0] for x in within_am], dtype=float)
    weighted_evo = float(np.average([x[1] for x in within_evo], weights=w_evo)) if len(within_evo) else None
    weighted_am = float(np.average([x[1] for x in within_am], weights=w_am)) if len(within_am) else None

    worst = sorted(
        [g for g in gene_rows if g["n"] >= 40 and g["evo_auroc"] is not None and g["am_auroc"] is not None],
        key=lambda g: g["gap"],
    )[:10]
    dmd = next((g for g in gene_rows if g["symbol"] == "DMD"), None)
    dmd_evo = per_gene.get("DMD") or {}

    lines = [
        "l1-evo-0.1 gap diagnosis vs AlphaMissense",
        "Read-only: results/l1_evo_test.json per_gene and results/models/l1/rows.json.",
        "Does not rescore the frozen L1 test. AlphaMissense is an external baseline, not a feature.",
        "",
        "Overall AUROC",
        f"- l1-evo-0.1 stored test AUROC/AUPRC: {_fmt(evo_test.get('auroc'), 6)} / {_fmt(evo_test.get('auprc'), 6)} (n={evo_test.get('n')}, n_pos={evo_test.get('n_pos')})",
        f"- official l1-small-0.3 GBDT (rows p_gbdt) AUROC: {_fmt(gbdt_overall, 6)}",
        f"- AlphaMissense on labelled test rows with AM present AUROC: {_fmt(am_overall, 6)} (n={len(both)})",
        f"- official frozen-test use count in l1_evo_test.json: {evo.get('frozen_test_use_count')}",
        "",
        "Within-gene AUROC (genes with both classes)",
        f"- n genes with evo AUROC: {len(within_evo)}; size-weighted mean AUROC evo {_fmt(weighted_evo, 6)}",
        f"- n genes with AM AUROC: {len(within_am)}; size-weighted mean AUROC AM {_fmt(weighted_am, 6)}",
        "",
        "Top 10 genes by evo−AM AUROC gap (n>=40, both AUROCs defined; most negative first)",
    ]
    for g in worst:
        lines.append(
            f"- {g['symbol']} n={g['n']} n_pos={g['n_pos']} pos_frac={_fmt(g['pos_frac'], 2)} "
            f"evo={_fmt(g['evo_auroc'])} AM={_fmt(g['am_auroc'])} gap={_fmt(g['gap'], 3)}"
        )
    lines.extend(["", "DMD"])
    if dmd_evo or dmd:
        n = dmd_evo.get("n") if dmd_evo else (dmd or {}).get("n")
        n_pos = dmd_evo.get("n_pos") if dmd_evo else (dmd or {}).get("n_pos")
        evo_a = dmd_evo.get("auroc") if dmd_evo else (dmd or {}).get("evo_auroc")
        am_a = (dmd or {}).get("am_auroc")
        lines.append(
            f"- stored per_gene AUROC { _fmt(evo_a, 6) } (n={n}, n_pos={n_pos}). "
            f"AM AUROC on the same gene's labelled test rows with AM present: {_fmt(am_a, 6)}."
        )
        lines.append(
            "- Only 5 positives. Within-gene AUROC is unstable at this sample size; "
            "do not treat the DMD gap as a stable gene-level failure mode."
        )
    else:
        lines.append("- DMD not found in stored per_gene or AM rows.")
    lines.extend(
        [
            "",
            "Limits",
            "- Per-variant l1-evo scores are not stored on rows.json; overall evo AUROC is the frozen-test payload.",
            "- Missing features were not filled with 0. ESM pretraining may include homologs of test proteins.",
            "- Research/teaching only. Not a clinical conclusion.",
            "",
        ]
    )
    dest = RESULTS / "l1_evo_gap_diagnosis.txt"
    dest.write_text("\n".join(lines), encoding="utf-8")
    print(dest.read_text(encoding="utf-8"), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
