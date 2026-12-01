"""Train L3 ≥10× potency-loss classifier. Hyperparams stay inside train groups."""

from __future__ import annotations

import json
import math
import pickle
import sys
from pathlib import Path
from typing import Any

import numpy as np
import torch
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import (  # noqa: E402
    FEATURE_C,
    FEATURE_NO_COMPOUND,
    FEATURE_NO_MUTATION,
    FEATURE_TABLE,
    MUT_FEATURES,
    PHYSCHEM,
    pick_rule,
    rule_score,
)
from landfall.l3_model import TwoTower  # noqa: E402
from landfall.ml_metrics import auroc_auprc, bootstrap_ci, brier_score, fail_cases  # noqa: E402
from landfall.structure_features import split_clusters  # noqa: E402
from landfall.versioning import stamp  # noqa: E402
from pipeline.extract_l3 import run as extract_l3  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402

GBDT_GRID = [
    {"max_depth": 2, "learning_rate": 0.08, "max_iter": 80},
    {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120},
    {"max_depth": 3, "learning_rate": 0.05, "max_iter": 160},
]


def _cfg() -> dict[str, Any]:
    text = (ROOT / "configs" / "l3_small.yaml").read_text(encoding="utf-8")
    return json.loads(text)


def matrix(rows: list[dict[str, Any]], cols: list[str]) -> np.ndarray:
    x = np.full((len(rows), len(cols)), np.nan, dtype=float)
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            val = row.get(col)
            if val is None or (isinstance(val, float) and math.isnan(val)):
                continue
            x[i, j] = float(val)
    return x


def _fill_train_median(train: np.ndarray, test: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    filled_tr = train.copy()
    filled_te = test.copy()
    for j in range(train.shape[1]):
        col = train[:, j]
        finite = col[np.isfinite(col)]
        med = float(np.median(finite)) if finite.size else 0.0
        tr_nan = ~np.isfinite(filled_tr[:, j])
        te_nan = ~np.isfinite(filled_te[:, j])
        filled_tr[tr_nan, j] = med
        filled_te[te_nan, j] = med
    return filled_tr, filled_te


def _gbdt(**params: Any) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        random_state=params.get("seed", 0),
        max_depth=params["max_depth"],
        learning_rate=params["learning_rate"],
        max_iter=params["max_iter"],
        min_samples_leaf=8,
    )


def search_gbdt(train: list[dict[str, Any]], cols: list[str], *, seed: int, group_key: str) -> dict[str, Any]:
    if len(train) < 8 or len({r["y"] for r in train}) < 2:
        return {"params": dict(GBDT_GRID[0], seed=seed), "inner_auprc": None, "search": [], "model": None, "note": "insufficient train"}
    groups = np.array([str(r[group_key]) for r in train])
    y = np.array([r["y"] for r in train], dtype=int)
    x = matrix(train, cols)
    uniq = np.unique(groups)
    n_splits = min(3, len(uniq))
    log: list[dict[str, Any]] = []
    best = None
    if n_splits < 2:
        params = dict(GBDT_GRID[0], seed=seed)
        clf = _gbdt(**params)
        clf.fit(x, y)
        return {"params": params, "inner_auprc": None, "search": log, "model": clf, "note": "single train group; no inner CV"}
    gkf = GroupKFold(n_splits=n_splits)
    for params in GBDT_GRID:
        scores = []
        for tr, va in gkf.split(x, y, groups):
            if len(set(y[tr])) < 2 or len(set(y[va])) < 2:
                continue
            clf = _gbdt(**params, seed=seed)
            clf.fit(x[tr], y[tr])
            pred = clf.predict_proba(x[va])[:, 1]
            rec = auroc_auprc(y[va], pred)
            if rec["auprc"] is not None:
                scores.append(rec["auprc"])
        mean = float(np.mean(scores)) if scores else None
        log.append({"params": params, "inner_auprc_mean": mean, "n_folds_used": len(scores)})
        if mean is not None and (best is None or mean > best["inner_auprc"]):
            best = {"params": dict(params, seed=seed), "inner_auprc": mean}
    chosen = best["params"] if best else dict(GBDT_GRID[0], seed=seed)
    clf = _gbdt(**chosen)
    clf.fit(x, y)
    return {"params": chosen, "inner_auprc": None if not best else best["inner_auprc"], "search": log, "model": clf}


def fit_logreg(train: list[dict[str, Any]], test: list[dict[str, Any]], cols: list[str]) -> dict[str, Any]:
    xtr, xte = _fill_train_median(matrix(train, cols), matrix(test, cols))
    y = np.array([r["y"] for r in train], dtype=int)
    if len(set(y.tolist())) < 2:
        return {"model": None, "pred": [0.0] * len(test), "note": "single class"}
    clf = Pipeline(
        [
            ("scaler", StandardScaler()),
            ("lr", LogisticRegression(max_iter=400, class_weight="balanced", random_state=0)),
        ]
    )
    clf.fit(xtr, y)
    pred = clf.predict_proba(xte)[:, 1]
    return {"model": clf, "pred": [float(p) for p in pred]}


def _impute_rows(rows: list[dict[str, Any]], cols: list[str], med: dict[str, float] | None = None) -> tuple[np.ndarray, dict[str, float]]:
    x = matrix(rows, cols)
    if med is None:
        med = {}
        for j, col in enumerate(cols):
            finite = x[:, j][np.isfinite(x[:, j])]
            med[col] = float(np.median(finite)) if finite.size else 0.0
    out = x.copy()
    for j, col in enumerate(cols):
        nan = ~np.isfinite(out[:, j])
        out[nan, j] = med[col]
    return out, med


def train_tower(
    train: list[dict[str, Any]],
    test: list[dict[str, Any]],
    *,
    cfg: dict[str, Any],
    group_key: str,
    seed: int,
) -> dict[str, Any]:
    device = torch.device("cpu")
    rng = np.random.default_rng(seed)
    groups = sorted({str(r[group_key]) for r in train})
    rng.shuffle(groups)
    n_val = max(1, int(round(len(groups) * 0.2))) if len(groups) > 4 else 0
    val_g = set(groups[:n_val]) if n_val else set()
    fit_rows = [r for r in train if str(r[group_key]) not in val_g] or train
    val_rows = [r for r in train if str(r[group_key]) in val_g]
    xtr_c, med_c = _impute_rows(fit_rows, PHYSCHEM + [c for c in FEATURE_C if c.startswith("fp_")])
    xtr_m, med_m = _impute_rows(fit_rows, MUT_FEATURES)
    xva_c, _ = _impute_rows(val_rows, PHYSCHEM + [c for c in FEATURE_C if c.startswith("fp_")], med_c) if val_rows else (None, med_c)
    xva_m, _ = _impute_rows(val_rows, MUT_FEATURES, med_m) if val_rows else (None, med_m)
    ytr = torch.tensor([r["y"] for r in fit_rows], dtype=torch.float32, device=device)
    model = TwoTower(xtr_c.shape[1], xtr_m.shape[1], hidden=int(cfg["hidden"]), dropout=float(cfg["dropout"]))
    opt = torch.optim.Adam(model.parameters(), lr=float(cfg["tower_lr"]))
    xc = torch.tensor(xtr_c, dtype=torch.float32, device=device)
    xm = torch.tensor(xtr_m, dtype=torch.float32, device=device)
    batch = max(32, int(cfg["tower_batch"]))
    best_state = None
    best_auprc = -1.0
    bad = 0
    used_epochs = 0
    pos = float(ytr.mean().clamp(min=0.05, max=0.95))
    pos_weight = torch.tensor([(1.0 - pos) / pos], dtype=torch.float32, device=device)
    n = xc.shape[0]
    for epoch in range(int(cfg["tower_epochs"])):
        model.train()
        order = rng.permutation(n)
        for start in range(0, n, batch):
            idx = order[start : start + batch]
            opt.zero_grad()
            logit = model(xc[idx], xm[idx])
            loss = torch.nn.functional.binary_cross_entropy_with_logits(logit, ytr[idx], pos_weight=pos_weight)
            loss.backward()
            opt.step()
        used_epochs = epoch + 1
        if xva_c is None or not val_rows:
            continue
        model.eval()
        with torch.no_grad():
            pred = torch.sigmoid(model(torch.tensor(xva_c, dtype=torch.float32), torch.tensor(xva_m, dtype=torch.float32))).numpy()
        rec = auroc_auprc([r["y"] for r in val_rows], pred)
        auprc = rec.get("auprc")
        if auprc is not None and float(auprc) > best_auprc:
            best_auprc = float(auprc)
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            bad = 0
        else:
            bad += 1
            if bad >= int(cfg["tower_patience"]):
                break
    if best_state is not None:
        model.load_state_dict(best_state)
    xte_c, _ = _impute_rows(test, PHYSCHEM + [c for c in FEATURE_C if c.startswith("fp_")], med_c)
    xte_m, _ = _impute_rows(test, MUT_FEATURES, med_m)
    model.eval()
    with torch.no_grad():
        pred = torch.sigmoid(
            model(torch.tensor(xte_c, dtype=torch.float32), torch.tensor(xte_m, dtype=torch.float32))
        ).numpy()
    return {
        "pred": [float(p) for p in pred],
        "inner_auprc": None if best_auprc < 0 else best_auprc,
        "epochs": used_epochs,
        "state": model.state_dict(),
        "med_comp": med_c,
        "med_mut": med_m,
        "n_comp": int(xtr_c.shape[1]),
        "n_mut": int(xtr_m.shape[1]),
    }


def assign_split(rows: list[dict[str, Any]], *, key: str, frac: float, seed: int) -> list[dict[str, Any]]:
    mapping = {str(r[key]): str(r[key]) for r in rows}
    split_of = split_clusters(mapping, test_fraction=frac, seed=seed)
    out = []
    for row in rows:
        rec = dict(row)
        rec["split"] = split_of[str(row[key])]
        rec["group"] = str(row[key])
        out.append(rec)
    return out


def _ci(rows: list[dict[str, Any]], key: str, n_boot: int, seed: int) -> dict[str, Any]:
    rec = bootstrap_ci([r["y"] for r in rows], [r.get(key) for r in rows], n_boot=n_boot, seed=seed)
    rec["brier"] = brier_score([r["y"] for r in rows], [r.get(key) for r in rows])
    return rec


def run_protocol(
    rows: list[dict[str, Any]],
    *,
    name: str,
    group_key: str,
    cfg: dict[str, Any],
) -> dict[str, Any]:
    tagged = assign_split(rows, key=group_key, frac=float(cfg["test_group_fraction"]), seed=int(cfg["seed"]))
    train = [r for r in tagged if r["split"] == "train"]
    test = [r for r in tagged if r["split"] == "test"]
    seed = int(cfg["seed"])
    n_boot = int(cfg["bootstrap"])
    rule = pick_rule(train)
    for r in test:
        r["p_rule"] = rule_score(r, kind=rule["kind"])
    gbdt = search_gbdt(train, FEATURE_C, seed=seed, group_key=group_key)
    if gbdt.get("model") is not None:
        pred = gbdt["model"].predict_proba(matrix(test, FEATURE_C))[:, 1]
        for r, p in zip(test, pred):
            r["p_gbdt"] = float(p)
    lr = fit_logreg(train, test, FEATURE_TABLE)
    for r, p in zip(test, lr["pred"]):
        r["p_logreg"] = p
    tower = train_tower(train, test, cfg=cfg, group_key=group_key, seed=seed)
    for r, p in zip(test, tower["pred"]):
        r["p_tower"] = p
    ab_comp = search_gbdt(train, FEATURE_NO_MUTATION, seed=seed, group_key=group_key)
    ab_mut = search_gbdt(train, FEATURE_NO_COMPOUND, seed=seed, group_key=group_key)
    if ab_comp.get("model") is not None:
        pred = ab_comp["model"].predict_proba(matrix(test, FEATURE_NO_MUTATION))[:, 1]
        for r, p in zip(test, pred):
            r["p_no_mut"] = float(p)
    if ab_mut.get("model") is not None:
        pred = ab_mut["model"].predict_proba(matrix(test, FEATURE_NO_COMPOUND))[:, 1]
        for r, p in zip(test, pred):
            r["p_no_comp"] = float(p)
    report = {
        "protocol": name,
        "group_key": group_key,
        "n_train": len(train),
        "n_test": len(test),
        "n_pos_train": int(sum(r["y"] for r in train)),
        "n_pos_test": int(sum(r["y"] for r in test)),
        "n_train_groups": len({r[group_key] for r in train}),
        "n_test_groups": len({r[group_key] for r in test}),
        "train_test_group_overlap": sorted({str(r[group_key]) for r in train} & {str(r[group_key]) for r in test}),
        "rule": rule,
        "gbdt_search": {k: gbdt[k] for k in gbdt if k != "model"},
        "tower": {"inner_auprc": tower.get("inner_auprc"), "epochs": tower.get("epochs")},
        "test": {
            "prevalence": (int(sum(r["y"] for r in test)) / len(test)) if test else None,
            "rule": _ci(test, "p_rule", n_boot, seed),
            "logreg": _ci(test, "p_logreg", n_boot, seed),
            "gbdt": _ci(test, "p_gbdt", n_boot, seed),
            "tower": _ci(test, "p_tower", n_boot, seed),
            "gbdt_no_mutation": _ci(test, "p_no_mut", n_boot, seed),
            "gbdt_no_compound": _ci(test, "p_no_comp", n_boot, seed),
        },
        "fail_cases": fail_cases(
            [{**r, "symbol": r.get("accession"), "uniprot": r.get("accession"), "protein_pos": r.get("first_pos"), "aa_ref": r.get("first_wt"), "aa_alt": r.get("first_mut"), "clinvar_id": r.get("mutation")} for r in test],
            score_key="p_gbdt",
        ),
    }
    return {
        "report": report,
        "train": train,
        "test": test,
        "gbdt": gbdt.get("model"),
        "tower_state": tower.get("state"),
        "tower_meta": {k: tower[k] for k in ("med_comp", "med_mut", "n_comp", "n_mut", "epochs") if k in tower},
    }


def write_card(metrics: dict[str, Any], path: Path) -> None:
    tgt = (metrics.get("protocols") or {}).get("target_holdout") or {}
    scf = (metrics.get("protocols") or {}).get("scaffold_holdout") or {}
    t_test = tgt.get("test") or {}
    s_test = scf.get("test") or {}
    lines = [
        "# Model card L3 — mutant compound potency loss",
        "",
        f"- model_version: `{metrics.get('model_version')}`",
        f"- data_version: `{metrics.get('data_version')}`",
        f"- git_commit: `{metrics.get('git_commit')}`",
        f"- config: `configs/l3_small.yaml`",
        f"- trained_at: {metrics.get('retrieved_at')}",
        "",
        "## Task",
        "Predict whether a compound loses ≥10-fold potency on a protein mutant versus the wild-type, using paired ChEMBL pChEMBL values. Official split is by UniProt accession (target hold-out). Scaffold hold-out (InChIKey connectivity prefix) is a second protocol, reported separately.",
        "",
        "## Labels",
        "- source: ChEMBL 37 SQLite; human `variant_sequences.tax_id=9606`; same `tid` + `molregno` + `standard_type` + `doc_id`.",
        "- pChEMBL is averaged when several activities exist on one side of a pair.",
        "- y=1 if `wt_pchembl - mutant_pchembl >= 1` (10-fold).",
        f"- extract: `{json.dumps(metrics.get('extract') or {}, ensure_ascii=False)}`",
        f"- n_labelled: {metrics.get('n_labelled')}",
        "",
        "## Leakage",
        "- Features do **not** include pChEMBL, activity values, P2Rank, fpocket, or AlphaMissense.",
        "- Compound side: ChEMBL `compound_properties` plus hashed SMILES 3-grams (no RDKit graph).",
        "- Mutation side: BLOSUM62 / hydrophobicity / volume / charge of parsed substitutions.",
        "- Same accession never crosses the target split. Same InChIKey-14 never crosses the scaffold split.",
        "- Hyperparameters are chosen on train groups only.",
        "",
        "## Test (once) — target hold-out",
        f"- n_train/n_test: {tgt.get('n_train')} / {tgt.get('n_test')}; positives {tgt.get('n_pos_train')} / {tgt.get('n_pos_test')}",
        f"- groups train/test: {tgt.get('n_train_groups')} / {tgt.get('n_test_groups')}; overlap `{tgt.get('train_test_group_overlap')}`",
        f"- rule (`{((tgt.get('rule') or {}).get('kind'))}`) AUROC/AUPRC: {(t_test.get('rule') or {}).get('auroc')} / {(t_test.get('rule') or {}).get('auprc')}",
        f"- logreg AUROC/AUPRC: {(t_test.get('logreg') or {}).get('auroc')} / {(t_test.get('logreg') or {}).get('auprc')}",
        f"- GBDT AUROC/AUPRC: {(t_test.get('gbdt') or {}).get('auroc')} / {(t_test.get('gbdt') or {}).get('auprc')}",
        f"- two-tower MLP AUROC/AUPRC: {(t_test.get('tower') or {}).get('auroc')} / {(t_test.get('tower') or {}).get('auprc')}",
        f"- GBDT no-mutation / no-compound: {(t_test.get('gbdt_no_mutation') or {}).get('auroc')} / {(t_test.get('gbdt_no_mutation') or {}).get('auprc')} ; {(t_test.get('gbdt_no_compound') or {}).get('auroc')} / {(t_test.get('gbdt_no_compound') or {}).get('auprc')}",
        "",
        "## Test (once) — scaffold hold-out",
        f"- n_train/n_test: {scf.get('n_train')} / {scf.get('n_test')}; positives {scf.get('n_pos_train')} / {scf.get('n_pos_test')}",
        f"- groups train/test: {scf.get('n_train_groups')} / {scf.get('n_test_groups')}; overlap `{scf.get('train_test_group_overlap')}`",
        f"- GBDT AUROC/AUPRC: {(s_test.get('gbdt') or {}).get('auroc')} / {(s_test.get('gbdt') or {}).get('auprc')}",
        f"- two-tower MLP AUROC/AUPRC: {(s_test.get('tower') or {}).get('auroc')} / {(s_test.get('tower') or {}).get('auprc')}",
        "",
        "## Limits",
        "- Official metric is target hold-out. If GBDT/tower AUROC is near 0.5 there, they did not transfer to new proteins; the substitution rule is then the honest baseline.",
        "- Scaffold hold-out can look strong while target hold-out is chance: that is same-protein leakage, not new-target generalization.",
        "- Rule scores are raw `|delta_volume|` (or the train-chosen 1-D score), not probabilities; Brier is not comparable to GBDT/logreg.",
        "- InChIKey first 14 characters is a connectivity hash, not a Murcko scaffold (RDKit is not in this environment).",
        "- Dual tower is two MLPs, not a molecular graph.",
        "- Pairs come from literature assays that happened to report both WT and mutant; they are not a random sample of mutations.",
        "- Not for clinical use. The test set is not reused.",
        "",
        "## Target-holdout test JSON",
        json.dumps(t_test, indent=2, ensure_ascii=False, default=str),
        "",
        "## Scaffold-holdout test JSON",
        json.dumps(s_test, indent=2, ensure_ascii=False, default=str),
        "",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def load_rows() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    pairs_path = SLICES / "l3" / "pairs.json"
    summary_path = RESULTS / "l3_extract.json"
    if pairs_path.exists() and summary_path.exists():
        rows = json.loads(pairs_path.read_text(encoding="utf-8"))
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        if isinstance(rows, list) and rows:
            return rows, summary
    extracted = extract_l3()
    return extracted.get("rows") or [], extracted


def run() -> dict[str, Any]:
    ensure_dirs()
    cfg = _cfg()
    rows, extract_summary = load_rows()
    if not rows:
        raise SystemExit("L3 extract produced no pairs")
    target = run_protocol(rows, name="target_holdout", group_key="accession", cfg=cfg)
    scaffold = run_protocol(rows, name="scaffold_holdout", group_key="scaffold", cfg=cfg)
    out_dir = RESULTS / "models" / "l3"
    out_dir.mkdir(parents=True, exist_ok=True)
    if target["gbdt"] is not None:
        (out_dir / "gbdt.pkl").write_bytes(pickle.dumps(target["gbdt"]))
    if target["tower_state"] is not None:
        torch.save(
            {
                "state": target["tower_state"],
                "meta": target["tower_meta"],
                "hidden": int(cfg["hidden"]),
                "dropout": float(cfg["dropout"]),
            },
            out_dir / "tower.pt",
        )
    sqlite = Path((extract_summary.get("sqlite_path") or ""))
    meta = stamp(ROOT, model_version=cfg["model_version"], data_paths=[sqlite, SLICES / "l3" / "pairs.json"])
    payload = {
        "retrieved_at": utc_now(),
        **meta,
        "config": cfg,
        "n_labelled": len(rows),
        "extract": {k: extract_summary.get(k) for k in ("counts", "label", "pairing", "pairs_path") if k in extract_summary},
        "feature_c": FEATURE_C,
        "leakage": {
            "pchembl_in_features": any(c in FEATURE_C for c in ("wt_pchembl", "mutant_pchembl", "delta_pchembl", "y")),
            "p2rank_in_features": False,
            "alphamissense_in_features": False,
            "split_units": ["accession", "scaffold_inchikey14"],
        },
        "protocols": {
            "target_holdout": target["report"],
            "scaffold_holdout": scaffold["report"],
        },
        "note": "Official numbers are the target-holdout test metrics, reported once. Scaffold hold-out is a second protocol with its own train/test groups and its own inner search.",
    }
    (out_dir / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    slim = [
        {k: r.get(k) for k in ("accession", "scaffold", "split", "mutation", "molregno", "standard_type", "y", "p_gbdt", "p_tower", "p_logreg", "p_rule")}
        for r in target["train"] + target["test"]
    ]
    (out_dir / "rows_target.json").write_text(json.dumps(slim, ensure_ascii=False) + "\n", encoding="utf-8")
    write_card(payload, ROOT / "docs" / "model-card-L3.md")
    tgt = target["report"]["test"]["gbdt"]
    print(
        json.dumps(
            {
                "n": len(rows),
                "target_gbdt": tgt,
                "scaffold_gbdt": scaffold["report"]["test"]["gbdt"],
            },
            default=str,
        ),
        flush=True,
    )
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
