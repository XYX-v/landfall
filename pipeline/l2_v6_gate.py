"""L2 v6 pre-registered pocket metrics on train proteins only. Frozen 32 not scored.

Plan: docs/l2-v6-pocket-metric-plan.md (written before this run).
Old 4 Å centroid center-hit is unchanged and is not the adoption rule.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l2_v4_pockets import (  # noqa: E402
    CLUSTER_FEATURE_NAMES,
    cluster_feature_row,
    cluster_shape_features,
    kde_peak_pockets,
    rerank_pockets,
    score_from_distance,
)
from landfall.l2_v6_metrics import (  # noqa: E402
    ADOPT_ORACLE_FRAC,
    BOOT_SEED,
    CLUSTER_TOP_N,
    DCA_RADIUS,
    METRIC_IDS,
    N_BOOT,
    PLAN_PATH,
    TOP_FRAC,
    adoption_pass,
    ca_xyz_map,
    expand_kde_residues,
    oracle_pockets_full,
    paired_mean_delta_ci,
    permute_scores,
    pockets_from_scores_full,
    protein_metrics,
    tool_residue_scores,
)
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_v2_gate import _load_tool_pockets  # noqa: E402
from pipeline.l2_v4_data import (  # noqa: E402
    BEST_V3_ID,
    load_or_compute_v3_oof,
    load_pack,
    residue_feature_cols,
    scores_by_symbol,
)
from pipeline.l2_v4_gate import (  # noqa: E402
    attach_pca_oof,
    make_cluster_table,
    pick_bandwidth,
    protein_index as v4_protein_index,
    residue_dists,
    _gbdt_clf,
    _gbdt_reg,
)
from landfall.l2_v4_pockets import proximity_label  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402

CANDIDATE_IDS = ["A", "B", "C", "D", "E", "A6", "A8", "A10"]
HEAVIES_PATH = RESULTS / "l2_ligand_heavies_train.json"
OLD_CENTER_HIT_NOTE = (
    "新指标是事后修订的口径，旧 center-hit 口径下的结论不变"
    "（v4：baseline top-3 4/116，A–E 均未过 4Å 质心门槛）。"
)


def _mean(values: list[Any]) -> float | None:
    nums = [float(v) for v in values if v is not None and v == v]
    if not nums:
        return None
    return float(sum(nums) / len(nums))


def _median(values: list[Any]) -> float | None:
    nums = [float(v) for v in values if v is not None and v == v]
    if not nums:
        return None
    return float(np.median(np.asarray(nums, dtype=float)))


def _fmt(v: Any, digits: int = 4) -> str:
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "true" if v else "false"
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    if f == int(f) and abs(f) < 1e12:
        if float(int(f)) == f:
            return str(int(f)) if digits == 0 else f"{f:.{digits}f}"
    return f"{f:.{digits}f}"


def load_ligand_heavies(symbols: list[str]) -> dict[str, np.ndarray | None]:
    cache: dict[str, Any] = {}
    if HEAVIES_PATH.exists():
        cache = json.loads(HEAVIES_PATH.read_text(encoding="utf-8"))
    out: dict[str, np.ndarray | None] = {}
    for symbol in symbols:
        hit = cache.get(symbol) or {}
        xyz = hit.get("xyz") if isinstance(hit, dict) else None
        if xyz:
            arr = np.asarray(xyz, dtype=float).reshape(-1, 3)
            out[symbol] = arr if len(arr) else None
        else:
            out[symbol] = None
    return out


def kde_full(trace: list[dict[str, Any]], scores: dict[int, float], *, bandwidth: float) -> list[dict[str, Any]]:
    return expand_kde_residues(kde_peak_pockets(trace, scores, bandwidth=float(bandwidth), top_n=8), trace)


def protein_index(pack: dict[str, Any]) -> dict[str, dict[str, Any]]:
    rows = pack["rows"]
    by_sym: dict[str, list[int]] = {}
    for i, row in enumerate(rows):
        by_sym.setdefault(str(row["symbol"]), []).append(i)
    out: dict[str, dict[str, Any]] = {}
    for symbol, idxs in by_sym.items():
        gene = pack["genes"].get(symbol) or {}
        positives = {int(x) for x in gene.get("positive_positions") or []}
        if not positives:
            positives = {int(rows[i]["protein_pos"]) for i in idxs if int(rows[i]["y"]) == 1}
        trace = pack["traces"].get(symbol) or []
        out[symbol] = {
            "idxs": idxs,
            "trace": trace,
            "positives": positives,
            "acc": gene.get("uniprot") or rows[idxs[0]].get("uniprot"),
            "n_res": len(idxs),
            "ca_by_pos": ca_xyz_map(trace),
            "all_pos": {int(rows[i]["protein_pos"]) for i in idxs},
        }
    return out


def collect_pockets(pack: dict[str, Any], oof: np.ndarray) -> dict[str, dict[str, list[dict[str, Any]]]]:
    rows = pack["rows"]
    y = pack["y"]
    groups = pack["groups"]
    embed = pack["embed"]
    params = pack["params"]
    index = protein_index(pack)
    score_maps = scores_by_symbol(pack, oof)
    symbols = sorted(index)
    dist = residue_dists(pack)
    x_res = pack["_x_res"]
    stores: dict[str, dict[str, list[dict[str, Any]]]] = {k: {} for k in ["baseline"] + CANDIDATE_IDS}

    for symbol in symbols:
        info = index[symbol]
        scores = score_maps.get(symbol) or {}
        stores["baseline"][symbol] = pockets_from_scores_full(info["trace"], scores)
        stores["A6"][symbol] = kde_full(info["trace"], scores, bandwidth=6.0)
        stores["A8"][symbol] = kde_full(info["trace"], scores, bandwidth=8.0)
        stores["A10"][symbol] = kde_full(info["trace"], scores, bandwidth=10.0)

    n = len(rows)
    pred_c = np.full(n, np.nan)
    pred_d = np.full(n, np.nan)
    v4_index = v4_protein_index(pack)
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(n), y, groups)):
        train_syms = sorted(set(groups[tr].tolist()))
        test_syms = sorted(set(groups[te].tolist()))
        h_a = pick_bandwidth(train_syms, v4_index, score_maps)
        x_fold = attach_pca_oof(x_res, embed, oof, tr)
        d_tr = dist[tr]
        ok_c = np.isfinite(d_tr)
        reg = None
        if int(ok_c.sum()) >= 16:
            reg = _gbdt_reg(params)
            reg.fit(x_fold[tr][ok_c], d_tr[ok_c])
            pred_c[te] = reg.predict(x_fold[te])
        y_d = np.array([proximity_label(v) if np.isfinite(v) else np.nan for v in dist], dtype=float)
        ok_d = np.isfinite(y_d[tr])
        clf_d = None
        if int(ok_d.sum()) >= 16 and len(set(y_d[tr][ok_d].tolist())) >= 2:
            clf_d = _gbdt_clf(params)
            clf_d.fit(x_fold[tr][ok_d], y_d[tr][ok_d].astype(int))
            pred_d[te] = clf_d.predict_proba(x_fold[te])[:, 1]
        x_cl, y_cl, _keys_cl = make_cluster_table(train_syms, v4_index, score_maps)
        ranker = None
        if len(y_cl) >= 8 and len(set(y_cl.tolist())) >= 2 and int(y_cl.sum()) >= 2:
            ranker = _gbdt_clf(params)
            ranker.fit(x_cl, y_cl)
        score_c_maps = scores_by_symbol(pack, score_from_distance(pred_c))
        print(
            {
                "fold": fold,
                "n_train_prot": len(train_syms),
                "n_test_prot": len(test_syms),
                "A_bandwidth": h_a,
                "C_fit": reg is not None,
                "D_fit": clf_d is not None,
                "B_fit": ranker is not None,
            },
            flush=True,
        )
        for symbol in test_syms:
            info = index[symbol]
            scores = score_maps.get(symbol) or {}
            stores["A"][symbol] = kde_full(info["trace"], scores, bandwidth=h_a)
            base_p = stores["baseline"][symbol]
            proba = None
            if ranker is not None and base_p:
                feats = np.vstack([cluster_feature_row(cluster_shape_features(p, info["trace"], scores)) for p in base_p])
                if feats.shape[1] == len(CLUSTER_FEATURE_NAMES):
                    proba = ranker.predict_proba(feats)[:, 1].tolist()
            if proba is None:
                stores["B"][symbol] = list(base_p)
            else:
                stores["B"][symbol] = rerank_pockets(base_p, list(proba))
            scores_c = score_c_maps.get(symbol) or {}
            stores["C"][symbol] = pockets_from_scores_full(info["trace"], scores_c)
            scores_d = {
                int(rows[i]["protein_pos"]): float(pred_d[i])
                for i in info["idxs"]
                if np.isfinite(pred_d[i])
            }
            stores["D"][symbol] = pockets_from_scores_full(info["trace"], scores_d)
            kde_e = kde_full(info["trace"], scores_c, bandwidth=8.0)
            keys = []
            for pocket in kde_e:
                feat = cluster_shape_features(pocket, info["trace"], scores_c)
                keys.append(feat.get("score_sum"))
            stores["E"][symbol] = rerank_pockets(kde_e, keys)
        pack.setdefault("_fold_bandwidth", []).append({"fold": fold, "A_bandwidth": h_a})
    pack["_score_c"] = scores_by_symbol(pack, score_from_distance(pred_c))
    pack["_score_d"] = scores_by_symbol(
        pack,
        np.asarray(
            [float(pred_d[i]) if np.isfinite(pred_d[i]) else np.nan for i in range(n)],
            dtype=float,
        ),
    )
    return stores


def method_scores(
    method: str,
    symbol: str,
    *,
    v3_scores: dict[int, float],
    score_c: dict[str, dict[int, float]],
    score_d: dict[str, dict[int, float]],
    pockets: list[dict[str, Any]],
) -> dict[int, float] | None:
    if method in {"baseline", "A", "B", "A6", "A8", "A10", "random"}:
        return v3_scores
    if method in {"C", "E"}:
        return score_c.get(symbol) or {}
    if method == "D":
        return score_d.get(symbol) or {}
    if method in {"fpocket", "p2rank"}:
        return tool_residue_scores(pockets)
    if method == "oracle":
        return None
    return v3_scores


def summarize_method(rows: list[dict[str, Any]]) -> dict[str, Any]:
    m1_rec = [r["M1"].get("rec_contact") for r in rows]
    m1_prec = [r["M1"].get("prec_contact") for r in rows]
    m1_ca5 = [r["M1"].get("frac_ca5") for r in rows]
    m1_ca6 = [r["M1"].get("frac_ca6") for r in rows]
    m2_j = [r["M2"].get("jaccard") for r in rows]
    m2_p = [r["M2"].get("precision") for r in rows]
    m2_r = [r["M2"].get("recall") for r in rows]
    m3_hits = [r["M3"].get("hit") for r in rows]
    m3_dist = [r["M3"].get("min_dist") for r in rows]
    n_m3 = sum(1 for v in m3_hits if v is not None)
    n_hit = sum(int(v) for v in m3_hits if v is not None)
    return {
        "n_proteins": len(rows),
        "M1": {
            "mean_rec_contact": _mean(m1_rec),
            "mean_prec_contact": _mean(m1_prec),
            "mean_frac_ca5": _mean(m1_ca5),
            "mean_frac_ca6": _mean(m1_ca6),
            "n_rec": sum(v is not None for v in m1_rec),
            "n_ca6": sum(v is not None for v in m1_ca6),
        },
        "M2": {
            "mean_jaccard": _mean(m2_j),
            "mean_precision": _mean(m2_p),
            "mean_recall": _mean(m2_r),
            "n": sum(v is not None for v in m2_j),
        },
        "M3": {
            "n": n_m3,
            "n_hit": n_hit,
            "rate": None if n_m3 == 0 else n_hit / n_m3,
            "median_min_dist": _median(m3_dist),
            "radius_angstrom": DCA_RADIUS,
            "top_n": CLUSTER_TOP_N,
        },
        "scalars": {
            "M1": _mean(m1_rec),
            "M2": _mean(m2_j),
            "M3": None if n_m3 == 0 else n_hit / n_m3,
        },
        "per_protein": {
            "M1": m1_rec,
            "M2": m2_j,
            "M3": m3_hits,
        },
    }


def eval_symbol(
    *,
    scores: dict[int, float] | None,
    pockets: list[dict[str, Any]],
    info: dict[str, Any],
    ligand_xyz: np.ndarray | None,
) -> dict[str, Any]:
    return protein_metrics(
        scores=scores,
        pockets=pockets,
        positives=info["positives"],
        ca_by_pos=info["ca_by_pos"],
        ligand_xyz=ligand_xyz,
        n_res=info["n_res"],
    )


def adoption_block(model_sum: dict[str, Any], random_sum: dict[str, Any], oracle_sum: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    all_ok = True
    for mid in METRIC_IDS:
        model_vals = model_sum["per_protein"][mid]
        rand_vals = random_sum["per_protein"][mid]
        gate = paired_mean_delta_ci(rand_vals, model_vals, n_boot=N_BOOT, seed=BOOT_SEED)
        rec = adoption_pass(
            model_sum["scalars"][mid],
            random_sum["scalars"][mid],
            oracle_sum["scalars"][mid],
            delta_ci=gate.get("delta_ci"),
            oracle_frac=ADOPT_ORACLE_FRAC,
        )
        rec["paired_vs_random"] = {k: gate[k] for k in ("n", "base", "new", "delta", "delta_ci", "n_boot")}
        out[mid] = rec
        all_ok = all_ok and bool(rec["passed"])
    out["passed_all"] = bool(all_ok)
    return out


def slim_summary(sum_rec: dict[str, Any]) -> dict[str, Any]:
    return {
        "n_proteins": sum_rec["n_proteins"],
        "M1_mean_rec_contact": sum_rec["M1"]["mean_rec_contact"],
        "M1_mean_prec_contact": sum_rec["M1"]["mean_prec_contact"],
        "M1_mean_frac_ca5": sum_rec["M1"]["mean_frac_ca5"],
        "M1_mean_frac_ca6": sum_rec["M1"]["mean_frac_ca6"],
        "M2_mean_jaccard": sum_rec["M2"]["mean_jaccard"],
        "M3_hit": {"n": sum_rec["M3"]["n"], "n_hit": sum_rec["M3"]["n_hit"], "rate": sum_rec["M3"]["rate"]},
        "M3_median_min_dist": sum_rec["M3"]["median_min_dist"],
    }


def evaluate(pack: dict[str, Any], oof: np.ndarray) -> dict[str, Any]:
    leak = [c for c in residue_feature_cols() if "fpocket" in c.lower() or "p2rank" in c.lower()]
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    pack["_x_res"] = __import__("pipeline.l2_v4_data", fromlist=["feature_matrix"]).feature_matrix(pack, residue_feature_cols())
    index = protein_index(pack)
    symbols = sorted(index)
    heavies = load_ligand_heavies(symbols)
    n_heavies = sum(1 for s in symbols if heavies.get(s) is not None)
    score_maps = scores_by_symbol(pack, oof)
    print({"stage": "pockets", "n_proteins": len(symbols), "n_with_ligand_heavies": n_heavies}, flush=True)
    stores = collect_pockets(pack, oof)
    score_c = pack.get("_score_c") or {}
    score_d = pack.get("_score_d") or {}

    rng = np.random.default_rng(BOOT_SEED)
    random_pockets: dict[str, list[dict[str, Any]]] = {}
    random_scores: dict[str, dict[int, float]] = {}
    oracle_pockets: dict[str, list[dict[str, Any]]] = {}
    oracle_scores_map: dict[str, dict[int, float]] = {}
    for symbol in symbols:
        info = index[symbol]
        v3 = score_maps.get(symbol) or {}
        shuffled = permute_scores(v3, rng)
        random_scores[symbol] = shuffled
        random_pockets[symbol] = pockets_from_scores_full(info["trace"], shuffled)
        oracle_pockets[symbol] = oracle_pockets_full(info["trace"], info["positives"])
        oracle_scores_map[symbol] = {p: 1.0 if p in info["positives"] else 0.0 for p in info["all_pos"]}

    def rows_for(method: str) -> list[dict[str, Any]]:
        recs = []
        for symbol in symbols:
            info = index[symbol]
            if method == "random":
                pockets = random_pockets[symbol]
                scores = random_scores[symbol]
            elif method == "oracle":
                pockets = oracle_pockets[symbol]
                scores = oracle_scores_map[symbol]
            else:
                pockets = stores[method].get(symbol) or []
                scores = method_scores(
                    method,
                    symbol,
                    v3_scores=score_maps.get(symbol) or {},
                    score_c=score_c,
                    score_d=score_d,
                    pockets=pockets,
                )
            recs.append(eval_symbol(scores=scores, pockets=pockets, info=info, ligand_xyz=heavies.get(symbol)))
        return recs

    oracle_rows = rows_for("oracle")
    random_rows = rows_for("random")
    oracle_sum = summarize_method(oracle_rows)
    random_sum = summarize_method(random_rows)

    methods: dict[str, dict[str, Any]] = {
        "oracle": {"id": "oracle", "role": "upper_bound", "summary": slim_summary(oracle_sum), "adoption": None},
        "random": {"id": "random", "role": "shuffled_v3_oof", "summary": slim_summary(random_sum), "adoption": None},
    }
    official = None
    for cid in ["baseline"] + CANDIDATE_IDS:
        recs = rows_for(cid)
        summed = summarize_method(recs)
        adopt = adoption_block(summed, random_sum, oracle_sum)
        methods[cid] = {
            "id": cid,
            "role": "landfall_v3best_cluster" if cid == "baseline" else "v4_candidate",
            "summary": slim_summary(summed),
            "adoption": adopt,
            "passed": bool(adopt["passed_all"]),
        }
        print(
            {
                "id": cid,
                "M1": summed["scalars"]["M1"],
                "M2": summed["scalars"]["M2"],
                "M3": summed["scalars"]["M3"],
                "passed": adopt["passed_all"],
            },
            flush=True,
        )
        if cid in {"baseline", "A", "B", "C", "D", "E"} and adopt["passed_all"]:
            if official is None:
                official = cid

    fp_rows: list[dict[str, Any]] = []
    pr_rows: list[dict[str, Any]] = []
    lf_fp: list[dict[str, Any]] = []
    lf_pr: list[dict[str, Any]] = []
    n_fp = n_pr = 0
    for symbol in symbols:
        info = index[symbol]
        tools = _load_tool_pockets(str(info["acc"])) if info["acc"] else {"fpocket": None, "p2rank": None}
        if tools["fpocket"] is not None:
            n_fp += 1
            fp_rows.append(eval_symbol(scores=None, pockets=tools["fpocket"], info=info, ligand_xyz=heavies.get(symbol)))
            lf_fp.append(eval_symbol(scores=score_maps.get(symbol) or {}, pockets=stores["baseline"][symbol], info=info, ligand_xyz=heavies.get(symbol)))
        if tools["p2rank"] is not None:
            n_pr += 1
            pr_rows.append(eval_symbol(scores=None, pockets=tools["p2rank"], info=info, ligand_xyz=heavies.get(symbol)))
            lf_pr.append(eval_symbol(scores=score_maps.get(symbol) or {}, pockets=stores["baseline"][symbol], info=info, ligand_xyz=heavies.get(symbol)))

    return {
        "n_proteins": len(symbols),
        "n_with_ligand_heavies": n_heavies,
        "oracle": methods["oracle"],
        "random": methods["random"],
        "baseline": methods["baseline"],
        "candidates": [methods[cid] for cid in CANDIDATE_IDS],
        "any_passed": official is not None,
        "passed_ids": [cid for cid in ["baseline"] + CANDIDATE_IDS if methods[cid]["passed"]],
        "external_fpocket": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_fp,
            "summary": None if not fp_rows else slim_summary(summarize_method(fp_rows)),
            "landfall_baseline_on_same": None if not lf_fp else slim_summary(summarize_method(lf_fp)),
        },
        "external_p2rank": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_pr,
            "summary": None if not pr_rows else slim_summary(summarize_method(pr_rows)),
            "landfall_baseline_on_same": None if not lf_pr else slim_summary(summarize_method(lf_pr)),
        },
        "fold_info": pack.get("_fold_bandwidth") or [],
    }


def write_txt(payload: dict[str, Any]) -> str:
    b = payload["baseline"]["summary"]
    o = payload["oracle"]["summary"]
    r = payload["random"]["summary"]
    fp = payload["external_fpocket"]
    pr = payload["external_p2rank"]
    lines = [
        "L2 v6 pocket metrics (pre-registered)",
        "Train proteins only. Frozen 32 not scored. Research/teaching only.",
        "",
        OLD_CENTER_HIT_NOTE,
        "产品不得据此宣称“预测口袋位置”，除非预登记采纳规则通过",
        f"（相对随机 bootstrap CI 下界>0 且达到 oracle 的 {ADOPT_ORACLE_FRAC:.0%}）。",
        "",
        f"Plan {PLAN_PATH}",
        f"n_proteins={payload['n_proteins']} n_ligand_heavies={payload['n_with_ligand_heavies']}",
        f"M1=top-10% contact recall; M2=top-3 cluster Jaccard; M3=center-to-ligand-atom hit @{DCA_RADIUS:.0f}A top-{CLUSTER_TOP_N}",
        "",
        "Headline (mean over train proteins)",
        f"- M1 rec_contact  model={_fmt(b['M1_mean_rec_contact'])}  oracle={_fmt(o['M1_mean_rec_contact'])}  random={_fmt(r['M1_mean_rec_contact'])}  fpocket={_fmt((fp.get('summary') or {}).get('M1_mean_rec_contact'))}",
        f"- M2 jaccard      model={_fmt(b['M2_mean_jaccard'])}  oracle={_fmt(o['M2_mean_jaccard'])}  random={_fmt(r['M2_mean_jaccard'])}  fpocket={_fmt((fp.get('summary') or {}).get('M2_mean_jaccard'))}",
        f"- M3 atom-hit     model={_fmt(b['M3_hit']['rate'])} ({b['M3_hit']['n_hit']}/{b['M3_hit']['n']})  oracle={_fmt(o['M3_hit']['rate'])} ({o['M3_hit']['n_hit']}/{o['M3_hit']['n']})  random={_fmt(r['M3_hit']['rate'])} ({r['M3_hit']['n_hit']}/{r['M3_hit']['n']})  fpocket={_fmt((fp.get('summary') or {}).get('M3_hit', {}).get('rate'))}",
        "",
        f"Adoption (all of M1/M2/M3): baseline={'PASS' if payload['baseline']['passed'] else 'FAIL'}  passed_ids={payload['passed_ids'] or []}",
        "Product claim of pocket location: no" if not payload["any_passed"] else "Adoption passed on train fold only; still not a clinical/product claim.",
        "",
        "M1 extras (baseline): "
        f"prec_contact={_fmt(b['M1_mean_prec_contact'])} frac_ca5={_fmt(b['M1_mean_frac_ca5'])} frac_ca6={_fmt(b['M1_mean_frac_ca6'])}",
        f"M3 median min-dist A: model={_fmt(b['M3_median_min_dist'])} oracle={_fmt(o['M3_median_min_dist'])} random={_fmt(r['M3_median_min_dist'])}",
        "",
        "Candidates A-E (and A6/A8/A10)",
    ]
    for rec in payload["candidates"]:
        s = rec["summary"]
        ad = rec["adoption"] or {}
        lines.append(
            f"- {rec['id']}: M1={_fmt(s['M1_mean_rec_contact'])} M2={_fmt(s['M2_mean_jaccard'])} "
            f"M3={_fmt(s['M3_hit']['rate'])} ({s['M3_hit']['n_hit']}/{s['M3_hit']['n']}) "
            f"pass={ad.get('passed_all')} "
            f"M1_ok={((ad.get('M1') or {}).get('passed'))} M2_ok={((ad.get('M2') or {}).get('passed'))} M3_ok={((ad.get('M3') or {}).get('passed'))}"
        )
    lines.extend(
        [
            "",
            "External tools (cache only; not features)",
            f"- fpocket n={fp.get('n_proteins_with_cache')} M1={_fmt((fp.get('summary') or {}).get('M1_mean_rec_contact'))} "
            f"M2={_fmt((fp.get('summary') or {}).get('M2_mean_jaccard'))} M3={_fmt((fp.get('summary') or {}).get('M3_hit', {}).get('rate'))}",
            f"  landfall_on_same M1={_fmt((fp.get('landfall_baseline_on_same') or {}).get('M1_mean_rec_contact'))} "
            f"M2={_fmt((fp.get('landfall_baseline_on_same') or {}).get('M2_mean_jaccard'))} "
            f"M3={_fmt(((fp.get('landfall_baseline_on_same') or {}).get('M3_hit') or {}).get('rate'))}",
            f"- P2Rank n={pr.get('n_proteins_with_cache')} M1={_fmt((pr.get('summary') or {}).get('M1_mean_rec_contact'))} "
            f"M2={_fmt((pr.get('summary') or {}).get('M2_mean_jaccard'))} M3={_fmt((pr.get('summary') or {}).get('M3_hit', {}).get('rate'))}",
            f"  landfall_on_same M1={_fmt((pr.get('landfall_baseline_on_same') or {}).get('M1_mean_rec_contact'))} "
            f"M2={_fmt((pr.get('landfall_baseline_on_same') or {}).get('M2_mean_jaccard'))} "
            f"M3={_fmt(((pr.get('landfall_baseline_on_same') or {}).get('M3_hit') or {}).get('rate'))}",
            "",
            "Old 4A centroid center-hit is not reported as a gate here. See results/l2_v4_gate.json.",
            "Research/teaching only. Not a clinical conclusion.",
        ]
    )
    return "\n".join(lines) + "\n"


def fill_plan(payload: dict[str, Any]) -> None:
    path = ROOT / PLAN_PATH
    text = path.read_text(encoding="utf-8")
    marker = "## 训练折结果（跑完后填，来自 `results/l2_v6_pocket_metric.json`）"
    b = payload["baseline"]["summary"]
    o = payload["oracle"]["summary"]
    r = payload["random"]["summary"]
    fp_s = payload["external_fpocket"].get("summary") or {}
    pr_s = payload["external_p2rank"].get("summary") or {}
    rows = []
    for rec in [payload["baseline"]] + payload["candidates"]:
        s = rec["summary"]
        ad = rec.get("adoption") or {}
        rows.append(
            f"| {rec['id']} | {_fmt(s['M1_mean_rec_contact'])} | {_fmt(s['M2_mean_jaccard'])} | "
            f"{_fmt(s['M3_hit']['rate'])} ({s['M3_hit']['n_hit']}/{s['M3_hit']['n']}) | "
            f"{'是' if rec.get('passed') else '否'} |"
        )
    block = "\n".join(
        [
            marker,
            "",
            OLD_CENTER_HIT_NOTE,
            "产品不得据此宣称“预测口袋位置”。" + ("采纳规则未通过。" if not payload["any_passed"] else "仅训练折通过预登记规则，仍非产品/临床结论。"),
            "",
            f"n={payload['n_proteins']}，有配体重原子 {payload['n_with_ligand_heavies']}。fpocket 缓存 n={payload['external_fpocket']['n_proteins_with_cache']}，P2Rank n={payload['external_p2rank']['n_proteins_with_cache']}。",
            "",
            "| 对照 | M1 rec | M2 Jaccard | M3 atom-hit@6Å |",
            "|---|---|---|---|",
            f"| oracle | {_fmt(o['M1_mean_rec_contact'])} | {_fmt(o['M2_mean_jaccard'])} | {_fmt(o['M3_hit']['rate'])} ({o['M3_hit']['n_hit']}/{o['M3_hit']['n']}) |",
            f"| random | {_fmt(r['M1_mean_rec_contact'])} | {_fmt(r['M2_mean_jaccard'])} | {_fmt(r['M3_hit']['rate'])} ({r['M3_hit']['n_hit']}/{r['M3_hit']['n']}) |",
            f"| fpocket | {_fmt(fp_s.get('M1_mean_rec_contact'))} | {_fmt(fp_s.get('M2_mean_jaccard'))} | {_fmt((fp_s.get('M3_hit') or {}).get('rate'))} |",
            f"| P2Rank | {_fmt(pr_s.get('M1_mean_rec_contact'))} | {_fmt(pr_s.get('M2_mean_jaccard'))} | {_fmt((pr_s.get('M3_hit') or {}).get('rate'))} |",
            "",
            "| id | M1 rec | M2 Jaccard | M3 atom-hit@6Å | 采纳 |",
            "|---|---|---|---|---|",
            *rows,
            "",
            f"baseline 采纳={payload['baseline']['passed']}；通过的 id={payload['passed_ids'] or []}。",
            f"M1 额外：baseline prec_contact={_fmt(b['M1_mean_prec_contact'])} frac_ca5={_fmt(b['M1_mean_frac_ca5'])} frac_ca6={_fmt(b['M1_mean_frac_ca6'])}。",
            "未打冻结测试。弱结果如实保留。",
            "",
        ]
    )
    if marker not in text:
        path.write_text(text.rstrip() + "\n\n" + block, encoding="utf-8")
        return
    head, _tail = text.split(marker, 1)
    path.write_text(head.rstrip() + "\n\n" + block, encoding="utf-8")


def main() -> int:
    ensure_dirs()
    print({"stage": "build"}, flush=True)
    pack = load_pack()
    frozen = set(pack.get("frozen") or [])
    if any(str(r.get("symbol")) in frozen or str(r.get("uniprot")) in frozen for r in pack["rows"]):
        raise RuntimeError("frozen 32 leaked into L2 v6 train pack")
    print({"stage": "oof", "n": len(pack["rows"]), "n_proteins": len(pack["train_symbols"])}, flush=True)
    oof = load_or_compute_v3_oof(pack)
    print({"stage": "metrics"}, flush=True)
    evaled = evaluate(pack, oof)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "plan": PLAN_PATH,
        "status": "ok",
        "metric_revision": True,
        "old_center_hit_unchanged": True,
        "product_may_claim_pocket_location": False,
        "official_test_used": False,
        "model_version_unchanged": "l2-evo-0.1",
        "n": len(pack["rows"]),
        "n_proteins": evaled["n_proteins"],
        "n_pos": int(pack["y"].sum()),
        "skipped_frozen_label_rows": pack["skipped_frozen"],
        "n_with_ligand_heavies": evaled["n_with_ligand_heavies"],
        "protocol": {
            "M1": "top-10% residue contact recall vs true binding residues; also prec and CA-to-ligand-atom 5/6A",
            "M2": "top-3 cluster residue Jaccard vs true binding residues",
            "M3": f"top-3 pocket center within {DCA_RADIUS} A of any mapped ligand heavy atom",
            "not": "not 4A centroid center-hit; not DCA-4A product claim",
            "top_frac": TOP_FRAC,
            "adoption": {
                "vs_random_bootstrap_ci_lo_positive": True,
                "oracle_frac": ADOPT_ORACLE_FRAC,
                "all_of": list(METRIC_IDS),
                "seed": BOOT_SEED,
                "n_boot": N_BOOT,
            },
        },
        "note": OLD_CENTER_HIT_NOTE + " Train proteins only. Frozen 32 not scored. fpocket/P2Rank are not features. Research/teaching only.",
        "oracle": evaled["oracle"],
        "random": evaled["random"],
        "baseline": evaled["baseline"],
        "candidates": evaled["candidates"],
        "any_passed": evaled["any_passed"],
        "passed_ids": evaled["passed_ids"],
        "external_fpocket": evaled["external_fpocket"],
        "external_p2rank": evaled["external_p2rank"],
        "fold_info": evaled["fold_info"],
    }
    if not payload["any_passed"]:
        payload["product_may_claim_pocket_location"] = False
    (RESULTS / "l2_v6_pocket_metric.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n",
        encoding="utf-8",
    )
    txt = write_txt(payload)
    (RESULTS / "l2_v6_pocket_metric.txt").write_text(txt, encoding="utf-8")
    fill_plan(payload)
    print(txt, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
