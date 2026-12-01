"""L2 v4 pocket-center diagnosis on train proteins only. Frozen 32 not scored."""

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

from landfall.l2_v4_pockets import (  # noqa: E402
    HIT_RADIUS,
    TOP_FRAC,
    hits_at_k,
    local_mean_pockets,
    min_pocket_ligand_dist,
    nearest_ligand_dist,
    oracle_pockets_from_positives,
    protein_hit,
    single_mean_pocket,
)
from landfall.pockets import pocket_center_hit  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.l2_v2_gate import _agg_loc, _load_tool_pockets, _loc_row  # noqa: E402
from pipeline.l2_v4_data import load_or_compute_v3_oof, load_pack, scores_by_symbol  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import pockets_from_scores  # noqa: E402

CENTER_MODE = "mean"
KS = (1, 3, 5)


def _fmt(v: Any, digits: int = 4) -> str:
    if v is None:
        return "NA"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    try:
        return f"{float(v):.{digits}f}"
    except (TypeError, ValueError):
        return str(v)


def _median(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.median(np.asarray(values, dtype=float)))


def _mean(values: list[float]) -> float | None:
    if not values:
        return None
    return float(np.mean(np.asarray(values, dtype=float)))


def _rate(n: int, d: int) -> float | None:
    if d == 0:
        return None
    return n / d


def _xyz_row(row: dict[str, Any]) -> tuple[float, float, float] | None:
    try:
        return (float(row["ca_x"]), float(row["ca_y"]), float(row["ca_z"]))
    except (TypeError, ValueError, KeyError):
        return None


def _hit_summary(rows: list[dict[str, Any]], key: str) -> dict[str, Any]:
    n = len(rows)
    n_hit = sum(int(r.get(key) or 0) for r in rows)
    return {"n": n, "n_hit": n_hit, "rate": _rate(n_hit, n)}


def diagnose(pack: dict[str, Any], oof: np.ndarray) -> dict[str, Any]:
    rows: list[dict[str, Any]] = pack["rows"]
    traces: dict[str, list] = pack["traces"]
    genes: dict[str, dict[str, Any]] = pack["genes"]
    y = np.asarray(pack["y"], dtype=np.int32)
    by_sym: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by_sym[str(row["symbol"])].append(i)
    score_maps = scores_by_symbol(pack, oof)

    protocol = {
        "score": "L2 v3 best OOF residue probability (spatial+rankz+embed32+pocket2s)",
        "clustering": "pockets_from_scores / cluster_pockets",
        "top_frac": TOP_FRAC,
        "cluster_link_ca_angstrom": 6.0,
        "center_mode": CENTER_MODE,
        "center_definition": "mean of cluster residue CA coordinates in AlphaFold",
        "ligand_centers": "ligand_centers_af (ligand heavy-atom centroids mapped onto AF)",
        "hit": "pocket_center_hit: a top-N predicted center within 4.0 A of a ligand_centers_af point",
        "protein_hit": "n_hit > 0",
        "gate_top_n": 3,
        "note": "Not DCA (any heavy). Not experimental PDB frame. Frozen 32 not scored.",
    }

    per: list[dict[str, Any]] = []
    n_centers_total = 0
    n_with_centers = 0
    pos_in_top = 0
    n_pos = 0
    fp_rows: list[dict[str, Any]] = []
    pr_rows: list[dict[str, Any]] = []
    lf_on_fp: list[dict[str, Any]] = []
    lf_on_pr: list[dict[str, Any]] = []
    n_fp = 0
    n_pr = 0

    for symbol, idxs in sorted(by_sym.items()):
        gene = genes.get(symbol) or {}
        acc = gene.get("uniprot") or rows[idxs[0]].get("uniprot")
        positives = {int(x) for x in gene.get("positive_positions") or []}
        if not positives:
            positives = {int(rows[i]["protein_pos"]) for i in idxs if int(rows[i]["y"]) == 1}
        centers = list(gene.get("ligand_centers_af") or [])
        trace = traces.get(symbol) or []
        scores = score_maps.get(symbol) or {}
        pockets = pockets_from_scores(trace, scores, top_frac=TOP_FRAC, center_mode=CENTER_MODE) if scores else []
        rec_k = hits_at_k(pockets, centers, ks=KS, radius=HIT_RADIUS)
        n_res = len(idxs)
        n_pos_p = sum(int(rows[i]["y"]) for i in idxs)
        n_pos += n_pos_p
        finite_scores = [(int(rows[i]["protein_pos"]), float(oof[i])) for i in idxs if np.isfinite(oof[i])]
        n_top = max(12, int(round(len(finite_scores) * TOP_FRAC))) if finite_scores else 0
        n_top = min(n_top, len(finite_scores))
        top_pos = {p for p, _s in sorted(finite_scores, key=lambda t: -t[1])[:n_top]}
        n_pos_top = len(positives & top_pos)
        pos_in_top += n_pos_top
        frac_pos_top = None if n_pos_p == 0 else n_pos_top / n_pos_p
        if centers:
            n_with_centers += 1
            n_centers_total += len(centers)
        hit1 = int((rec_k.get(1) or {}).get("n_hit") or 0) > 0
        hit3 = int((rec_k.get(3) or {}).get("n_hit") or 0) > 0
        hit5 = int((rec_k.get(5) or {}).get("n_hit") or 0) > 0
        hit_any = int((rec_k.get(-1) or {}).get("n_hit") or 0) > 0
        d1 = min_pocket_ligand_dist(pockets, centers, top_n=1)
        d3 = min_pocket_ligand_dist(pockets, centers, top_n=3)
        d_any = min_pocket_ligand_dist(pockets, centers, top_n=None)
        oracle = oracle_pockets_from_positives(trace, positives)
        oracle_hit3 = protein_hit(oracle, centers, top_n=3)
        oracle_any = protein_hit(oracle, centers, top_n=max(len(oracle), 1))
        oracle_single = protein_hit(single_mean_pocket(trace, positives), centers, top_n=1)
        local8 = local_mean_pockets(trace, positives, centers, neighbor_r=8.0)
        local10 = local_mean_pockets(trace, positives, centers, neighbor_r=10.0)
        local8_hit = protein_hit(local8, centers, top_n=max(len(local8), 1))
        local10_hit = protein_hit(local10, centers, top_n=max(len(local10), 1))
        oracle_d = min_pocket_ligand_dist(oracle, centers, top_n=None)
        pos_dists: list[float] = []
        for i in idxs:
            if int(rows[i]["y"]) != 1:
                continue
            xyz = _xyz_row(rows[i])
            if xyz is None or not centers:
                continue
            d = nearest_ligand_dist(xyz, centers)
            if d is not None:
                pos_dists.append(d)
        primary = "other"
        if not pockets:
            primary = "no_cluster"
        elif hit_any and not hit3:
            primary = "wrong_cluster"
        elif d_any is not None and d_any > HIT_RADIUS and d_any <= 8.0:
            primary = "center_offset"
        elif (frac_pos_top is not None and frac_pos_top < 0.2) or (n_pos_p > 0 and n_pos_top == 0):
            primary = "low_score"
        elif d_any is not None and d_any > 8.0:
            primary = "center_offset"
        flags = {
            "wrong_cluster": bool(hit_any and not hit3),
            "center_offset": bool(d_any is not None and d_any > HIT_RADIUS),
            "low_score": bool((frac_pos_top is not None and frac_pos_top < 0.2) or (n_pos_p > 0 and n_pos_top == 0)),
            "multi_pocket": bool(len(centers) >= 2),
            "large_protein": False,
        }
        rec = {
            "symbol": symbol,
            "uniprot": acc,
            "n_res": n_res,
            "n_pos": n_pos_p,
            "n_centers": len(centers),
            "n_clusters": len(pockets),
            "hit_top1": int(hit1),
            "hit_top3": int(hit3),
            "hit_top5": int(hit5),
            "hit_any": int(hit_any),
            "min_dist_top1": d1,
            "min_dist_top3": d3,
            "min_dist_any": d_any,
            "frac_pos_in_top10": frac_pos_top,
            "n_pos_in_top10": n_pos_top,
            "oracle_hit_top3": oracle_hit3,
            "oracle_hit_any": oracle_any,
            "oracle_single_mean_hit": oracle_single,
            "oracle_local8_hit": local8_hit,
            "oracle_local10_hit": local10_hit,
            "oracle_min_dist": oracle_d,
            "median_pos_dist_to_ligand": _median(pos_dists),
            "primary_fail": None if hit3 else primary,
            "flags": flags,
        }
        loc = _loc_row(pockets, positives, centers)
        rec["center_hit_4A"] = loc.get("center_hit_4A")
        rec["protein_hit"] = loc.get("protein_hit")
        per.append(rec)
        tools = _load_tool_pockets(str(acc)) if acc else {"fpocket": None, "p2rank": None}
        if tools["fpocket"] is not None:
            n_fp += 1
            rec_fp = {"symbol": symbol, **_loc_row(tools["fpocket"], positives, centers)}
            rec_fp["hit_top1"] = protein_hit(tools["fpocket"], centers, top_n=1)
            rec_fp["hit_top3"] = protein_hit(tools["fpocket"], centers, top_n=3)
            fp_rows.append(rec_fp)
            lf_on_fp.append({"symbol": symbol, **loc})
        if tools["p2rank"] is not None:
            n_pr += 1
            rec_pr = {"symbol": symbol, **_loc_row(tools["p2rank"], positives, centers)}
            rec_pr["hit_top1"] = protein_hit(tools["p2rank"], centers, top_n=1)
            rec_pr["hit_top3"] = protein_hit(tools["p2rank"], centers, top_n=3)
            pr_rows.append(rec_pr)
            lf_on_pr.append({"symbol": symbol, **loc})

    n_res_arr = np.array([r["n_res"] for r in per], dtype=float)
    q2 = float(np.median(n_res_arr)) if len(n_res_arr) else 0.0
    q_hi = float(np.quantile(n_res_arr, 2.0 / 3.0)) if len(n_res_arr) else 0.0
    for rec in per:
        rec["flags"]["large_protein"] = bool(rec["n_res"] >= q_hi)
        rec["size_bin"] = "large" if rec["n_res"] >= q_hi else ("small" if rec["n_res"] < q2 else "mid")

    def subset(name: str, mask) -> dict[str, Any]:
        picked = [r for r, m in zip(per, mask) if m]
        return {
            "name": name,
            "n": len(picked),
            "hit_top1": _hit_summary(picked, "hit_top1"),
            "hit_top3": _hit_summary(picked, "hit_top3"),
            "hit_top5": _hit_summary(picked, "hit_top5"),
            "hit_any": _hit_summary(picked, "hit_any"),
        }

    masks = {
        "all": [True] * len(per),
        "multi_pocket_ge2": [bool(r["flags"]["multi_pocket"]) for r in per],
        "single_pocket": [not bool(r["flags"]["multi_pocket"]) for r in per],
        "large_protein": [bool(r["flags"]["large_protein"]) for r in per],
        "not_large": [not bool(r["flags"]["large_protein"]) for r in per],
    }
    strata = {k: subset(k, v) for k, v in masks.items()}

    fail_counts = defaultdict(int)
    flag_counts = defaultdict(int)
    n_miss = 0
    for rec in per:
        if rec["hit_top3"]:
            continue
        n_miss += 1
        fail_counts[rec["primary_fail"] or "other"] += 1
        for k, v in rec["flags"].items():
            if v:
                flag_counts[k] += 1

    dist_top3 = [r["min_dist_top3"] for r in per if r["min_dist_top3"] is not None]
    dist_any = [r["min_dist_any"] for r in per if r["min_dist_any"] is not None]
    oracle_d = [r["oracle_min_dist"] for r in per if r["oracle_min_dist"] is not None]
    pos_med = [r["median_pos_dist_to_ligand"] for r in per if r["median_pos_dist_to_ligand"] is not None]
    frac_top = [r["frac_pos_in_top10"] for r in per if r["frac_pos_in_top10"] is not None]

    oracle = {
        "cluster_true_pos_top3": _hit_summary(per, "oracle_hit_top3"),
        "cluster_true_pos_any": _hit_summary(per, "oracle_hit_any"),
        "single_mean_all_pos": _hit_summary(per, "oracle_single_mean_hit"),
        "local_mean_8A": _hit_summary(per, "oracle_local8_hit"),
        "local_mean_10A": _hit_summary(per, "oracle_local10_hit"),
        "median_oracle_center_to_ligand": _median(oracle_d),
        "median_true_pos_ca_to_ligand": _median(pos_med),
        "frac_oracle_min_dist_le4": _rate(sum(1 for d in oracle_d if d <= 4.0), len(oracle_d)),
        "frac_oracle_min_dist_le6": _rate(sum(1 for d in oracle_d if d <= 6.0), len(oracle_d)),
        "frac_oracle_min_dist_le8": _rate(sum(1 for d in oracle_d if d <= 8.0), len(oracle_d)),
        "frac_oracle_min_dist_le10": _rate(sum(1 for d in oracle_d if d <= 10.0), len(oracle_d)),
    }
    too_strict = bool(
        (oracle["cluster_true_pos_top3"].get("rate") or 0) < 0.20
        or (oracle["median_oracle_center_to_ligand"] or 0) > 4.0
    )

    stored_v3 = {}
    pocket_path = RESULTS / "l2_v3_pocket_train.json"
    if pocket_path.exists():
        stored_v3 = json.loads(pocket_path.read_text(encoding="utf-8"))
    stored_v2 = {}
    v2_path = RESULTS / "l2_v2_pocket_train.json"
    if v2_path.exists():
        stored_v2 = json.loads(v2_path.read_text(encoding="utf-8"))

    baseline = {
        "this_run_oof": {
            "hit_top1": _hit_summary(per, "hit_top1"),
            "hit_top3": _hit_summary(per, "hit_top3"),
            "hit_top5": _hit_summary(per, "hit_top5"),
            "hit_any": _hit_summary(per, "hit_any"),
            "median_min_dist_top3": _median(dist_top3),
            "median_min_dist_any": _median(dist_any),
            "median_frac_pos_in_top10": _median(frac_top),
            "n_pos_in_top10": pos_in_top,
            "n_pos": int(n_pos),
        },
        "results_l2_v3_pocket_train": (stored_v3.get("landfall_best") or {}),
        "results_l2_v2_pocket_train": (stored_v2.get("landfall_best") or {}),
    }

    external = {
        "fpocket": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_fp,
            "metrics": None if not fp_rows else _agg_loc(fp_rows),
            "hit_top1": _hit_summary(fp_rows, "hit_top1") if fp_rows else None,
            "hit_top3": _hit_summary(fp_rows, "hit_top3") if fp_rows else None,
            "landfall_on_same": None if not lf_on_fp else _agg_loc(lf_on_fp),
        },
        "p2rank": {
            "role": "external_baseline",
            "n_proteins_with_cache": n_pr,
            "metrics": None if not pr_rows else _agg_loc(pr_rows),
            "hit_top1": _hit_summary(pr_rows, "hit_top1") if pr_rows else None,
            "hit_top3": _hit_summary(pr_rows, "hit_top3") if pr_rows else None,
            "landfall_on_same": None if not lf_on_pr else _agg_loc(lf_on_pr),
        },
        "note": "Same center-hit protocol. Not features. Missing caches omitted.",
    }

    doc = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "official_test_used": False,
        "n_train_proteins": len(per),
        "n_residues": len(rows),
        "n_pos": int(y.sum()),
        "n_proteins_with_ligand_centers": n_with_centers,
        "n_ligand_centers": n_centers_total,
        "protocol": protocol,
        "oracle": oracle,
        "criterion_too_strict": too_strict,
        "baseline": baseline,
        "failure": {
            "n_miss_top3": n_miss,
            "primary": dict(fail_counts),
            "flag_overlap_on_misses": dict(flag_counts),
            "strata": strata,
        },
        "external": external,
        "proteins": per,
        "note": "Train proteins only. Frozen 32 not scored. Research/teaching only. Numbers from results/ or this run.",
    }
    return doc


def render_txt(doc: dict[str, Any]) -> str:
    p = doc["protocol"]
    o = doc["oracle"]
    b = doc["baseline"]["this_run_oof"]
    stored = doc["baseline"]["results_l2_v3_pocket_train"]
    fail = doc["failure"]
    ext = doc["external"]
    lines = [
        "L2 v4 pocket-center diagnosis",
        "Train proteins only. Frozen 32 not scored. Research/teaching only.",
        "",
        "Sources",
        "- results/l2_v3_pocket_train.json landfall_best "
        f"{stored.get('n_proteins_with_center_hit')}/{stored.get('n_proteins')}",
        "- results/l2_v2_pocket_train.json landfall_best "
        f"{(doc['baseline']['results_l2_v2_pocket_train'] or {}).get('n_proteins_with_center_hit')}/"
        f"{(doc['baseline']['results_l2_v2_pocket_train'] or {}).get('n_proteins')}",
        f"- this run v3-best OOF clustering n_proteins={doc['n_train_proteins']} n_res={doc['n_residues']} n_pos={doc['n_pos']}",
        "",
        "1) Hit protocol (unchanged; not loosened this round)",
        f"- radius={HIT_RADIUS} A; top_n={p.get('gate_top_n')}; cluster top_frac={p.get('top_frac')}; CA link=6 A; center_mode={p.get('center_mode')}",
        f"- predicted center = {p.get('center_definition')}",
        f"- target = {p.get('ligand_centers')}",
        f"- {p.get('hit')}",
        f"- {p.get('note')}",
        "",
        "2) Oracle (true contact residues, same clustering/center/hit)",
        f"- cluster true positives, rank by size, top-3: {o['cluster_true_pos_top3']['n_hit']}/{o['cluster_true_pos_top3']['n']} ({_fmt(o['cluster_true_pos_top3']['rate'])})",
        f"- cluster true positives, any cluster: {o['cluster_true_pos_any']['n_hit']}/{o['cluster_true_pos_any']['n']} ({_fmt(o['cluster_true_pos_any']['rate'])})",
        f"- single mean of all true-positive CA: {o['single_mean_all_pos']['n_hit']}/{o['single_mean_all_pos']['n']} ({_fmt(o['single_mean_all_pos']['rate'])})",
        f"- local mean of positives within 8 A of each ligand: {o['local_mean_8A']['n_hit']}/{o['local_mean_8A']['n']} ({_fmt(o['local_mean_8A']['rate'])})",
        f"- local mean of positives within 10 A of each ligand: {o['local_mean_10A']['n_hit']}/{o['local_mean_10A']['n']} ({_fmt(o['local_mean_10A']['rate'])})",
        f"- median min-dist of oracle cluster center to ligand={_fmt(o['median_oracle_center_to_ligand'])} A",
        f"- median true-positive CA to nearest ligand={_fmt(o['median_true_pos_ca_to_ligand'])} A",
        f"- oracle min-dist <=4/6/8/10 A: {_fmt(o['frac_oracle_min_dist_le4'])} / {_fmt(o['frac_oracle_min_dist_le6'])} / {_fmt(o['frac_oracle_min_dist_le8'])} / {_fmt(o['frac_oracle_min_dist_le10'])}",
        f"- criterion_too_strict={_fmt(doc['criterion_too_strict'])} (oracle top-3 <20% or median oracle dist >4 A; hit radius not changed)",
        "",
        "3) Failure modes (this-run v3-best OOF + existing clustering)",
        f"- protein hit top-1/top-3/top-5/any: {b['hit_top1']['n_hit']}/{b['hit_top1']['n']} / {b['hit_top3']['n_hit']}/{b['hit_top3']['n']} / {b['hit_top5']['n_hit']}/{b['hit_top5']['n']} / {b['hit_any']['n_hit']}/{b['hit_any']['n']}",
        f"- median min-dist top-3={_fmt(b['median_min_dist_top3'])} A; any-cluster={_fmt(b['median_min_dist_any'])} A",
        f"- median fraction of true positives in per-protein top 10% scores={_fmt(b['median_frac_pos_in_top10'])}; pooled pos in top10={b['n_pos_in_top10']}/{b['n_pos']}",
        f"- misses top-3 n={fail['n_miss_top3']}; primary class counts={json.dumps(fail['primary'], ensure_ascii=False)}",
        f"- overlapping flags on misses={json.dumps(fail['flag_overlap_on_misses'], ensure_ascii=False)}",
    ]
    for name in ("all", "multi_pocket_ge2", "single_pocket", "large_protein", "not_large"):
        s = fail["strata"][name]
        lines.append(
            f"- {name} n={s['n']} top1={s['hit_top1']['n_hit']}/{s['n']} top3={s['hit_top3']['n_hit']}/{s['n']} "
            f"top5={s['hit_top5']['n_hit']}/{s['n']} any={s['hit_any']['n_hit']}/{s['n']}"
        )
    fp = ext["fpocket"]
    pr = ext["p2rank"]
    lines.extend(
        [
            "",
            "4) External baselines (same protocol; not features)",
            f"- fpocket cache n={fp['n_proteins_with_cache']} top-3 protein hit="
            f"{None if not fp['metrics'] else str(fp['metrics'].get('n_proteins_with_center_hit')) + '/' + str(fp['metrics'].get('n_proteins'))}"
            f"; landfall on same="
            f"{None if not fp['landfall_on_same'] else str(fp['landfall_on_same'].get('n_proteins_with_center_hit')) + '/' + str(fp['landfall_on_same'].get('n_proteins'))}",
            f"- P2Rank cache n={pr['n_proteins_with_cache']} top-3 protein hit="
            f"{None if not pr['metrics'] else str(pr['metrics'].get('n_proteins_with_center_hit')) + '/' + str(pr['metrics'].get('n_proteins'))}"
            f"; landfall on same="
            f"{None if not pr['landfall_on_same'] else str(pr['landfall_on_same'].get('n_proteins_with_center_hit')) + '/' + str(pr['landfall_on_same'].get('n_proteins'))}",
            "",
            "Limits",
            "- Hit radius stays 4 A. Weak oracle is reported, not used to change the gate.",
            "- Missing geometry/score stays NaN. fpocket/P2Rank are not features.",
            "- Research/teaching only. Not a clinical conclusion.",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> int:
    ensure_dirs()
    print({"stage": "build"}, flush=True)
    pack = load_pack()
    print({"stage": "oof", "n": len(pack["rows"]), "n_proteins": len(pack["train_symbols"])}, flush=True)
    oof = load_or_compute_v3_oof(pack)
    print({"stage": "diagnose", "oof_finite": int(np.isfinite(oof).sum())}, flush=True)
    doc = diagnose(pack, oof)
    slim = {k: doc[k] for k in doc if k != "proteins"}
    slim["n_proteins_listed"] = len(doc["proteins"])
    (RESULTS / "l2_v4_pocket_diagnosis.json").write_text(
        json.dumps(slim, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8"
    )
    txt = render_txt(doc)
    (RESULTS / "l2_v4_pocket_diagnosis.txt").write_text(txt, encoding="utf-8")
    print(txt, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
