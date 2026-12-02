"""Score saved L2 evo 0.1/0.2/0.3 once on the external panel. Does not retrain or touch official metrics."""

from __future__ import annotations

import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo_features_l2 import attach_l2_v2_features  # noqa: E402
from landfall.l2_v3_features import (  # noqa: E402
    apply_fold_pca,
    attach_l2_v3_row_features,
    embedding_matrix,
    pocket_stage_feature_rows,
)
from landfall.l2_v5_features import (  # noqa: E402
    MLP_SEEDS,
    ResidueMLP,
    apply_impute_keep,
    apply_standardize,
    leak_names,
    nan_mean_stack,
    predict_mlp,
)
from landfall.ml_metrics import auroc_auprc, per_group_metrics  # noqa: E402
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l2_evo_gate import L2_EVO, _overlay  # noqa: E402
from pipeline.l2_v3_embed import ensure_hidden, load_hidden  # noqa: E402
from pipeline.l2_v3_gate import _logp_tables  # noqa: E402
from pipeline.l2_v4_data import residue_feature_cols  # noqa: E402
from pipeline.l2_v5_test import _embed_missing, _snapshot  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l2 import matrix, residue_rows  # noqa: E402

PREREGISTERED_AT = "2026-12-02T16:54:00+08:00"
BOOT_SEED = 20261201
N_BOOT = 200
DEST_JSON = RESULTS / "l2_external_validation.json"
DEST_TXT = RESULTS / "l2_external_validation.txt"
PANEL_PATH = RESULTS / "l2_ext_panel.json"
OFFICIAL_METRIC_PATHS = (
    RESULTS / "models" / "l2" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.1" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.2" / "metrics.json",
    RESULTS / "models" / "l2-evo-0.3" / "metrics.json",
)
FROZEN_AUPRC = 0.44841023784299516
FROZEN_AUROC = 0.844845181361714


def _load(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _assert_unchanged(before: dict[str, tuple[int, int] | None], paths: tuple[Path, ...]) -> None:
    after = _snapshot(paths)
    if after != before:
        raise RuntimeError(f"official metrics.json changed: {before} -> {after}")


def protein_bootstrap_ci(
    y: list[int] | np.ndarray,
    p: list[float] | np.ndarray,
    groups: list[str] | np.ndarray,
    *,
    n_boot: int = N_BOOT,
    seed: int = BOOT_SEED,
) -> dict[str, Any]:
    """Resample proteins. Residue AUPRC/AUROC and mean per-protein AUPRC."""
    y_arr = np.asarray(y, dtype=int)
    p_arr = np.asarray(p, dtype=float)
    g_arr = np.asarray(groups)
    proteins = sorted({str(g) for g in g_arr})
    by: dict[str, np.ndarray] = {}
    for name in proteins:
        by[name] = np.where(g_arr == name)[0]
    point = auroc_auprc(y_arr, p_arr)
    per = []
    for name in proteins:
        rec = auroc_auprc(y_arr[by[name]], p_arr[by[name]])
        rec["group"] = name
        per.append(rec)
    macro_vals = [float(r["auprc"]) for r in per if r.get("auprc") is not None]
    macro = float(np.mean(macro_vals)) if macro_vals else None
    rng = np.random.default_rng(seed)
    aurocs: list[float] = []
    auprcs: list[float] = []
    macros: list[float] = []
    n_prot = len(proteins)
    if n_prot >= 2:
        for _ in range(n_boot):
            draw = rng.integers(0, n_prot, size=n_prot)
            idx = np.concatenate([by[proteins[i]] for i in draw])
            rec = auroc_auprc(y_arr[idx], p_arr[idx])
            if rec.get("auroc") is not None:
                aurocs.append(float(rec["auroc"]))
            if rec.get("auprc") is not None:
                auprcs.append(float(rec["auprc"]))
            mvals = []
            for i in draw:
                one = auroc_auprc(y_arr[by[proteins[i]]], p_arr[by[proteins[i]]])
                if one.get("auprc") is not None:
                    mvals.append(float(one["auprc"]))
            if mvals:
                macros.append(float(np.mean(mvals)))

    def _ci(vals: list[float]) -> list[float] | None:
        if len(vals) < 20:
            return None
        lo, hi = np.percentile(vals, [2.5, 97.5])
        return [float(lo), float(hi)]

    return {
        **point,
        "n_proteins": n_prot,
        "mean_per_protein_auprc": macro,
        "n_proteins_with_auprc": len(macro_vals),
        "auroc_ci": _ci(aurocs),
        "auprc_ci": _ci(auprcs),
        "mean_per_protein_auprc_ci": _ci(macros),
        "n_boot": n_boot if n_prot >= 2 else 0,
        "bootstrap_unit": "protein",
        "seed": seed,
    }


def build_rows(genes: list[dict[str, Any]]) -> dict[str, Any]:
    rows: list[dict[str, Any]] = []
    traces: dict[str, list] = {}
    by_symbol: dict[str, dict[str, Any]] = {}
    skipped = []
    for gene in genes:
        acc = str(gene.get("uniprot") or "")
        symbol = str(gene.get("symbol") or acc)
        path = _af_path(acc)
        if path is None:
            skipped.append({"uniprot": acc, "skip": "missing_af"})
            continue
        trace = add_pocket_features(add_geometry(read_ca_trace(path)))
        built = residue_rows(symbol, acc, trace, gene, {})
        by_pos = {int(t["pos"]): t for t in trace}
        out = []
        for row in built:
            copy = _overlay(row, acc)
            atom = by_pos.get(int(copy["protein_pos"])) or {}
            copy["ca_x"] = atom.get("x")
            copy["ca_y"] = atom.get("y")
            copy["ca_z"] = atom.get("z")
            out.append(copy)
        if len(out) < 60:
            skipped.append({"uniprot": acc, "skip": f"few_rows_{len(out)}"})
            continue
        traces[symbol] = trace
        by_symbol[symbol] = gene
        rows.extend(out)
        print({"rows": symbol, "n": len(out)}, flush=True)
    attach_l2_v2_features(rows)
    logp = _logp_tables(rows)
    attach_l2_v3_row_features(rows, logp)
    return {"rows": rows, "traces": traces, "genes": by_symbol, "skipped": skipped}


def fill_msa(proteins: list[dict[str, Any]]) -> dict[str, Any]:
    from landfall.swiss_search import search_homologs
    from pipeline.build_swiss_msa import (
        HIT_DIR,
        MAX_HOMOLOGS,
        MSA_DIR,
        SPROT_PATH,
        _align_one,
        _docker_mmseqs,
        _write_query_fasta,
        ensure_sprot,
        parse_mmseqs_aln,
    )

    MSA_DIR.mkdir(parents=True, exist_ok=True)
    HIT_DIR.mkdir(parents=True, exist_ok=True)
    need = []
    have = []
    for rec in proteins:
        dest = MSA_DIR / f"{rec['uniprot']}.json"
        if dest.exists() and dest.stat().st_size > 100:
            have.append(rec["uniprot"])
        else:
            need.append(rec)
    if not need:
        return {"n_have": len(have), "n_need": 0, "method": "reused"}
    ensure_sprot()
    query_fa = HIT_DIR / "query_l2_ext.fasta"
    _write_query_fasta(need, query_fa)
    queries = {p["uniprot"]: p["seq"] for p in need}
    m8 = HIT_DIR / "hits_l2_ext.m8"
    method = "kmer_min_containment"
    hits_by: dict[str, list] = {}
    try:
        mmseqs_log = _docker_mmseqs(query_fa, SPROT_PATH, m8)
    except Exception as exc:  # noqa: BLE001
        mmseqs_log = {"error": f"{type(exc).__name__}: {exc}"}
    if mmseqs_log.get("returncode") == 0 and m8.exists() and m8.stat().st_size > 0:
        hits_by = parse_mmseqs_aln(m8, queries)
        method = "mmseqs2"
    if method != "mmseqs2" or sum(1 for rec in need if hits_by.get(rec["uniprot"])) < max(1, len(need) // 4):
        hits_by = search_homologs(queries, SPROT_PATH, max_hits=MAX_HOMOLOGS, skip_acc=set(queries))
        method = "kmer_min_containment"
    for rec in need:
        dest = MSA_DIR / f"{rec['uniprot']}.json"
        doc = _align_one(rec, hits_by.get(rec["uniprot"]) or [])
        dest.write_text(json.dumps(doc, ensure_ascii=False) + "\n", encoding="utf-8")
    return {"n_have": len(have), "n_need": len(need), "method": method, "mmseqs": {k: mmseqs_log.get(k) for k in ("returncode", "error")}}


def fill_esm(proteins: list[dict[str, Any]]) -> dict[str, Any]:
    from pipeline.build_esm_llr import ESM_DIR, MODELS, _aa_index, _forward_seq, _try_load

    ESM_DIR.mkdir(parents=True, exist_ok=True)
    need = [p for p in proteins if not ((ESM_DIR / f"{p['uniprot']}.json").exists() and (ESM_DIR / f"{p['uniprot']}.json").stat().st_size > 100)]
    if not need:
        return {"n_need": 0, "status": "reused"}
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tok = model = None
    chosen = None
    errors = []
    candidates = MODELS if device == "cuda" else [MODELS[-1]]
    for name in candidates:
        try:
            tok, model = _try_load(name, device)
            chosen = name
            break
        except Exception as exc:  # noqa: BLE001
            errors.append({"model": name, "error": f"{type(exc).__name__}: {exc}"})
            tok = model = None
    if model is None or tok is None or chosen is None:
        return {"n_need": len(need), "status": "load_fail", "errors": errors}
    aa_ids = _aa_index(tok)
    written = []
    for rec in need:
        logp = _forward_seq(tok, model, rec["seq"], device, aa_ids)
        doc = {
            "uniprot": rec["uniprot"],
            "symbol": rec.get("symbol"),
            "length": len(rec["seq"]),
            "model": chosen,
            "device": device,
            "logp": logp,
            "note": "Unmasked forward pass. Pretraining corpora may include homologs of test proteins.",
        }
        (ESM_DIR / f"{rec['uniprot']}.json").write_text(json.dumps(doc, ensure_ascii=False) + "\n", encoding="utf-8")
        written.append(rec["uniprot"])
        print({"esm": rec["uniprot"], "L": len(rec["seq"])}, flush=True)
    return {"n_need": len(need), "n_written": len(written), "status": "ok", "model": chosen, "device": device, "errors": errors}


def score_l2_evo_01(rows: list[dict[str, Any]]) -> np.ndarray:
    clf = pickle.load((RESULTS / "models" / "l2-evo-0.1" / "gbdt.pkl").open("rb"))
    return np.asarray(clf.predict_proba(matrix(rows, L2_EVO))[:, 1], dtype=float)


def score_l2_evo_02(rows: list[dict[str, Any]], traces: dict[str, list], embed: np.ndarray) -> np.ndarray:
    pca = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "pca.pkl").open("rb"))
    stage1 = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "gbdt_stage1.pkl").open("rb"))
    gbdt = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "gbdt.pkl").open("rb"))
    cols = residue_feature_cols()
    leak = leak_names(cols)
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    x = matrix(rows, cols)
    pcs = apply_fold_pca(pca, embed, 32)
    x1 = np.hstack([x, pcs, _embed_missing(embed)])
    p1 = stage1.predict_proba(x1)[:, 1]
    p2 = pocket_stage_feature_rows(rows, range(len(rows)), p1, traces)
    x2 = np.hstack([x1, p2])
    return np.asarray(gbdt.predict_proba(x2)[:, 1], dtype=float), p2, x


def score_l2_evo_03(
    rows: list[dict[str, Any]],
    traces: dict[str, list],
    embed: np.ndarray,
) -> dict[str, Any]:
    import torch

    pred_02, p2, tab = score_l2_evo_02(rows, traces, embed)
    bundle = pickle.load((RESULTS / "models" / "l2-evo-0.3" / "preproc.pkl").open("rb"))
    prep = bundle["preproc"]
    miss = _embed_missing(embed)
    x_raw = np.hstack([tab, p2, np.asarray(embed, dtype=float), miss])
    x = apply_impute_keep(x_raw, prep["med"], prep["keep"])
    x = apply_standardize(x, prep["mean"], prep["std"])
    n_in = int(x.shape[1])
    hidden = int((bundle.get("grid") or {}).get("hidden") or 128)
    dropout = float((bundle.get("grid") or {}).get("dropout") or 0.1)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    seed_preds = []
    for seed in MLP_SEEDS:
        path = RESULTS / "models" / "l2-evo-0.3" / f"mlp_{seed}.pt"
        model = ResidueMLP(n_in, hidden=hidden, dropout=dropout)
        state = torch.load(path, map_location="cpu")
        model.load_state_dict(state)
        seed_preds.append(predict_mlp(model, x, device=device))
    mlp = nan_mean_stack(seed_preds)
    blended = nan_mean_stack([mlp, pred_02])
    cols = residue_feature_cols() + ["p2_*", "esm_hidden", "esm_emb_missing"]
    leak = leak_names(list(residue_feature_cols()) + [f"p{i}" for i in range(8)])
    if leak:
        raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
    return {
        "pred": blended,
        "pred_02": pred_02,
        "pred_mlp": mlp,
        "n_features": int(x_raw.shape[1]),
        "device": device,
        "gpu": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "feature_cols": list(residue_feature_cols()),
    }


def _tool_residue_scores(pockets: list[dict[str, Any]]) -> dict[int, float]:
    scores: dict[int, float] = {}
    for pocket in pockets:
        val = pocket.get("probability")
        if val is None:
            val = pocket.get("score")
        if val is None:
            val = 0.0
        for row in pocket.get("residues") or []:
            pos = row.get("uniprot_pos")
            if pos is None:
                continue
            pos = int(pos)
            scores[pos] = max(scores.get(pos, 0.0), float(val))
    return scores


def score_external_tools(rows: list[dict[str, Any]], traces: dict[str, list], genes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    from landfall.mmcif import read_atoms, write_pdb
    from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv
    from pipeline.run_l2_baselines import _run_fpocket
    from pipeline.train_l2 import _java_home, _run_p2rank_local

    work = SLICES / "pockets" / "l2_ext"
    work.mkdir(parents=True, exist_ok=True)
    java = _java_home()
    by = defaultdict(list)
    for i, row in enumerate(rows):
        by[str(row["symbol"])].append(i)
    y = [int(r["y"]) for r in rows]
    p_fp = [None] * len(rows)
    p_pr = [None] * len(rows)
    logs = {"fpocket": {}, "p2rank": {}}
    n_fp = n_pr = 0
    for symbol, idxs in by.items():
        gene = genes.get(symbol) or {}
        acc = str(gene.get("uniprot") or rows[idxs[0]].get("uniprot") or "")
        cif = _af_path(acc)
        rec_fp = {"ok": False}
        rec_pr = {"ok": False}
        if cif is None:
            logs["fpocket"][symbol] = {"ok": False, "error": "missing_af"}
            logs["p2rank"][symbol] = {"ok": False, "error": "missing_af"}
            continue
        pdb = work / f"{acc}.pdb"
        try:
            write_pdb(read_atoms(cif), pdb)
        except Exception as exc:  # noqa: BLE001
            logs["fpocket"][symbol] = {"ok": False, "error": f"pdb:{type(exc).__name__}"}
            logs["p2rank"][symbol] = {"ok": False, "error": f"pdb:{type(exc).__name__}"}
            continue
        pockets_fp, fp_log = _run_fpocket(pdb, acc)
        rec_fp = {"ok": bool(pockets_fp), **{k: fp_log.get(k) for k in ("ok", "error")}}
        if pockets_fp:
            scores = _tool_residue_scores(pockets_fp)
            for i in idxs:
                p_fp[i] = float(scores.get(int(rows[i]["protein_pos"]), 0.0))
            n_fp += 1
        logs["fpocket"][symbol] = rec_fp
        pr_dir = work / "p2rank" / acc
        try:
            pr_log = _run_p2rank_local(pdb, pr_dir) if java is not None else {"ok": False, "error": "jdk missing"}
            csvs = list(pr_dir.glob("*predictions.csv")) + list(pr_dir.glob("**/*predictions.csv")) if pr_dir.exists() else []
            pockets_pr = parse_p2rank_csv(csvs[0]) if csvs else []
            rec_pr = {"ok": bool(pr_log.get("ok") and pockets_pr), "n_pockets": len(pockets_pr), "error": pr_log.get("error")}
            if pockets_pr:
                scores = _tool_residue_scores(pockets_pr)
                for i in idxs:
                    p_pr[i] = float(scores.get(int(rows[i]["protein_pos"]), 0.0))
                n_pr += 1
        except Exception as exc:  # noqa: BLE001
            rec_pr = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
        logs["p2rank"][symbol] = rec_pr
        print({"tools": symbol, "fpocket": rec_fp.get("ok"), "p2rank": rec_pr.get("ok")}, flush=True)
    fp_idx = [i for i, v in enumerate(p_fp) if v is not None]
    pr_idx = [i for i, v in enumerate(p_pr) if v is not None]
    fp_metrics = protein_bootstrap_ci([y[i] for i in fp_idx], [p_fp[i] for i in fp_idx], [rows[i]["symbol"] for i in fp_idx]) if fp_idx else None
    pr_metrics = protein_bootstrap_ci([y[i] for i in pr_idx], [p_pr[i] for i in pr_idx], [rows[i]["symbol"] for i in pr_idx]) if pr_idx else None
    return {
        "role": "external_baseline",
        "note": "fpocket/P2Rank are external baselines, not Landfall features and not Landfall predicted pockets.",
        "fpocket": fp_metrics,
        "p2rank": pr_metrics,
        "n_proteins_fpocket": n_fp,
        "n_proteins_p2rank": n_pr,
        "java_home": str(java) if java is not None else None,
        "per_protein": {"fpocket": logs["fpocket"], "p2rank": logs["p2rank"]},
    }


def _fmt(val: Any) -> str:
    if val is None:
        return "NA"
    if isinstance(val, float):
        return f"{val:.4f}"
    return str(val)


def write_txt(payload: dict[str, Any]) -> str:
    m03 = payload["models"]["l2-evo-0.3"]
    m02 = payload["models"]["l2-evo-0.2"]
    m01 = payload["models"]["l2-evo-0.1"]
    ext = payload.get("external_baselines") or {}
    fp = ext.get("fpocket") or {}
    pr = ext.get("p2rank") or {}
    lines = [
        "L2 external independent validation (scored once)",
        f"source={payload.get('source')} n_proteins={payload.get('n_proteins')} n_residues={payload.get('n_residues')}",
        f"preregistered_at={payload.get('preregistered_at')}",
        "",
        f"l2-evo-0.3  AUPRC={_fmt(m03.get('auprc'))} AUROC={_fmt(m03.get('auroc'))} mean_per_protein_AUPRC={_fmt(m03.get('mean_per_protein_auprc'))}",
        f"            AUPRC CI={m03.get('auprc_ci')} AUROC CI={m03.get('auroc_ci')} (protein bootstrap n={m03.get('n_boot')} seed={BOOT_SEED})",
        f"l2-evo-0.2  AUPRC={_fmt(m02.get('auprc'))} AUROC={_fmt(m02.get('auroc'))}",
        f"l2-evo-0.1  AUPRC={_fmt(m01.get('auprc'))} AUROC={_fmt(m01.get('auroc'))}",
        f"fpocket     AUPRC={_fmt(fp.get('auprc'))} AUROC={_fmt(fp.get('auroc'))} n_proteins={ext.get('n_proteins_fpocket')}",
        f"P2Rank      AUPRC={_fmt(pr.get('auprc'))} AUROC={_fmt(pr.get('auroc'))} n_proteins={ext.get('n_proteins_p2rank')}",
        "",
        f"frozen32 l2-evo-0.3 AUPRC={FROZEN_AUPRC:.4f} AUROC={FROZEN_AUROC:.4f}",
        f"delta_ext_minus_frozen AUPRC={_fmt(payload.get('delta_vs_frozen32', {}).get('auprc'))} AUROC={_fmt(payload.get('delta_vs_frozen32', {}).get('auroc'))}",
        "",
        "ESM pretraining may include homologs of these proteins. fpocket/P2Rank are not Landfall features.",
        "Frozen 32 was not scored. Official metrics.json files were not overwritten. Missing features left as NaN.",
        "Research/teaching only.",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    ensure_dirs()
    if DEST_JSON.exists():
        print(json.dumps({"status": "skipped", "reason": "already scored; results/l2_external_validation.json exists"}), flush=True)
        return 0
    docs = (ROOT / "docs" / "rule-revision-2026-12-01.md").read_text(encoding="utf-8")
    if "## L2 外部独立验证预登记" not in docs or PREREGISTERED_AT not in docs:
        raise RuntimeError("preregistration missing")
    if not PANEL_PATH.exists():
        from pipeline.l2_ext_data import run as build_panel

        build_panel()
    official_before = _snapshot(OFFICIAL_METRIC_PATHS)
    panel = _load(PANEL_PATH)
    genes = [g for g in (panel.get("genes") or []) if g.get("ok")]
    if not genes:
        raise RuntimeError("empty external panel")
    proteins = [{"uniprot": g["uniprot"], "symbol": g.get("symbol") or g["uniprot"], "seq": g.get("seq") or ""} for g in genes]
    for rec in proteins:
        if not rec["seq"]:
            path = _af_path(rec["uniprot"])
            if path is not None:
                rec["seq"] = "".join(
                    (r.get("aa") or "X")
                    for r in add_geometry(read_ca_trace(path))
                )
    print({"stage": "msa", "n": len(proteins)}, flush=True)
    msa_log = fill_msa(proteins)
    print({"stage": "esm"}, flush=True)
    esm_log = fill_esm(proteins)
    accs = [p["uniprot"] for p in proteins]
    seq_map = {p["uniprot"]: p["seq"] for p in proteins if p.get("seq")}
    print({"stage": "hidden"}, flush=True)
    embed_info = ensure_hidden(accs, sequences=seq_map)
    print({"stage": "rows"}, flush=True)
    packed = build_rows(genes)
    rows = packed["rows"]
    if not rows:
        raise RuntimeError("no external rows")
    hidden_by = {}
    for acc in accs:
        arr = load_hidden(acc)
        if arr is not None:
            hidden_by[acc] = arr
    embed = embedding_matrix(rows, hidden_by)
    print({"stage": "score_models", "n": len(rows)}, flush=True)
    pred_01 = score_l2_evo_01(rows)
    scored_03 = score_l2_evo_03(rows, packed["traces"], embed)
    pred_02 = scored_03["pred_02"]
    pred_03 = scored_03["pred"]
    y = [int(r["y"]) for r in rows]
    groups = [str(r["symbol"]) for r in rows]
    m01 = protein_bootstrap_ci(y, pred_01.tolist(), groups)
    m02 = protein_bootstrap_ci(y, pred_02.tolist(), groups)
    m03 = protein_bootstrap_ci(y, pred_03.tolist(), groups)
    print({"stage": "tools"}, flush=True)
    tools = score_external_tools(rows, packed["traces"], packed["genes"])
    per03 = per_group_metrics([{**r, "p": float(p)} for r, p in zip(rows, pred_03)], score_key="p")
    auprc_03 = m03.get("auprc")
    auroc_03 = m03.get("auroc")
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "preregistered_in": "docs/rule-revision-2026-12-01.md",
        "preregistered_at": PREREGISTERED_AT,
        "official_test_used": False,
        "frozen_32_scored": False,
        "product_model_unchanged": True,
        "model_version": "l2-evo-0.3",
        "source": panel.get("source"),
        "n_proteins": len({r["symbol"] for r in rows}),
        "n_residues": len(rows),
        "n_pos": int(sum(y)),
        "n_neg": int(len(y) - sum(y)),
        "panel": {
            "n_kept": panel.get("n_kept"),
            "n_skipped": panel.get("n_skipped"),
            "below_target": panel.get("below_target"),
            "coach420": panel.get("coach420"),
            "biolip_expansion": panel.get("biolip_expansion"),
            "used_n": panel.get("used_n"),
            "label_rule": panel.get("label_rule"),
        },
        "coverage": {
            "msa": sum(1 for r in rows if r.get("cons_missing") == 0.0) / max(len(rows), 1),
            "esm": sum(1 for r in rows if r.get("esm_missing") == 0.0) / max(len(rows), 1),
            "esm_hidden_rows": float(np.all(np.isfinite(embed), axis=1).sum() / max(len(rows), 1)) if embed.size else 0.0,
        },
        "cache": {"msa": msa_log, "esm": esm_log, "embed": {k: embed_info.get(k) for k in ("status", "model", "device", "gpu", "n_requested", "n_reused", "n_written", "n_skipped")}},
        "models": {
            "l2-evo-0.3": m03,
            "l2-evo-0.2": m02,
            "l2-evo-0.1": m01,
        },
        "per_protein": per03,
        "external_baselines": tools,
        "delta_vs_frozen32": {
            "frozen_auprc": FROZEN_AUPRC,
            "frozen_auroc": FROZEN_AUROC,
            "auprc": None if auprc_03 is None else float(auprc_03) - FROZEN_AUPRC,
            "auroc": None if auroc_03 is None else float(auroc_03) - FROZEN_AUROC,
        },
        "device": scored_03.get("device"),
        "gpu": scored_03.get("gpu"),
        "n_features": scored_03.get("n_features"),
        "feature_leak": leak_names(scored_03.get("feature_cols") or []),
        "note": "Scored once. Official results/models/*/metrics.json not overwritten. Missing features left as NaN. PCA and normalization from saved training transforms. ESM pretraining may include homologs of these proteins. fpocket/P2Rank are external baselines, not Landfall features. Frozen 32 not scored. Product model not changed.",
    }
    DEST_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    DEST_TXT.write_text(write_txt(payload), encoding="utf-8")
    _assert_unchanged(official_before, OFFICIAL_METRIC_PATHS)
    print(
        json.dumps(
            {
                "status": "ok",
                "n_proteins": payload["n_proteins"],
                "l2-evo-0.3": {"auprc": m03.get("auprc"), "auroc": m03.get("auroc")},
                "fpocket": (tools.get("fpocket") or {}).get("auprc"),
            },
            ensure_ascii=False,
            default=str,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
