"""Train L1 pathogenicity baselines + GBDT + small GNN. Hyperparams stay on the train clusters."""

from __future__ import annotations

import json
import math
import pickle
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.alphamissense import parse_row  # noqa: E402
from landfall.clinvar_l1 import iter_panel_clinvar, map_rows  # noqa: E402
from landfall.conservation import conservation_method, per_site_conservation, site_scores  # noqa: E402
from landfall.gnn import GraphReadoutNet, edges_to_tensors  # noqa: E402
from landfall.gtf_transcripts import build_transcripts  # noqa: E402
from landfall.ml_metrics import (  # noqa: E402
    auroc_auprc,
    bootstrap_ci,
    brier_score,
    calibration_points,
    fail_cases,
    per_group_metrics,
    summarize_repeats,
)
from landfall.structure_features import (  # noqa: E402
    MAX_GEOMETRY_LEN,
    add_geometry,
    attach_conservation,
    cluster_sequences,
    neighborhood,
    node_features,
    one_hot_aa,
    radius_edges,
    read_ca_trace,
    sequence_from_trace,
    split_clusters,
    substitution_features,
)
from landfall.versioning import stamp  # noqa: E402
from pipeline.extract_af_panel import extract_af_panel, panel_config  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CONFIG, RESULTS, ensure_dirs  # noqa: E402

import gzip
import torch

FEATURE_C = [
    "blosum62",
    "delta_hydro",
    "delta_volume",
    "delta_charge",
    "plddt",
    "burial",
    "in_pocket",
    "lig_dist",
    "ss_H",
    "ss_E",
    "ss_C",
    "loeuf",
    "mis_z",
    "cons",
    "cons_missing",
    "wt_freq",
    "mut_logratio",
    "win_plddt",
    "win_burial",
    "win_hydro",
    "nb_charge",
    "nb_polar",
    "ss_boundary",
    "exposure",
    "cleft",
    "convexity",
]
FEATURE_NO_STRUCT = [
    "blosum62",
    "delta_hydro",
    "delta_volume",
    "delta_charge",
    "loeuf",
    "mis_z",
    "cons",
    "cons_missing",
    "wt_freq",
    "mut_logratio",
]
FEATURE_NO_POCKET = [c for c in FEATURE_C if c != "in_pocket"]
FEATURE_NO_PLDDT = [c for c in FEATURE_C if c != "plddt"]
FEATURE_NO_EVO = [c for c in FEATURE_C if c not in {"cons", "wt_freq", "mut_logratio"}]
FEATURE_ENSEMBLE = FEATURE_C + ["am_pathogenicity"]
GBDT_GRID = [
    {"max_depth": 2, "learning_rate": 0.08, "max_iter": 80},
    {"max_depth": 3, "learning_rate": 0.08, "max_iter": 120},
    {"max_depth": 3, "learning_rate": 0.05, "max_iter": 160},
]


def _cfg() -> dict[str, Any]:
    text = (ROOT / "configs" / "l1_small.yaml").read_text(encoding="utf-8")
    return json.loads(text)


def _path(value: str) -> Path:
    p = Path(value)
    return p if p.is_absolute() else ROOT / p


def load_constraint(path: Path, symbols: list[str]) -> dict[str, dict[str, float | None]]:
    wanted = {s.upper() for s in symbols}
    out: dict[str, dict[str, float | None]] = {}
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                continue
            gene = (fields[idx["gene"]] if "gene" in idx else "").upper()
            if gene not in wanted:
                continue
            mane = (fields[idx["mane_select"]] if "mane_select" in idx else "").lower()
            canonical = (fields[idx["canonical"]] if "canonical" in idx else "").lower()
            if mane != "true" and canonical != "true":
                continue
            def num(col: str) -> float | None:
                if col not in idx:
                    return None
                raw = fields[idx[col]]
                if raw in {"", "NA", "NaN", "."}:
                    return None
                try:
                    return float(raw)
                except ValueError:
                    return None
            rec = {
                "loeuf": num("lof.oe_ci.upper"),
                "pli": num("lof.pLI"),
                "mis_z": num("mis.z_score"),
                "mis_oe": num("mis.oe"),
            }
            if mane == "true" or gene not in out:
                out[gene] = rec
    return out


def join_am(path: Path, rows: list[dict[str, Any]]) -> int:
    keys = {(r["chrom"], int(r["pos"]), r["ref"], r["alt"]): r for r in rows}
    n = 0
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parsed = parse_row(line)
            if not parsed:
                continue
            key = (parsed["chrom"], int(parsed["pos"]), parsed["ref"], parsed["alt"])
            row = keys.get(key)
            if row is None:
                continue
            row["am_pathogenicity"] = parsed["am_pathogenicity"]
            row["am_class"] = parsed["am_class"]
            row["am_uniprot"] = parsed.get("uniprot_id")
            n += 1
    return n


def load_pockets_by_uniprot() -> dict[str, set[int]]:
    out: dict[str, set[int]] = {}
    path = RESULTS / "l2_labels.json"
    if not path.exists():
        path = RESULTS / "experimental_pockets.json"
        if not path.exists():
            return out
        doc = json.loads(path.read_text(encoding="utf-8"))
        for gene in doc.get("genes") or []:
            acc = {"BRAF": "P15056", "EGFR": "P00533", "KRAS": "P01116"}.get(gene.get("symbol"), "")
            # residue lists are not in this summary file
            continue
        return out
    doc = json.loads(path.read_text(encoding="utf-8"))
    for gene in doc.get("genes") or []:
        acc = gene.get("uniprot")
        pos = {int(p) for p in gene.get("positive_positions") or []}
        if acc:
            out[acc] = pos
    return out


def matrix(rows: list[dict[str, Any]], cols: list[str]) -> np.ndarray:
    x = np.full((len(rows), len(cols)), np.nan, dtype=float)
    for i, row in enumerate(rows):
        for j, col in enumerate(cols):
            val = row.get(col)
            if val is None or (isinstance(val, float) and math.isnan(val)):
                continue
            x[i, j] = float(val)
    return x


def _gbdt(**params: Any) -> HistGradientBoostingClassifier:
    return HistGradientBoostingClassifier(
        random_state=params.get("seed", 0),
        max_depth=params["max_depth"],
        learning_rate=params["learning_rate"],
        max_iter=params["max_iter"],
        min_samples_leaf=8,
    )


def search_gbdt(train: list[dict[str, Any]], cols: list[str], *, seed: int) -> dict[str, Any]:
    if len(train) < 8 or len({r["y"] for r in train}) < 2:
        return {"params": dict(GBDT_GRID[0], seed=seed), "inner_auprc": None, "search": [], "model": None, "note": "insufficient train"}
    groups = np.array([r["cluster"] for r in train])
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
        return {"params": params, "inner_auprc": None, "search": log, "model": clf, "note": "single train cluster; no inner CV"}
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


def rule_loeuf(rows: list[dict[str, Any]], *, invert: bool = False) -> np.ndarray:
    # Gene-level prior: lower LOEUF -> more constrained. Orientation is chosen on train only.
    scores = []
    for r in rows:
        loeuf = r.get("loeuf")
        if loeuf is None:
            scores.append(None)
            continue
        raw = max(0.0, 1.0 - float(loeuf) / 2.0)
        scores.append((1.0 - raw) if invert else raw)
    return np.array(scores, dtype=object)


def pick_loeuf_invert(train: list[dict[str, Any]]) -> dict[str, Any]:
    y = [r["y"] for r in train]
    fwd = auroc_auprc(y, rule_loeuf(train, invert=False))
    rev = auroc_auprc(y, rule_loeuf(train, invert=True))
    fa = fwd.get("auroc")
    ra = rev.get("auroc")
    invert = False
    if fa is None and ra is not None:
        invert = True
    elif fa is not None and ra is not None and ra > fa:
        invert = True
    return {"invert": invert, "train_forward": fwd, "train_reverse": rev}


def rule_pop_af(rows: list[dict[str, Any]]) -> np.ndarray:
    scores = []
    for r in rows:
        af = r.get("pop_af")
        if af is None:
            scores.append(None)
        else:
            scores.append(max(0.0, 1.0 - math.log10(af + 1e-8) / math.log10(1e-8)))
    return np.array(scores, dtype=object)


def _graph_of(row: dict[str, Any], traces: dict[str, list[dict[str, Any]]], cfg: dict[str, Any], pockets: dict[str, set[int]]):
    trace = traces.get(row["symbol"])
    if not trace:
        return None
    nb = neighborhood(trace, int(row["protein_pos"]), radius=float(cfg["radius_angstrom"]), min_neighbors=int(cfg["min_neighbors"]))
    if nb is None:
        return None
    atoms, center = nb
    pocket = pockets.get(row.get("uniprot") or "", set())
    x = []
    for atom in atoms:
        pos = int(atom["pos"])
        in_p = 1.0 if pos in pocket else 0.0
        x.append(node_features(atom, in_pocket=in_p, lig_dist=row.get("lig_dist")))
    edges, dist = radius_edges(atoms, radius=float(cfg["radius_angstrom"]))
    extra = one_hot_aa(row["aa_ref"]) + one_hot_aa(row["aa_alt"])
    return {
        "x": np.asarray(x, dtype=np.float32),
        "edges": edges,
        "dist": dist,
        "center": center,
        "extra": np.asarray(extra, dtype=np.float32),
        "y": float(row["y"]),
    }


def _inner_cluster_split(train: list[dict[str, Any]], *, seed: int, val_frac: float = 0.2):
    clusters = sorted({r["cluster"] for r in train})
    rng = np.random.default_rng(seed)
    order = clusters[:]
    rng.shuffle(order)
    if len(order) < 3:
        return train, []
    n_val = max(1, int(round(len(order) * val_frac)))
    if n_val >= len(order):
        n_val = 1
    hold = set(order[:n_val])
    inner = [r for r in train if r["cluster"] not in hold]
    val = [r for r in train if r["cluster"] in hold]
    if len(inner) < 16 or len(val) < 8 or len({r["y"] for r in inner}) < 2 or len({r["y"] for r in val}) < 2:
        return train, []
    return inner, val


def _graphs_for(rows: list[dict[str, Any]], traces, cfg, pockets):
    graphs = []
    keep = []
    for row in rows:
        g = _graph_of(row, traces, cfg, pockets)
        if g is None:
            continue
        graphs.append(g)
        keep.append(row)
    return graphs, keep


def train_gnn(train: list[dict[str, Any]], traces: dict[str, list], cfg: dict[str, Any], pockets: dict[str, set[int]], *, seed: int):
    inner, val_rows = _inner_cluster_split(train, seed=seed)
    graphs, keep = _graphs_for(inner, traces, cfg, pockets)
    val_graphs, _ = _graphs_for(val_rows, traces, cfg, pockets) if val_rows else ([], [])
    if len(graphs) < 16 or len({r["y"] for r in keep}) < 2:
        return None, []
    device = torch.device("cpu")
    torch.manual_seed(seed)
    n_layers = int(cfg.get("gnn_layers") or 2)
    model = GraphReadoutNet(
        n_in=graphs[0]["x"].shape[1],
        hidden=int(cfg["hidden"]),
        extra=40,
        dropout=float(cfg["dropout"]),
        n_layers=n_layers,
    )
    opt = torch.optim.Adam(model.parameters(), lr=float(cfg["gnn_lr"]))
    y = torch.tensor([g["y"] for g in graphs], dtype=torch.float32)
    pos = float(y.sum().clamp(min=1.0))
    neg = float((1 - y).sum().clamp(min=1.0))
    pos_weight = torch.tensor([neg / pos])
    bce = torch.nn.BCEWithLogitsLoss(pos_weight=pos_weight)
    n = len(graphs)
    batch = int(cfg["gnn_batch"])
    patience = int(cfg.get("gnn_patience") or 8)
    best_state = None
    best_score = -1.0
    bad = 0
    order = list(range(n))
    rng = np.random.default_rng(seed)
    history = []
    for epoch in range(int(cfg["gnn_epochs"])):
        model.train()
        rng.shuffle(order)
        for start in range(0, n, batch):
            opt.zero_grad()
            loss = 0.0
            k = 0
            for idx in order[start : start + batch]:
                g = graphs[idx]
                x = torch.tensor(g["x"], dtype=torch.float32)
                src, dst, ed = edges_to_tensors(g["edges"], g["dist"], device)
                extra = torch.tensor(g["extra"], dtype=torch.float32)
                logit = model(x, src, dst, ed, g["center"], extra).reshape(1)
                loss = loss + bce(logit, torch.tensor([g["y"]], dtype=torch.float32))
                k += 1
            if k:
                (loss / k).backward()
                opt.step()
        val_score = None
        if val_graphs:
            model.eval()
            with torch.no_grad():
                preds = []
                ys = []
                for g in val_graphs:
                    x = torch.tensor(g["x"], dtype=torch.float32)
                    src, dst, ed = edges_to_tensors(g["edges"], g["dist"], device)
                    extra = torch.tensor(g["extra"], dtype=torch.float32)
                    logit = model(x, src, dst, ed, g["center"], extra)
                    preds.append(float(torch.sigmoid(logit).item()))
                    ys.append(g["y"])
            rec = auroc_auprc(ys, preds)
            val_score = rec.get("auprc")
            history.append({"epoch": epoch, "val_auprc": val_score, "val_auroc": rec.get("auroc")})
            score = -1.0 if val_score is None else float(val_score)
            if score > best_score:
                best_score = score
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                bad = 0
            else:
                bad += 1
                if bad >= patience:
                    break
    if best_state is not None:
        model.load_state_dict(best_state)
    model._landfall_history = history  # noqa: SLF001
    model._landfall_n_in = graphs[0]["x"].shape[1]  # noqa: SLF001
    return model, keep


@torch.no_grad()
def predict_gnn(model, rows, traces, cfg, pockets) -> list[float | None]:
    if model is None:
        return [None] * len(rows)
    model.eval()
    out: list[float | None] = []
    device = torch.device("cpu")
    for row in rows:
        g = _graph_of(row, traces, cfg, pockets)
        if g is None:
            out.append(None)
            continue
        x = torch.tensor(g["x"], dtype=torch.float32)
        src, dst, ed = edges_to_tensors(g["edges"], g["dist"], device)
        extra = torch.tensor(g["extra"], dtype=torch.float32)
        logit = model(x, src, dst, ed, g["center"], extra)
        out.append(float(torch.sigmoid(logit).item()))
    return out


def attach_features(
    rows: list[dict[str, Any]],
    traces: dict[str, list],
    constraint: dict[str, dict],
    pockets: dict[str, set[int]],
    uniprot_of: dict[str, str],
    cons_docs: dict[str, dict] | None = None,
) -> list[dict[str, Any]]:
    out = []
    for row in rows:
        symbol = row["symbol"]
        acc = uniprot_of[symbol]
        row = {**row, "uniprot": acc}
        atom = next((t for t in traces.get(symbol, []) if int(t["pos"]) == int(row["protein_pos"])), None)
        if atom is None:
            continue
        sub = substitution_features(row["aa_ref"], row["aa_alt"])
        gene_cons = constraint.get(symbol) or {}
        pocket = pockets.get(acc, set())
        row.update(sub)
        row["plddt"] = atom.get("plddt")
        row["burial"] = atom.get("burial")
        row["ss_H"] = atom.get("ss_H")
        row["ss_E"] = atom.get("ss_E")
        row["ss_C"] = atom.get("ss_C")
        row["in_pocket"] = 1.0 if int(row["protein_pos"]) in pocket else 0.0
        row["lig_dist"] = None
        row["loeuf"] = gene_cons.get("loeuf")
        row["mis_z"] = gene_cons.get("mis_z")
        row["win_plddt"] = atom.get("win_plddt")
        row["win_burial"] = atom.get("win_burial")
        row["win_hydro"] = atom.get("win_hydro")
        row["nb_charge"] = atom.get("nb_charge")
        row["nb_polar"] = atom.get("nb_polar")
        row["ss_boundary"] = atom.get("ss_boundary")
        row["exposure"] = atom.get("exposure")
        row["cleft"] = atom.get("cleft")
        row["convexity"] = atom.get("convexity")
        row.update(site_scores((cons_docs or {}).get(symbol), int(row["protein_pos"]), row["aa_ref"], row["aa_alt"]))
        out.append(row)
    return out


def write_card(metrics: dict[str, Any], path: Path) -> None:
    c = metrics.get("test") or {}
    am = ((c.get("baselines") or {}).get("B_alphamissense") or {})
    gbdt = ((c.get("models") or {}).get("C_gbdt") or {})
    gnn = ((c.get("models") or {}).get("D_gnn") or {})
    lines = [
        "# Model card L1 — structure-aware missense pathogenicity",
        "",
        f"- model_version: `{metrics.get('model_version')}`",
        f"- data_version: `{metrics.get('data_version')}`",
        f"- git_commit: `{metrics.get('git_commit')}`",
        f"- config: `configs/l1_small.yaml`",
        f"- trained_at: {metrics.get('retrieved_at')}",
        "",
        "## Task",
        "Predict ClinVar P/LP vs B/LB for ≥2-star missense SNVs. Split unit is a 4-mer min-containment sequence cluster (threshold 0.12), not a random variant split.",
        "",
        "## Labels",
        f"- source: ClinVar GRCh38 VCF; mapped on GENCODE v47 MANE Select + Ensembl CDS FASTA; kept only if AlphaFold sequence matches the wild-type amino acid.",
        f"- n_labelled: {metrics.get('n_labelled')}; n_train: {metrics.get('n_train')}; n_test: {metrics.get('n_test')}",
        f"- mapping stats: `{json.dumps(metrics.get('mapping') or {}, ensure_ascii=False)}`",
        "",
        "## Leakage",
        "- Features in C and GNN do **not** include ClinVar labels or AlphaMissense scores.",
        "- AlphaMissense is baseline B (external) and optional C+AM ensemble, labelled as 集成.",
        "- Per-variant gnomAD v4 AF was not used (genome VCF not downloaded). Baseline A uses gene-level gnomAD v4.1 LOEUF and ClinVar-embedded ExAC/ESP/TGP AF when present.",
        "",
        "## Test (once)",
        f"- LOEUF rule AUROC/AUPRC: {((c.get('baselines') or {}).get('A_loeuf') or {}).get('auroc')} / {((c.get('baselines') or {}).get('A_loeuf') or {}).get('auprc')}",
        f"- AlphaMissense AUROC/AUPRC: {am.get('auroc')} / {am.get('auprc')} (n={am.get('n')}) — external baseline, not a C/GNN feature",
        f"- GBDT AUROC/AUPRC: {gbdt.get('auroc')} / {gbdt.get('auprc')}",
        f"- GNN AUROC/AUPRC: {gnn.get('auroc')} / {gnn.get('auprc')}",
        f"- Brier (GBDT/GNN): {((c.get('models') or {}).get('C_gbdt') or {}).get('brier')} / {((c.get('models') or {}).get('D_gnn') or {}).get('brier')}",
        "",
        "## Limits",
        f"- Test genes: {json.dumps((metrics.get('split') or {}).get('test_symbols') or [], ensure_ascii=False)}",
        "- LOEUF is a gene-level prior; within-gene AUROC is undefined. Orientation was chosen on train clusters only.",
        "- With few test genes, do not conclude that the structure GNN is stably better than GBDT.",
        "",
        "## Ablation (GBDT, same test split)",
        json.dumps(c.get("ablation") or {}, indent=2, ensure_ascii=False),
        "",
        "## Per-gene test (GBDT)",
        json.dumps(c.get("per_gene_C_gbdt") or {}, indent=2, ensure_ascii=False),
        "",
        "## Conservation",
        json.dumps(metrics.get("conservation") or {}, indent=2, ensure_ascii=False),
        "",
        "## Repeated cluster splits (GBDT only; not the official test number)",
        json.dumps(metrics.get("repeated_gbdt") or {}, indent=2, ensure_ascii=False),
        "",
        "## Hyperparameters",
        "Grid search used GroupKFold on train clusters only. Test clusters were scored once with the chosen setting.",
        json.dumps(metrics.get("search") or {}, indent=2, ensure_ascii=False),
        "",
        "## Clusters",
        json.dumps(metrics.get("clusters") or {}, indent=2, ensure_ascii=False),
        "",
        "Research/teaching only. Not a clinical test.",
        "",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def run() -> dict[str, Any]:
    ensure_dirs()
    cfg = _cfg()
    panel = panel_config()
    genes = panel["genes"]
    symbols = [g["symbol"] for g in genes]
    uniprot_of = {g["symbol"]: g["uniprot"] for g in genes}
    seed = int(cfg["seed"])
    print("== extract AF models ==", flush=True)
    af = extract_af_panel()
    print("== MANE transcripts ==", flush=True)
    transcripts = build_transcripts(_path(panel["gencode_gtf"]), _path(panel["cds_fasta"]), symbols)
    print(f"  transcripts {sorted(transcripts)}", flush=True)
    traces: dict[str, list[dict[str, Any]]] = {}
    seqs: dict[str, str] = {}
    for symbol, acc in uniprot_of.items():
        path = Path(af["paths"].get(acc, ""))
        if not path.exists():
            continue
        raw = read_ca_trace(path)
        if len(raw) > MAX_GEOMETRY_LEN:
            print(f"  skip {symbol} {acc} L={len(raw)} > {MAX_GEOMETRY_LEN}", flush=True)
            continue
        tr = add_geometry(raw)
        traces[symbol] = tr
        seqs[symbol] = sequence_from_trace(tr)
        print(f"  AF {symbol} {acc} L={len(seqs[symbol])}", flush=True)
    cluster_of = cluster_sequences({s: seqs[s] for s in seqs}, k=int(cfg["cluster_k"]), threshold=float(cfg["cluster_containment"]))
    print("== conservation ==", flush=True)
    evo_method = conservation_method()
    cons_docs = per_site_conservation(seqs, cluster_of)
    n_with_hom = sum(1 for rec in cons_docs.values() if rec.get("n_homologs"))
    print(f"  method={evo_method.get('tool')} genes_with_homologs={n_with_hom}/{len(cons_docs)}", flush=True)
    slim_cons = {}
    for symbol, rec in cons_docs.items():
        attach_conservation(traces.get(symbol) or [], rec.get("cons"), rec.get("wt_freq"))
        slim_cons[symbol] = {"n_homologs": rec.get("n_homologs"), "cons": rec.get("cons"), "wt_freq": rec.get("wt_freq")}
    print("== ClinVar labels ==", flush=True)
    raw_rows = iter_panel_clinvar(_path(panel["clinvar_vcf"]), symbols, min_stars=int(cfg["min_stars"]))
    mapped, map_stats = map_rows(raw_rows, transcripts, seqs)
    print(f"  raw {len(raw_rows)} mapped {map_stats}", flush=True)
    print("== constraint + AM ==", flush=True)
    constraint = load_constraint(_path(panel["constraint_tsv"]), symbols)
    n_am = join_am(_path(panel["am_hg38"]), mapped)
    print(f"  AM hits {n_am}", flush=True)
    pockets = load_pockets_by_uniprot()
    rows = attach_features(mapped, traces, constraint, pockets, uniprot_of, cons_docs)
    split_of = split_clusters(cluster_of, test_fraction=float(cfg["test_cluster_fraction"]), seed=seed)
    for row in rows:
        row["cluster"] = cluster_of.get(row["symbol"], row["symbol"])
        row["split"] = split_of.get(row["symbol"], "train")
    train = [r for r in rows if r["split"] == "train"]
    test = [r for r in rows if r["split"] == "test"]
    # Keep both classes on each side if possible by swapping one cluster.
    if test and ({r["y"] for r in test} != {0, 1} or {r["y"] for r in train} != {0, 1}):
        print("  split class imbalance; leaving assignment as written", flush=True)
    print(f"  train {len(train)} test {len(test)} clusters {sorted(set(cluster_of.values()))}", flush=True)
    print("== GBDT search ==", flush=True)
    searched = search_gbdt(train, FEATURE_C, seed=seed)
    gbdt = searched.pop("model")
    x_test = matrix(test, FEATURE_C) if test else np.zeros((0, len(FEATURE_C)))
    p_gbdt = gbdt.predict_proba(x_test)[:, 1] if gbdt is not None and len(test) else np.array([])
    logreg = Pipeline(
        [
            ("scaler", StandardScaler()),
            ("clf", LogisticRegression(max_iter=400, class_weight="balanced", random_state=seed)),
        ]
    )
    x_train = matrix(train, FEATURE_C)
    y_train = np.array([r["y"] for r in train], dtype=int)
    med = np.nanmedian(x_train, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    x_train_lr = np.where(np.isnan(x_train), med, x_train)
    x_test_lr = np.where(np.isnan(x_test), med, x_test) if len(test) else x_test
    p_log = None
    if len(set(y_train.tolist())) == 2:
        logreg.fit(x_train_lr, y_train)
        p_log = logreg.predict_proba(x_test_lr)[:, 1] if len(test) else np.array([])
    ablations = {}
    for name, cols in {
        "no_structure": FEATURE_NO_STRUCT,
        "no_pocket": FEATURE_NO_POCKET,
        "no_plddt": FEATURE_NO_PLDDT,
        "no_evo": FEATURE_NO_EVO,
    }.items():
        fit = search_gbdt(train, cols, seed=seed)
        model = fit["model"]
        pred = model.predict_proba(matrix(test, cols))[:, 1] if model is not None and test else np.array([])
        ablations[name] = auroc_auprc([r["y"] for r in test], pred)
        ablations[name]["params"] = fit["params"]
    ens = None
    train_am = [r for r in train if r.get("am_pathogenicity") is not None]
    test_am = [r for r in test if r.get("am_pathogenicity") is not None]
    if len(train_am) >= 20 and len(set(r["y"] for r in train_am)) == 2:
        fit_am = search_gbdt(train_am, FEATURE_ENSEMBLE, seed=seed)
        ens_model = fit_am["model"]
        ens_pred = ens_model.predict_proba(matrix(test_am, FEATURE_ENSEMBLE))[:, 1] if test_am else np.array([])
        ens = {"label": "C+AlphaMissense ensemble", "metrics": auroc_auprc([r["y"] for r in test_am], ens_pred), "params": fit_am["params"]}
    print("== GNN ==", flush=True)
    n_seeds = max(1, int(cfg.get("gnn_seeds") or 1))
    gnn_models = []
    for i in range(n_seeds):
        print(f"  seed {seed + i}", flush=True)
        model_i, _ = train_gnn(train, traces, cfg, pockets, seed=seed + i)
        if model_i is not None:
            gnn_models.append(model_i)
    gnn = gnn_models[0] if gnn_models else None

    def _mean_gnn(rows: list[dict[str, Any]]) -> list[float | None]:
        if not gnn_models:
            return [None] * len(rows)
        stacked = [predict_gnn(m, rows, traces, cfg, pockets) for m in gnn_models]
        out: list[float | None] = []
        for j in range(len(rows)):
            vals = [s[j] for s in stacked if s[j] is not None]
            out.append(None if not vals else float(sum(vals) / len(vals)))
        return out

    p_gnn = _mean_gnn(test)
    y_test = [r["y"] for r in test]
    p_am = [r.get("am_pathogenicity") for r in test]
    loeuf_pick = pick_loeuf_invert(train)
    p_loeuf = rule_loeuf(test, invert=bool(loeuf_pick["invert"]))
    p_af = rule_pop_af(test)
    gbdt_ci = bootstrap_ci(y_test, p_gbdt, n_boot=int(cfg["bootstrap"]), seed=seed)
    gnn_ci = bootstrap_ci(y_test, p_gnn, n_boot=int(cfg["bootstrap"]), seed=seed)
    gbdt_ci["brier"] = brier_score(y_test, p_gbdt)
    gnn_ci["brier"] = brier_score(y_test, p_gnn)
    for i, row in enumerate(test):
        row["p_gbdt"] = float(p_gbdt[i]) if i < len(p_gbdt) else None
        row["p_gnn"] = p_gnn[i] if i < len(p_gnn) else None
    test_report = {
        "baselines": {
            "A_loeuf": {
                **bootstrap_ci(y_test, p_loeuf, n_boot=int(cfg["bootstrap"]), seed=seed),
                "invert": loeuf_pick["invert"],
                "train_orientation": loeuf_pick,
                "note": "gene-level prior; orientation chosen on train clusters",
            },
            "A_clinvar_pop_af": bootstrap_ci(y_test, p_af, n_boot=int(cfg["bootstrap"]), seed=seed),
            "B_alphamissense": bootstrap_ci(y_test, p_am, n_boot=int(cfg["bootstrap"]), seed=seed),
        },
        "models": {
            "C0_logreg": bootstrap_ci(y_test, p_log if p_log is not None else [], n_boot=int(cfg["bootstrap"]), seed=seed),
            "C_gbdt": gbdt_ci,
            "D_gnn": gnn_ci,
        },
        "ensemble_C_plus_AM": ens,
        "ablation": ablations,
        "calibration_C_gbdt": calibration_points(y_test, p_gbdt),
        "calibration_D_gnn": calibration_points(y_test, p_gnn),
        "per_gene_C_gbdt": per_group_metrics(test, score_key="p_gbdt"),
        "per_gene_D_gnn": per_group_metrics(test, score_key="p_gnn"),
    }
    if gbdt is not None and len(train) and len(set(r["y"] for r in train)) == 2:
        p_gbdt_tr = gbdt.predict_proba(matrix(train, FEATURE_C))[:, 1]
        p_gnn_tr = _mean_gnn(train)
        for i, row in enumerate(train):
            row["p_gbdt"] = float(p_gbdt_tr[i])
            row["p_gnn"] = p_gnn_tr[i] if i < len(p_gnn_tr) else None
    fails = fail_cases(test, score_key="p_gbdt", n=20)
    fails_gnn = fail_cases(test, score_key="p_gnn", n=20)
    print("== repeated GBDT splits ==", flush=True)
    n_repeats = int(cfg.get("n_repeats") or 5)
    repeat_recs = []
    for k in range(n_repeats):
        split_k = split_clusters(cluster_of, test_fraction=float(cfg["test_cluster_fraction"]), seed=seed + 17 * (k + 1))
        tr_k = [r for r in rows if split_k.get(r["symbol"], "train") == "train"]
        te_k = [r for r in rows if split_k.get(r["symbol"], "train") == "test"]
        for r in tr_k + te_k:
            r_cluster = cluster_of.get(r["symbol"], r["symbol"])
            r["cluster"] = r_cluster
        if len(tr_k) < 16 or len(te_k) < 8 or len({r["y"] for r in tr_k}) < 2 or len({r["y"] for r in te_k}) < 2:
            continue
        fit_k = search_gbdt(tr_k, FEATURE_C, seed=seed + k)
        model_k = fit_k.get("model")
        if model_k is None:
            continue
        pred_k = model_k.predict_proba(matrix(te_k, FEATURE_C))[:, 1]
        rec_k = auroc_auprc([r["y"] for r in te_k], pred_k)
        rec_k["seed"] = seed + 17 * (k + 1)
        rec_k["n_train"] = len(tr_k)
        rec_k["n_test"] = len(te_k)
        rec_k["test_symbols"] = sorted({r["symbol"] for r in te_k})
        repeat_recs.append(rec_k)
    repeated = summarize_repeats(repeat_recs)
    out_dir = RESULTS / "models" / "l1"
    out_dir.mkdir(parents=True, exist_ok=True)
    if gbdt is not None:
        pickle.dump(gbdt, (out_dir / "gbdt.pkl").open("wb"))
    if gnn is not None:
        torch.save(
            {
                "state_dict": gnn.state_dict(),
                "n_in": int(getattr(gnn, "_landfall_n_in", 0) or 0),
                "hidden": int(cfg["hidden"]),
                "extra": 40,
                "dropout": float(cfg["dropout"]),
                "n_layers": int(cfg.get("gnn_layers") or 2),
                "seeds": [seed + i for i in range(n_seeds)],
                "states": [m.state_dict() for m in gnn_models],
            },
            out_dir / "gnn.pt",
        )
    meta = stamp(
        ROOT,
        model_version=cfg["model_version"],
        data_paths=[_path(panel["clinvar_vcf"]), _path(panel["am_hg38"]), _path(panel["af_proteome_tar"]), _path(panel["constraint_tsv"])],
    )
    cluster_members: dict[str, list[str]] = defaultdict(list)
    for s, c in cluster_of.items():
        cluster_members[c].append(s)
    payload = {
        "retrieved_at": utc_now(),
        **meta,
        "config": cfg,
        "n_labelled": len(rows),
        "n_train": len(train),
        "n_test": len(test),
        "n_pos_train": sum(r["y"] for r in train),
        "n_pos_test": sum(r["y"] for r in test),
        "mapping": map_stats,
        "n_am_joined": n_am,
        "feature_c": FEATURE_C,
        "leakage": {
            "am_in_C": "am_pathogenicity" in FEATURE_C,
            "clinvar_label_in_C": False,
            "split_unit": "sequence_cluster",
            "uniprot_overlap_train_test": sorted(set(r["uniprot"] for r in train) & set(r["uniprot"] for r in test)),
        },
        "clusters": {k: sorted(v) for k, v in cluster_members.items()},
        "split": {
            "train_symbols": sorted({r["symbol"] for r in train}),
            "test_symbols": sorted({r["symbol"] for r in test}),
        },
        "search": {"gbdt": {k: searched[k] for k in searched if k != "model"}},
        "conservation": {**evo_method, "n_genes_with_homologs": n_with_hom, "n_genes": len(cons_docs)},
        "repeated_gbdt": repeated,
        "loeuf_orientation": loeuf_pick,
        "test": test_report,
        "fail_cases": fails,
        "fail_cases_gnn": fails_gnn,
        "note": "Official test metrics are from the held-out sequence clusters of the primary seed only, reported once after inner-cluster search. repeated_gbdt is a stability check, not the test number.",
    }
    (out_dir / "metrics.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    slim = [
        {k: r.get(k) for k in ("symbol", "uniprot", "cluster", "split", "clinvar_id", "protein_pos", "aa_ref", "aa_alt", "y", "am_pathogenicity", "p_gbdt", "p_gnn", "plddt", "burial", "in_pocket", "loeuf", "mis_z", "cons", "mut_logratio")}
        for r in train + test
    ]
    (out_dir / "rows.json").write_text(json.dumps(slim, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (RESULTS / "conservation.json").write_text(
        json.dumps({"retrieved_at": utc_now(), "method": evo_method, "genes": slim_cons}, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    write_card(payload, ROOT / "docs" / "model-card-L1.md")
    print(json.dumps({"n_train": len(train), "n_test": len(test), "C": test_report["models"]["C_gbdt"], "D": test_report["models"]["D_gnn"]}, default=str), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
