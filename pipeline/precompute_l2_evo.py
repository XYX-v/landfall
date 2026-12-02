"""Residue scores for the 250-gene panel and demo genes with l2-evo-0.3.

Reuses data/cache (MSA / ESM LLR / ESM hidden). Missing proteins are tagged, never 0-filled.
Does not rescore the frozen 32 as a test, does not overwrite official metrics.json.
"""

from __future__ import annotations

import json
import pickle
import shutil
import sys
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
from landfall.pocket_geometry import add_pocket_features  # noqa: E402
from landfall.structure_features import add_geometry, read_ca_trace  # noqa: E402
from pipeline.close_spec_reports import _af_path  # noqa: E402
from pipeline.l2_evo_gate import _overlay  # noqa: E402
from pipeline.l2_v3_embed import load_hidden  # noqa: E402
from pipeline.l2_v3_gate import _logp_tables  # noqa: E402
from pipeline.l2_v3_test import _embed_missing  # noqa: E402
from pipeline.l2_v4_data import residue_feature_cols  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, DEMO, RESULTS, WEB_DEMO, ensure_dirs  # noqa: E402
from pipeline.train_l2 import matrix, residue_rows  # noqa: E402

VERSION = "l2-evo-0.3"
BACKUP = RESULTS / "backup_l2_old_scores"
PANEL_OUT = RESULTS / "panel_scores"


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _write(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False) + "\n", encoding="utf-8")


def _exists_cache(folder: Path, acc: str, *, suffix: str = ".json") -> bool:
    path = folder / f"{acc}{suffix}"
    return path.exists() and path.stat().st_size > 100


def _missing_tag(*, msa_ok: bool, esm_ok: bool, embed_ok: bool) -> str | None:
    miss = []
    if not msa_ok:
        miss.append("msa")
    if not esm_ok:
        miss.append("esm")
    if not embed_ok:
        miss.append("esm_hidden")
    if not miss:
        return None
    return "+".join(miss)


def _backup_old_scores() -> list[str]:
    copied: list[str] = []
    BACKUP.mkdir(parents=True, exist_ok=True)
    sources = (
        (DEMO / "scores", "demo"),
        (WEB_DEMO / "scores", "web"),
        (PANEL_OUT, "panel"),
    )
    for folder, tag in sources:
        if not folder.exists():
            continue
        for path in sorted(folder.glob("l2_*.json")):
            try:
                doc = _load(path)
            except (OSError, json.JSONDecodeError):
                continue
            if doc.get("model_version") == VERSION:
                continue
            dest = BACKUP / tag / path.name
            if dest.exists():
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, dest)
            copied.append(str(dest))
    return copied


def _l2_version(path: Path) -> str | None:
    if not path.exists():
        return None
    try:
        return _load(path).get("model_version")
    except (OSError, json.JSONDecodeError):
        return None


class L2Evo03Scorer:
    def __init__(self) -> None:
        import torch

        self.cols = residue_feature_cols()
        leak = leak_names(self.cols)
        if leak:
            raise RuntimeError(f"fpocket/P2Rank leaked into features: {leak}")
        self.pca = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "pca.pkl").open("rb"))
        self.stage1 = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "gbdt_stage1.pkl").open("rb"))
        self.gbdt = pickle.load((RESULTS / "models" / "l2-evo-0.2" / "gbdt.pkl").open("rb"))
        self.bundle = pickle.load((RESULTS / "models" / "l2-evo-0.3" / "preproc.pkl").open("rb"))
        self.prep = self.bundle["preproc"]
        self.hidden = int((self.bundle.get("grid") or {}).get("hidden") or 128)
        self.dropout = float((self.bundle.get("grid") or {}).get("dropout") or 0.1)
        self.device = "cuda" if torch.cuda.is_available() else "cpu"
        self.gpu = torch.cuda.get_device_name(0) if self.device == "cuda" else None
        self.mlps: list[ResidueMLP] = []
        self._n_in: int | None = None

    def _mlps(self, n_in: int) -> list[ResidueMLP]:
        import torch

        if self.mlps and self._n_in == n_in:
            return self.mlps
        loaded = []
        for seed in MLP_SEEDS:
            path = RESULTS / "models" / "l2-evo-0.3" / f"mlp_{seed}.pt"
            model = ResidueMLP(n_in, hidden=self.hidden, dropout=self.dropout)
            state = torch.load(path, map_location="cpu")
            model.load_state_dict(state)
            model.to(self.device).eval()
            loaded.append(model)
        self.mlps = loaded
        self._n_in = n_in
        return loaded

    def score(self, rows: list[dict[str, Any]], traces: dict[str, list], embed: np.ndarray) -> np.ndarray:
        tab = matrix(rows, self.cols)
        pcs = apply_fold_pca(self.pca, embed, 32)
        miss = _embed_missing(embed)
        x1 = np.hstack([tab, pcs, miss])
        p1 = self.stage1.predict_proba(x1)[:, 1]
        p2 = pocket_stage_feature_rows(rows, range(len(rows)), p1, traces)
        x2 = np.hstack([x1, p2])
        pred_02 = np.asarray(self.gbdt.predict_proba(x2)[:, 1], dtype=float)
        x_raw = np.hstack([tab, p2, np.asarray(embed, dtype=float), miss])
        x = apply_impute_keep(x_raw, self.prep["med"], self.prep["keep"])
        x = apply_standardize(x, self.prep["mean"], self.prep["std"])
        n_in = int(x.shape[1])
        seed_preds = [predict_mlp(model, x, device=self.device) for model in self._mlps(n_in)]
        mlp = nan_mean_stack(seed_preds)
        return nan_mean_stack([mlp, pred_02])


def _build_rows(symbol: str, acc: str, trace: list[dict[str, Any]]) -> list[dict[str, Any]]:
    construct = [int(atom["pos"]) for atom in trace]
    built = residue_rows(symbol, acc, trace, {"construct": construct}, {})
    by_pos = {int(atom["pos"]): atom for atom in trace}
    out = []
    for row in built:
        copy = _overlay(row, acc)
        atom = by_pos.get(int(copy["protein_pos"])) or {}
        copy["ca_x"] = atom.get("x")
        copy["ca_y"] = atom.get("y")
        copy["ca_z"] = atom.get("z")
        out.append(copy)
    if not out:
        return []
    attach_l2_v2_features(out)
    attach_l2_v3_row_features(out, _logp_tables(out))
    return out


def _payload(
    *,
    symbol: str,
    acc: str | None,
    metrics: dict[str, Any],
    residues: list[dict[str, Any]],
    missing: str | None,
    n_missing: int,
    note: str,
) -> dict[str, Any]:
    return {
        "retrieved_at": utc_now(),
        "symbol": symbol,
        "uniprot": acc,
        "model_version": metrics.get("model_version") or VERSION,
        "data_version": metrics.get("data_version"),
        "git_commit": metrics.get("git_commit"),
        "predictor": "mlp_gbdt_blend",
        "n": len(residues),
        "n_missing": n_missing,
        "missing": missing,
        "residues": residues,
        "note": note,
    }


def _gene_list() -> list[dict[str, Any]]:
    panel = _load(RESULTS / "gene_panel_250.json")["genes"]
    demo_syms = {g["symbol"] for g in _load(CONFIG / "genes.json").get("demo_genes") or []}
    demo_rows = _load(CONFIG / "genes.json").get("demo_genes") or []
    by: dict[str, dict[str, Any]] = {}
    for gene in panel:
        rec = dict(gene)
        rec["demo"] = rec["symbol"] in demo_syms
        rec["panel"] = True
        by[rec["symbol"]] = rec
    for gene in demo_rows:
        if gene["symbol"] in by:
            by[gene["symbol"]]["demo"] = True
            continue
        rec = dict(gene)
        rec["demo"] = True
        rec["panel"] = False
        by[rec["symbol"]] = rec
    panel_order = [g["symbol"] for g in panel]
    extra = [g["symbol"] for g in demo_rows if g["symbol"] not in by or not by[g["symbol"]].get("panel")]
    order = panel_order + [s for s in extra if s not in panel_order]
    return [by[s] for s in order if s in by]


def run() -> dict[str, Any]:
    ensure_dirs()
    PANEL_OUT.mkdir(parents=True, exist_ok=True)
    backed = _backup_old_scores()
    metrics = _load(RESULTS / "models" / VERSION / "metrics.json")
    genes = _gene_list()
    scorer = None
    summary: list[dict[str, Any]] = []
    n_rows = 0
    n_missing_residues = 0
    note_ok = (
        "Residue scores from l2-evo-0.3 (MLP seeds + v3 GBDT blend) on the AlphaFold trace. "
        "Not a new test metric. ESM pretraining may include homologs of these proteins. "
        "Not a Landfall predicted pocket location."
    )
    note_miss = (
        "Protein not scored: required MSA/ESM/ESM-hidden cache or AlphaFold model missing. "
        "Missing left as missing, not filled with 0."
    )
    for gene in genes:
        symbol = gene["symbol"]
        acc = gene.get("uniprot")
        dest = PANEL_OUT / f"l2_{symbol}.json"
        demo_dest = DEMO / "scores" / f"l2_{symbol}.json"
        web_dest = WEB_DEMO / "scores" / f"l2_{symbol}.json"
        is_demo = bool(gene.get("demo"))
        already = _l2_version(dest) == VERSION or (is_demo and _l2_version(demo_dest) == VERSION)
        if already:
            src = dest if _l2_version(dest) == VERSION else demo_dest
            doc = _load(src)
            n_exist = int(doc.get("n") or 0)
            n_miss = int(doc.get("n_missing") or 0)
            n_rows += n_exist
            n_missing_residues += n_miss
            if _l2_version(dest) != VERSION:
                shutil.copy2(src, dest)
            if is_demo:
                if _l2_version(demo_dest) != VERSION:
                    _write(demo_dest, doc)
                if _l2_version(web_dest) != VERSION:
                    _write(web_dest, doc)
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": "already_present",
                    "n": n_exist,
                    "n_missing": n_miss,
                    "missing": doc.get("missing"),
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        if not acc:
            payload = _payload(
                symbol=symbol, acc=None, metrics=metrics, residues=[], missing="no_uniprot", n_missing=1, note=note_miss
            )
            _write(dest, payload)
            if is_demo:
                _write(demo_dest, payload)
                _write(web_dest, payload)
            n_missing_residues += 1
            summary.append(
                {"symbol": symbol, "status": "no_uniprot", "n": 0, "n_missing": 1, "missing": "no_uniprot", "demo": is_demo, "model_version": VERSION}
            )
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        cif = _af_path(acc)
        if cif is None or not cif.is_file():
            payload = _payload(
                symbol=symbol, acc=acc, metrics=metrics, residues=[], missing="no_af", n_missing=1, note=note_miss
            )
            _write(dest, payload)
            if is_demo:
                _write(demo_dest, payload)
                _write(web_dest, payload)
            n_missing_residues += 1
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": "no_af",
                    "n": 0,
                    "n_missing": 1,
                    "missing": "no_af",
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        msa_ok = _exists_cache(CACHE / "swiss_msa", acc)
        esm_ok = _exists_cache(CACHE / "esm", acc)
        hidden = load_hidden(acc)
        embed_ok = hidden is not None
        missing = _missing_tag(msa_ok=msa_ok, esm_ok=esm_ok, embed_ok=embed_ok)
        try:
            trace = add_pocket_features(add_geometry(read_ca_trace(cif)))
        except Exception as exc:  # noqa: BLE001
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        n_trace = len(trace)
        if missing is not None:
            payload = _payload(
                symbol=symbol,
                acc=acc,
                metrics=metrics,
                residues=[],
                missing=missing,
                n_missing=n_trace,
                note=note_miss,
            )
            _write(dest, payload)
            if is_demo:
                _write(demo_dest, payload)
                _write(web_dest, payload)
            n_missing_residues += n_trace
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": f"missing_{missing.replace('+', '_')}",
                    "n": 0,
                    "n_missing": n_trace,
                    "missing": missing,
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
            print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
            continue
        try:
            rows = _build_rows(symbol, acc, trace)
            if not rows:
                summary.append(
                    {
                        "symbol": symbol,
                        "uniprot": acc,
                        "status": "no_rows",
                        "n": 0,
                        "n_missing": n_trace,
                        "demo": is_demo,
                        "model_version": VERSION,
                    }
                )
                print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
                continue
            embed = embedding_matrix(rows, {acc: hidden})
            if scorer is None:
                scorer = L2Evo03Scorer()
            pred = scorer.score(rows, {symbol: trace}, embed)
            residues = [
                {"pos": int(rows[i]["protein_pos"]), "p_gbdt": round(float(pred[i]), 6)}
                for i in range(len(rows))
                if pred[i] == pred[i]
            ]
            n_nan = int(sum(1 for i in range(len(rows)) if pred[i] != pred[i]))
            payload = _payload(
                symbol=symbol,
                acc=acc,
                metrics=metrics,
                residues=residues,
                missing=None,
                n_missing=n_nan,
                note=note_ok,
            )
            _write(dest, payload)
            if is_demo:
                _write(demo_dest, payload)
                _write(web_dest, payload)
            n_rows += len(residues)
            n_missing_residues += n_nan
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": "ok",
                    "n": len(residues),
                    "n_missing": n_nan,
                    "missing": None,
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
        except Exception as exc:  # noqa: BLE001
            summary.append(
                {
                    "symbol": symbol,
                    "uniprot": acc,
                    "status": "error",
                    "error": f"{type(exc).__name__}: {exc}",
                    "demo": is_demo,
                    "model_version": VERSION,
                }
            )
        print(json.dumps(summary[-1], ensure_ascii=False), flush=True)
    reasons: dict[str, int] = {}
    for row in summary:
        reasons[row["status"]] = reasons.get(row["status"], 0) + 1
    n_ok = sum(1 for r in summary if r["status"] in {"ok", "already_present"})
    n_demo_ok = sum(1 for r in summary if r.get("demo") and r["status"] in {"ok", "already_present"} and not r.get("missing"))
    report = {
        "retrieved_at": utc_now(),
        "model_version": VERSION,
        "backed_up": backed,
        "n_panel": sum(1 for g in genes if g.get("panel")),
        "n_demo": sum(1 for g in genes if g.get("demo")),
        "n_genes": len(genes),
        "n_covered": n_ok,
        "n_missing": len(genes) - n_ok,
        "n_demo_covered": n_demo_ok,
        "n_rows": n_rows,
        "n_missing_residues": n_missing_residues,
        "missing_reasons": reasons,
        "device": None if scorer is None else scorer.device,
        "gpu": None if scorer is None else scorer.gpu,
        "genes": summary,
        "note": "Caches reused from data/cache. Missing MSA/ESM/ESM-hidden proteins tagged, not 0-filled. Frozen test unused. Official metrics.json not overwritten.",
    }
    (RESULTS / "panel_l2_evo_precompute.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "n": len(summary),
                "ok": n_ok,
                "n_missing": report["n_missing"],
                "n_rows": n_rows,
                "missing_reasons": reasons,
                "model_version": VERSION,
            },
            ensure_ascii=False,
        ),
        flush=True,
    )
    return report


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
