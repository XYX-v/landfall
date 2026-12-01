"""Run P2Rank/fpocket on the frozen L2 test proteins. External baselines only. Does not retrain."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc, bootstrap_ci  # noqa: E402
from landfall.mmcif import read_atoms, write_pdb  # noqa: E402
from landfall.pockets import parse_fpocket_dir, parse_p2rank_csv, pocket_center_hit, residue_overlap  # noqa: E402
from pipeline.extract_af_panel import ensure_af_models  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, SLICES, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _java_home, _run_p2rank_local  # noqa: E402


def _metrics() -> dict[str, Any]:
    return json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))


def _labels_by_symbol() -> dict[str, dict[str, Any]]:
    doc = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    return {g["symbol"]: g for g in doc.get("genes") or [] if g.get("symbol")}


def _residue_scores(pockets: list[dict[str, Any]]) -> dict[int, float]:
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


def _run_fpocket(pdb: Path, acc: str) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    import subprocess

    from pipeline.predict_pockets import _ensure_image, run_fpocket

    try:
        info = subprocess.run(["docker", "info"], capture_output=True, timeout=8)
        if info.returncode != 0:
            return [], {"ok": False, "error": "docker daemon down"}
        image = _ensure_image(["fpocket/fpocket:latest", "ezequieljsosa/fpocket:latest"])
        out_dir, log = run_fpocket(image, pdb)
        pockets = parse_fpocket_dir(out_dir) if out_dir.exists() else []
        return pockets, {"ok": bool(pockets), **{k: log.get(k) for k in ("ok", "error") if isinstance(log, dict)}}
    except Exception as exc:  # noqa: BLE001
        return [], {"ok": False, "error": f"{type(exc).__name__}: {exc}"}


def run(*, smoke: str | None = None) -> dict[str, Any]:
    ensure_dirs()
    metrics = _metrics()
    test_symbols = list((metrics.get("split") or {}).get("test_symbols") or [])
    labels = _labels_by_symbol()
    if smoke:
        test_symbols = [s for s in test_symbols if s == smoke] or [smoke]
    accessions = []
    for symbol in test_symbols:
        rec = labels.get(symbol) or {}
        acc = rec.get("uniprot")
        if acc:
            accessions.append(acc)
    tar = RAW / "UP000005640_9606_HUMAN_v6.tar"
    af = ensure_af_models(accessions, tar_path=tar if tar.exists() else None)
    paths = af.get("paths") or {}
    work = SLICES / "pockets" / "l2_test"
    work.mkdir(parents=True, exist_ok=True)
    java = _java_home()
    print(f"  java_home={java} n_test={len(test_symbols)}", flush=True)
    per_gene: list[dict[str, Any]] = []
    y_all: list[int] = []
    p_pr: list[float] = []
    has_pr = 0
    has_fp = 0
    for symbol in test_symbols:
        rec = labels.get(symbol) or {}
        acc = rec.get("uniprot")
        cif = Path(paths.get(acc) or "")
        positives = {int(x) for x in rec.get("positive_positions") or []}
        construct = {int(x) for x in rec.get("construct") or []}
        if not construct:
            construct = positives
        print(f"  {symbol} {acc}", flush=True)
        gene_out: dict[str, Any] = {
            "symbol": symbol,
            "uniprot": acc,
            "n_pos": len(positives),
            "n_construct": len(construct),
            "p2rank": {"ok": False, "n_residues": 0},
            "fpocket": {"ok": False, "n_residues": 0},
        }
        if not cif.exists():
            gene_out["error"] = "missing_af"
            per_gene.append(gene_out)
            continue
        pdb = work / f"{acc}.pdb"
        try:
            write_pdb(read_atoms(cif), pdb)
        except Exception as exc:  # noqa: BLE001
            gene_out["error"] = f"pdb:{type(exc).__name__}: {exc}"
            per_gene.append(gene_out)
            print(f"    pdb fail {exc}", flush=True)
            continue
        pr_dir = work / "p2rank" / acc
        try:
            log = _run_p2rank_local(pdb, pr_dir)
            csvs = list(pr_dir.glob("*predictions.csv")) + list(pr_dir.glob("**/*predictions.csv"))
            pockets = parse_p2rank_csv(csvs[0]) if csvs else []
            scores = _residue_scores(pockets)
            overlap = residue_overlap(pockets, positives, top_n=3) if positives else {}
            centers = rec.get("ligand_centers_af") or []
            hit = pocket_center_hit(pockets, centers, radius=4.0, top_n=3) if centers else {}
            yy = [1 if p in positives else 0 for p in sorted(construct)]
            pp = [float(scores.get(p, 0.0)) for p in sorted(construct)]
            gene_out["p2rank"] = {
                "ok": bool(log.get("ok") and pockets),
                "n_pockets": len(pockets),
                "n_residues": len(scores),
                "metrics": auroc_auprc(yy, pp) if positives and construct else {},
                "overlap_top3": overlap,
                "center_hit_4A": hit,
                "log": {k: log.get(k) for k in ("ok", "returncode", "error")},
            }
            if gene_out["p2rank"]["ok"]:
                has_pr += 1
                y_all.extend(yy)
                p_pr.extend(pp)
            print(
                f"    p2rank ok={gene_out['p2rank']['ok']} n={len(scores)} auroc={(gene_out['p2rank'].get('metrics') or {}).get('auroc')}",
                flush=True,
            )
            if not gene_out["p2rank"]["ok"]:
                print(f"    p2rank stderr={(log.get('stderr') or '')[-300:]}", flush=True)
        except Exception as exc:  # noqa: BLE001
            gene_out["p2rank"]["error"] = f"{type(exc).__name__}: {exc}"
            print(f"    p2rank fail {exc}", flush=True)
        fp_pockets, fp_log = _run_fpocket(pdb, acc)
        if fp_pockets or fp_log.get("ok"):
            scores_fp = _residue_scores(fp_pockets)
            yy = [1 if p in positives else 0 for p in sorted(construct)]
            pp = [float(scores_fp.get(p, 0.0)) for p in sorted(construct)]
            gene_out["fpocket"] = {
                "ok": bool(fp_pockets),
                "n_pockets": len(fp_pockets),
                "n_residues": len(scores_fp),
                "metrics": auroc_auprc(yy, pp) if positives and construct else {},
                "overlap_top3": residue_overlap(fp_pockets, positives, top_n=3) if positives else {},
                "center_hit_4A": pocket_center_hit(fp_pockets, rec.get("ligand_centers_af") or [], radius=4.0, top_n=3)
                if rec.get("ligand_centers_af")
                else {},
                "log": fp_log,
            }
            if gene_out["fpocket"]["ok"]:
                has_fp += 1
            print(f"    fpocket ok={gene_out['fpocket']['ok']} n={len(scores_fp)}", flush=True)
        else:
            gene_out["fpocket"]["log"] = fp_log
        per_gene.append(gene_out)
        if smoke:
            break
    payload = {
        "retrieved_at": utc_now(),
        "note": "External baselines on the frozen l2-small-0.4 test proteins. Unsupervised tools. Does not replace the reported Landfall test numbers.",
        "model_version": metrics.get("model_version"),
        "java_home": str(java) if java else None,
        "n_test_genes": len(test_symbols),
        "n_with_p2rank": has_pr,
        "n_with_fpocket": has_fp,
        "B1_p2rank": bootstrap_ci(y_all, p_pr, n_boot=200, seed=20261119) if y_all and has_pr else None,
        "genes": per_gene,
    }
    payload.update(_summaries(per_gene, labels))
    out = RESULTS / ("l2_p2rank_smoke.json" if smoke else "l2_external_baselines.json")
    out.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"out": str(out), "n_with_p2rank": has_pr, "B1_p2rank": payload.get("B1_p2rank")}, default=str), flush=True)
    return payload


def _median(vals: list[float]) -> float | None:
    clean = [float(v) for v in vals if v is not None]
    if not clean:
        return None
    clean.sort()
    return clean[len(clean) // 2]


def _tool_localization(genes: list[dict[str, Any]], key: str) -> dict[str, Any]:
    n_ok = 0
    n_protein_hit = 0
    n_lig = 0
    n_hit = 0
    recalls: list[float] = []
    aurocs: list[float] = []
    auprcs: list[float] = []
    for gene in genes:
        rec = gene.get(key) or {}
        if not rec.get("ok"):
            continue
        n_ok += 1
        metrics = rec.get("metrics") or {}
        if metrics.get("auroc") is not None:
            aurocs.append(float(metrics["auroc"]))
        if metrics.get("auprc") is not None:
            auprcs.append(float(metrics["auprc"]))
        overlap = rec.get("overlap_top3") or {}
        if overlap.get("recall") is not None:
            recalls.append(float(overlap["recall"]))
        hit = rec.get("center_hit_4A") or {}
        n_lig += int(hit.get("n_ligand_centers") or 0)
        n_hit += int(hit.get("n_hit") or 0)
        if int(hit.get("n_hit") or 0) > 0:
            n_protein_hit += 1
    return {
        "n_ok": n_ok,
        "n_proteins_with_center_hit": n_protein_hit,
        "center_hit_proteins": None if n_ok == 0 else round(n_protein_hit / n_ok, 6),
        "n_ligand_centers": n_lig,
        "n_center_hits": n_hit,
        "center_hit_rate": None if n_lig == 0 else round(n_hit / n_lig, 6),
        "median_top3_recall": _median(recalls),
        "median_auroc": _median(aurocs),
        "median_auprc": _median(auprcs),
    }


def _summaries(genes: list[dict[str, Any]], labels: dict[str, dict[str, Any]]) -> dict[str, Any]:
    y_fp: list[int] = []
    p_fp: list[float] = []
    work = SLICES / "pockets" / "l2_test"
    for gene in genes:
        rec = labels.get(gene.get("symbol") or "") or {}
        positives = {int(x) for x in rec.get("positive_positions") or []}
        construct = {int(x) for x in rec.get("construct") or []} or positives
        acc = gene.get("uniprot")
        if not acc or not construct:
            continue
        fp_dir = work / f"{acc}_out"
        pockets = parse_fpocket_dir(fp_dir) if fp_dir.exists() else []
        if not pockets:
            continue
        if not (gene.get("fpocket") or {}).get("center_hit_4A"):
            centers = rec.get("ligand_centers_af") or []
            if centers:
                gene["fpocket"]["center_hit_4A"] = pocket_center_hit(pockets, centers, radius=4.0, top_n=3)
        scores = _residue_scores(pockets)
        y_fp.extend(1 if p in positives else 0 for p in sorted(construct))
        p_fp.extend(float(scores.get(p, 0.0)) for p in sorted(construct))
    metrics = _metrics()
    gbdt = ((metrics.get("test") or {}).get("B2_gbdt")) or {}
    pocket_rows = metrics.get("pocket_recall") or ((metrics.get("test") or {}).get("pocket_recall") or [])
    n_hit_proteins = sum(1 for r in pocket_rows if int((r.get("center_hit_4A") or {}).get("n_hit") or 0) > 0)
    n_lig = sum(int((r.get("center_hit_4A") or {}).get("n_ligand_centers") or 0) for r in pocket_rows)
    n_hit = sum(int((r.get("center_hit_4A") or {}).get("n_hit") or 0) for r in pocket_rows)
    recalls = [float(r["recall"]) for r in pocket_rows if r.get("recall") is not None]
    out: dict[str, Any] = {
        "B1_fpocket": bootstrap_ci(y_fp, p_fp, n_boot=200, seed=20261119) if y_fp else None,
        "localization_p2rank": _tool_localization(genes, "p2rank"),
        "localization_fpocket": _tool_localization(genes, "fpocket"),
        "landfall_frozen_test": {
            "note": "Read from results/models/l2/metrics.json. Not recomputed.",
            "model_version": metrics.get("model_version"),
            "B2_gbdt": {k: gbdt.get(k) for k in ("n", "n_pos", "auroc", "auprc", "auroc_ci", "auprc_ci")},
            "n_proteins": len(pocket_rows),
            "n_proteins_with_center_hit": n_hit_proteins,
            "n_ligand_centers": n_lig,
            "n_center_hits": n_hit,
            "median_top3_recall": _median(recalls),
        },
    }
    return out


def summarize_existing() -> dict[str, Any]:
    path = RESULTS / "l2_external_baselines.json"
    doc = json.loads(path.read_text(encoding="utf-8"))
    labels = _labels_by_symbol()
    doc.update(_summaries(doc.get("genes") or [], labels))
    doc["retrieved_at_summarized"] = utc_now()
    path.write_text(json.dumps(doc, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                "out": str(path),
                "B1_p2rank": doc.get("B1_p2rank"),
                "B1_fpocket": doc.get("B1_fpocket"),
                "localization_p2rank": doc.get("localization_p2rank"),
                "localization_fpocket": doc.get("localization_fpocket"),
            },
            default=str,
        ),
        flush=True,
    )
    return doc


def main() -> int:
    if "--summarize" in sys.argv:
        summarize_existing()
        return 0
    smoke = None
    if "--smoke" in sys.argv:
        i = sys.argv.index("--smoke")
        smoke = sys.argv[i + 1] if i + 1 < len(sys.argv) else "P00918"
    run(smoke=smoke)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
