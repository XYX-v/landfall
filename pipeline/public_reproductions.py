"""Three public-method checks. Numbers in the result file come from this script."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.ml_metrics import auroc_auprc  # noqa: E402
from landfall.mmcif import read_atoms  # noqa: E402
from landfall.pockets import experimental_pockets  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RAW, RESULTS, ensure_dirs  # noqa: E402
from pipeline.train_l2 import _cif_path  # noqa: E402


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def alphamissense() -> dict[str, Any]:
    rows = [
        r
        for r in _load(RESULTS / "models" / "l1" / "rows.json")
        if r.get("split") == "test" and r.get("am_pathogenicity") is not None and r.get("y") is not None
    ]
    y = [int(r["y"]) for r in rows]
    s = [float(r["am_pathogenicity"]) for r in rows]
    metrics = auroc_auprc(y, s)
    pos = [v for v, lab in zip(s, y) if lab == 1]
    neg = [v for v, lab in zip(s, y) if lab == 0]
    return {
        "id": "alphamissense_clinvar",
        "n": len(rows),
        "n_pos": len(pos),
        "n_neg": len(neg),
        "auroc": metrics["auroc"],
        "auprc": metrics["auprc"],
        "mean_score_pathogenic": float(np.mean(pos)) if pos else None,
        "mean_score_benign": float(np.mean(neg)) if neg else None,
        "published": {
            "citation": "Cheng et al., Science 2023",
            "doi": "10.1126/science.adg7492",
            "auroc": 0.940,
            "n": 18924,
            "note": "Published figure is per-gene balanced ClinVar. This script uses the local frozen L1 test rows. The two sets are not the same, so this is a magnitude check.",
        },
    }


def _min_ligand(cif: Path, acc: str, pos: int) -> dict[str, Any]:
    atoms = read_atoms(cif)
    site = [
        a
        for a in atoms
        if a.group == "ATOM" and a.sifts_num == pos and a.sifts_acc and acc in str(a.sifts_acc)
    ]
    if not site:
        return {"status": "residue_absent", "pdb_id": cif.name[:4].lower()}
    pockets = experimental_pockets(cif, mutation_uniprot=pos, uniprot_acc=acc, atoms=atoms)
    best = None
    for pocket in pockets.get("pockets") or []:
        dist = (pocket.get("mutation") or {}).get("min_dist_to_ligand")
        if dist is None:
            continue
        best = dist if best is None else min(best, dist)
    return {
        "status": "ok" if best is not None else "no_druglike_ligand",
        "pdb_id": cif.name[:4].lower(),
        "min_distance_A": best,
        "n_site_atoms": len(site),
    }


def structures() -> dict[str, Any]:
    cases = [
        ("EGFR T790M", "P00533", "4wd5", 790, "gatekeeper"),
        ("ABL1 T315I", "P00519", "5mo4", 315, "gatekeeper"),
        ("BRAF V600E", "P15056", "1uwh", 600, "activation segment, not the gatekeeper"),
    ]
    rows = []
    for name, acc, pdb, pos, role in cases:
        cif = _cif_path(pdb)
        rec = {"query": name, "role": role, "uniprot": acc, "residue": pos}
        if cif is None:
            rec["status"] = "missing_cif"
        else:
            rec.update(_min_ligand(cif, acc, pos))
        rows.append(rec)
    return {
        "id": "kinase_positions",
        "rows": rows,
        "citations": [
            {"doi": "10.1038/nsmb.1486", "note": "Azam et al. identify ABL T315I and EGFR T790M as gatekeeper substitutions. PMC2575426."},
            {"doi": "10.1126/scitranslmed.3000758", "note": "Whittaker et al. The BRAF gatekeeper used in that resistance study is T529. V600E is the oncogenic activation-segment mutation."},
        ],
    }


def constraint() -> dict[str, Any]:
    rows = [r for r in _load(RESULTS / "models" / "l1" / "rows.json") if r.get("loeuf") is not None and r.get("y") is not None]
    genes: dict[str, list[int]] = {}
    loeuf: dict[str, float] = {}
    for row in rows:
        genes.setdefault(row["symbol"], []).append(int(row["y"]))
        loeuf[row["symbol"]] = float(row["loeuf"])
    ordered = sorted(loeuf, key=lambda s: loeuf[s])
    mid = len(ordered) // 2
    low, high = set(ordered[:mid]), set(ordered[mid:])

    def _rate(group: set[str]) -> dict[str, float | int]:
        labs = [y for s in group for y in genes[s]]
        return {"n": len(labs), "n_pathogenic": int(sum(labs)), "fraction": float(np.mean(labs)) if labs else None}

    a, b = _rate(low), _rate(high)
    odds = None
    if a["n"] and b["n"] and 0 < a["fraction"] < 1 and 0 < b["fraction"] < 1:
        odds = (a["fraction"] / (1 - a["fraction"])) / (b["fraction"] / (1 - b["fraction"]))
    return {
        "id": "gnomad_constraint_clinvar",
        "source_constraint": "loeuf already attached on local L1 rows from gnomAD v4.1",
        "source_labels": "local ClinVar P/LP vs B/LB rows",
        "n_genes": len(ordered),
        "low_loeuf": a,
        "high_loeuf": b,
        "odds_pathogenic_low_vs_high": odds,
        "note": "Low LOEUF is the more constrained half. The script reports the pathogenic fraction in each half. A fraction that is lower in the constrained half is kept as measured.",
    }


def run() -> dict[str, Any]:
    ensure_dirs()
    payload = {
        "retrieved_at": utc_now(),
        "checks": [alphamissense(), structures(), constraint()],
    }
    path = RESULTS / "public_reproductions.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(path), "n": len(payload["checks"])}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
