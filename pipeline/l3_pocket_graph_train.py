"""Pocket-residue graph on L3 train folds. Exploratory. Does not score the 55 test accessions."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import torch
from sklearn.model_selection import GroupKFold
from torch import nn

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.l3_chembl import MUT_FEATURES, rule_score  # noqa: E402
from landfall.ml_metrics import auroc_auprc  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, SLICES, ensure_dirs  # noqa: E402

GATE = 0.03
EPOCHS = 4


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _sites(acc: str, cache: dict[str, dict[str, Any]]) -> dict[str, Any]:
    if acc not in cache:
        path = SLICES / "l3_site_geom" / f"{acc}.json"
        cache[acc] = _load(path) if path.exists() else {}
    return cache[acc]


def _nodes(sites: dict[str, Any], pos: int | None) -> torch.Tensor | None:
    block = sites.get("sites") or {}
    if not block:
        return None
    rows = []
    for key, site in list(block.items())[:12]:
        try:
            here = int(key) == int(pos)
        except (TypeError, ValueError):
            here = False
        rows.append(
            [
                float(site.get("plddt") or 0) / 100.0,
                float(site.get("burial") or 0),
                float(site.get("cleft") or 0),
                float(site.get("ligsite") or 0) / 10.0,
                float(site.get("pocketness") or 0) / 10.0,
                1.0 if here else 0.0,
            ]
        )
    return torch.tensor(rows, dtype=torch.float32)


class PocketTower(nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.msg = nn.Linear(6, 16)
        self.mut = nn.Sequential(nn.Linear(len(MUT_FEATURES), 16), nn.ReLU())
        self.out = nn.Linear(32, 1)

    def forward(self, nodes: torch.Tensor, mask: torch.Tensor, mut: torch.Tensor) -> torch.Tensor:
        h = torch.relu(self.msg(nodes))
        denom = mask.sum(dim=1, keepdim=True).clamp(min=1.0)
        pooled = (h * mask.unsqueeze(-1)).sum(dim=1) / denom
        return self.out(torch.cat([pooled, self.mut(mut)], dim=1)).squeeze(-1)


def run() -> dict[str, Any]:
    ensure_dirs()
    per = _load(RESULTS / "l3_per_target.json")
    test = {row["accession"] for row in per["test"]}
    train = {row["accession"] for row in per["train"]}
    pairs = [r for r in _load(SLICES / "l3" / "pairs.json") if r.get("accession") in train and r.get("accession") not in test]
    cache: dict[str, dict[str, Any]] = {}
    kept = []
    for row in pairs:
        nodes = _nodes(_sites(str(row["accession"]), cache), row.get("first_pos"))
        if nodes is None:
            continue
        kept.append((row, nodes))
    y = np.array([int(r["y"]) for r, _ in kept])
    groups = np.array([r["accession"] for r, _ in kept])
    volume = np.array([float(rule_score(r, kind="volume") or 0) for r, _ in kept])
    nodes = torch.zeros(len(kept), 12, 6)
    mask = torch.zeros(len(kept), 12)
    mut = torch.zeros(len(kept), len(MUT_FEATURES))
    for i, (row, block) in enumerate(kept):
        n = min(12, block.shape[0])
        nodes[i, :n] = block[:n]
        mask[i, :n] = 1
        mut[i] = torch.tensor([float(row.get(k) or 0) for k in MUT_FEATURES])
    oof = np.full(len(kept), np.nan)
    if len(kept) < 200 or len(set(groups)) < 3:
        payload = {"retrieved_at": utc_now(), "status": "stopped", "reason": "too few pocket graphs", "n": len(kept), "test_accessions_scored": False, "label": "探索", "model_version": None}
    else:
        fold_scores = []
        loss_fn = nn.BCEWithLogitsLoss()
        for fold, (tr, te) in enumerate(GroupKFold(n_splits=3).split(np.zeros(len(kept)), y, groups)):
            model = PocketTower()
            opt = torch.optim.Adam(model.parameters(), lr=0.001)
            tr_t = torch.tensor(tr, dtype=torch.long)
            for _ in range(EPOCHS):
                model.train()
                perm = tr_t[torch.randperm(len(tr_t))]
                for start in range(0, len(perm), 512):
                    batch = perm[start : start + 512]
                    opt.zero_grad()
                    logits = model(nodes[batch], mask[batch], mut[batch])
                    loss = loss_fn(logits, torch.tensor(y[batch.numpy()], dtype=torch.float32))
                    loss.backward()
                    opt.step()
            model.eval()
            with torch.no_grad():
                pred = torch.sigmoid(model(nodes[te], mask[te], mut[te])).numpy()
            oof[te] = pred
            fold_scores.append(auroc_auprc(y[te].tolist(), pred.tolist()))
        scored = ~np.isnan(oof)
        graph = auroc_auprc(y[scored].tolist(), oof[scored].tolist())
        vol = auroc_auprc(y[scored].tolist(), volume[scored].tolist())
        delta = None if graph["auprc"] is None or vol["auprc"] is None else graph["auprc"] - vol["auprc"]
        payload = {
            "retrieved_at": utc_now(),
            "status": "ok" if delta is not None and delta >= GATE else "gate_fail",
            "label": "探索",
            "model_version": None,
            "not_l3_small_0_2": True,
            "test_accessions_scored": False,
            "n_test_accessions_held_out": len(test),
            "n_rows": int(scored.sum()),
            "graph": graph,
            "volume_same_rows": vol,
            "delta_auprc": delta,
            "gate": "OOF AUPRC must beat the volume rule by at least 0.03",
            "folds": fold_scores,
            "note": "Nodes are ligand-free site geometries already stored per accession. fpocket and P2Rank are not features. A failed gate is recorded and not applied to the 55 test proteins.",
        }
    path = RESULTS / "l3_pocket_graph_train.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "n_rows", "delta_auprc", "graph", "volume_same_rows") if k in payload}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
