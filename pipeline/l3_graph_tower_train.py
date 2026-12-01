"""Train-fold molecular graph tower for L3. Exploratory. Does not score test accessions."""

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

HIDDEN = 32
EPOCHS = 6
LR = 0.001
DROPOUT = 0.1
PATIENCE = 2


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _stop(reason: str) -> dict[str, Any]:
    payload = {
        "retrieved_at": utc_now(),
        "status": "stopped",
        "label": "探索",
        "reason": reason,
        "test_accessions_scored": False,
        "model_version": None,
    }
    path = RESULTS / "l3_graph_tower_train.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False), flush=True)
    return payload


def _graph(smiles: str):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return None
    atoms = []
    for atom in mol.GetAtoms():
        atoms.append(
            [
                atom.GetAtomicNum() / 100.0,
                atom.GetDegree() / 4.0,
                atom.GetFormalCharge() / 4.0,
                float(atom.GetIsAromatic()),
                atom.GetTotalNumHs() / 4.0,
                float(atom.IsInRing()),
            ]
        )
    src, dst, ef = [], [], []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        feat = [float(bond.GetBondTypeAsDouble()) / 3.0, float(bond.GetIsAromatic())]
        src.extend([i, j])
        dst.extend([j, i])
        ef.extend([feat, feat])
    if not atoms:
        return None
    return {
        "x": torch.tensor(atoms, dtype=torch.float32),
        "src": torch.tensor(src, dtype=torch.long) if src else torch.zeros(0, dtype=torch.long),
        "dst": torch.tensor(dst, dtype=torch.long) if dst else torch.zeros(0, dtype=torch.long),
        "e": torch.tensor(ef, dtype=torch.float32) if ef else torch.zeros((0, 2), dtype=torch.float32),
    }


class GraphTower(nn.Module):
    def __init__(self) -> None:
        super().__init__()
        self.atom = nn.Linear(6, HIDDEN)
        self.msg = nn.Linear(HIDDEN + 2, HIDDEN)
        self.upd = nn.Linear(HIDDEN * 2, HIDDEN)
        self.mut = nn.Sequential(nn.Linear(len(MUT_FEATURES), HIDDEN), nn.ReLU(), nn.Dropout(DROPOUT))
        self.cls = nn.Linear(HIDDEN * 2, 1)

    def _pool(self, graph: dict[str, torch.Tensor]) -> torch.Tensor:
        h = torch.relu(self.atom(graph["x"]))
        for _ in range(2):
            if graph["src"].numel() == 0:
                mean = torch.zeros_like(h)
            else:
                neigh = h[graph["dst"]]
                msg = torch.relu(self.msg(torch.cat([neigh, graph["e"]], dim=-1)))
                acc = torch.zeros_like(h)
                acc.index_add_(0, graph["src"], msg)
                deg = torch.zeros(h.shape[0], 1)
                deg.index_add_(0, graph["src"], torch.ones(graph["src"].shape[0], 1))
                mean = acc / deg.clamp(min=1.0)
            h = torch.relu(self.upd(torch.cat([h, mean], dim=-1)))
        return h.mean(dim=0)

    def forward(self, graphs: list[dict[str, torch.Tensor]], mut: torch.Tensor) -> torch.Tensor:
        pooled = torch.stack([self._pool(g) for g in graphs])
        return self.cls(torch.cat([pooled, self.mut(mut)], dim=-1)).squeeze(-1)


def _mut(row: dict[str, Any]) -> list[float]:
    vals = []
    for key in MUT_FEATURES:
        raw = row.get(key)
        vals.append(0.0 if raw is None else float(raw))
    return vals


def run() -> dict[str, Any]:
    ensure_dirs()
    try:
        import rdkit  # noqa: F401
    except ImportError:
        return _stop("rdkit is not installed; SMILES were not parsed into a graph")
    per = _load(RESULTS / "l3_per_target.json")
    test_acc = {row["accession"] for row in per.get("test") or []}
    train_acc = {row["accession"] for row in per.get("train") or []}
    pairs = _load(SLICES / "l3" / "pairs.json")
    rows = [r for r in pairs if r.get("accession") in train_acc and r.get("accession") not in test_acc]
    leaked = [r for r in rows if r.get("accession") in test_acc]
    if leaked:
        return _stop("train filter failed; refused to continue")
    graphs = []
    kept = []
    n_bad = 0
    seen: dict[str, Any] = {}
    for row in rows:
        smiles = row.get("canonical_smiles") or ""
        if smiles not in seen:
            seen[smiles] = _graph(smiles)
        graph = seen[smiles]
        if graph is None:
            n_bad += 1
            continue
        graphs.append(graph)
        kept.append(row)
    if len(kept) < 50 or len({r["accession"] for r in kept}) < 3 or len({int(r["y"]) for r in kept}) < 2:
        return _stop(f"too few parsable train graphs: {len(kept)}")
    y = np.array([int(r["y"]) for r in kept], dtype=np.float32)
    groups = np.array([r["accession"] for r in kept])
    mut = torch.tensor([_mut(r) for r in kept], dtype=torch.float32)
    oof = np.full(len(kept), np.nan)
    gkf = GroupKFold(n_splits=3)
    fold_notes = []
    for fold, (tr, va) in enumerate(gkf.split(np.zeros(len(kept)), y, groups)):
        if len(set(y[tr].tolist())) < 2 or len(set(y[va].tolist())) < 2:
            fold_notes.append({"fold": fold, "status": "one_class"})
            continue
        model = GraphTower()
        opt = torch.optim.Adam(model.parameters(), lr=LR)
        loss_fn = nn.BCEWithLogitsLoss()
        best_state = None
        best = -1.0
        wait = 0
        tr_idx = tr.tolist()
        va_idx = va.tolist()
        for epoch in range(EPOCHS):
            model.train()
            order = np.random.default_rng(20261120 + fold * 17 + epoch).permutation(tr_idx)
            for start in range(0, len(order), 128):
                batch = order[start : start + 128].tolist()
                opt.zero_grad()
                logit = model([graphs[i] for i in batch], mut[batch])
                loss = loss_fn(logit, torch.tensor(y[batch], dtype=torch.float32))
                loss.backward()
                opt.step()
            model.eval()
            with torch.no_grad():
                pred = torch.sigmoid(model([graphs[i] for i in va_idx], mut[va_idx])).numpy()
            rec = auroc_auprc(y[va], pred)
            score = rec.get("auprc") or -1.0
            if score > best:
                best = float(score)
                best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
                wait = 0
            else:
                wait += 1
                if wait >= PATIENCE:
                    break
        if best_state is not None:
            model.load_state_dict(best_state)
        model.eval()
        with torch.no_grad():
            oof[va] = torch.sigmoid(model([graphs[i] for i in va_idx], mut[va_idx])).numpy()
        fold_notes.append({"fold": fold, "n_val": int(len(va)), "best_inner_auprc": None if best < 0 else best})
        print(json.dumps(fold_notes[-1], ensure_ascii=False), flush=True)
    mask = np.isfinite(oof)
    graph_metrics = auroc_auprc(y[mask], oof[mask])
    volume = auroc_auprc([int(kept[i]["y"]) for i in range(len(kept)) if mask[i]], [rule_score(kept[i], kind="volume") for i in range(len(kept)) if mask[i]])
    payload = {
        "retrieved_at": utc_now(),
        "status": "ok",
        "label": "探索",
        "model_version": None,
        "not_l3_small_0_2": True,
        "test_accessions_scored": False,
        "n_test_accessions_held_out": len(test_acc),
        "n_train_accessions": len({r["accession"] for r in kept}),
        "n_train_rows": len(kept),
        "n_smiles_unparsed": n_bad,
        "epochs_cap": EPOCHS,
        "folds": fold_notes,
        "oof": graph_metrics,
        "volume_rule_same_rows": volume,
        "note": "GroupKFold on L3 train accessions only. The 55 target-holdout test accessions were not scored. This does not replace l3-small-0.1.",
    }
    (RESULTS / "l3_graph_tower_train.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"oof": graph_metrics, "volume": volume, "n": len(kept), "bad": n_bad}, ensure_ascii=False), flush=True)
    return payload


def main() -> int:
    run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
