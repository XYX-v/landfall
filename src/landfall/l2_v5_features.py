"""L2 v5 MLP / one-layer GNN / rank-z / soft labels. Missing stays NaN; never filled with 0."""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Iterable

import numpy as np

from landfall.evo_features_l2 import _finite, protein_zscore
from landfall.l2_v3_features import PCA_SEED, apply_fold_pca, fit_fold_pca, pca_column_names

CA8_RADIUS = 8.0
SOFT_RADIUS = 5.0
SOFT_FLOOR = 0.3
MLP_SEEDS = (20261201, 20261202, 20261203)
BOOT_SEED = 20261201
N_BOOT = 200
DELTA_MIN = 0.01
BASELINE_ID = "spatial+rankz+embed32+pocket2s"

EMBED_MODES = ("full", "pca64", "pca128")
RANK_MODES = ("rank", "z", "rankz")


def _xyz(row: dict[str, Any]) -> tuple[float, float, float] | None:
    try:
        return (float(row["ca_x"]), float(row["ca_y"]), float(row["ca_z"]))
    except (TypeError, ValueError, KeyError):
        return None


def _groups(rows: list[dict[str, Any]]) -> dict[str, list[int]]:
    by: dict[str, list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        by[str(row.get("symbol") or row.get("uniprot") or "")].append(i)
    return by


def nearest_ligand_dist(xyz: tuple[float, float, float], centers: Iterable[dict[str, Any]]) -> float | None:
    best = None
    for center in centers:
        try:
            other = (float(center["x"]), float(center["y"]), float(center["z"]))
        except (TypeError, ValueError, KeyError):
            continue
        d = ((xyz[0] - other[0]) ** 2 + (xyz[1] - other[1]) ** 2 + (xyz[2] - other[2]) ** 2) ** 0.5
        if best is None or d < best:
            best = d
    return best


def residue_ligand_dists(rows: list[dict[str, Any]], genes: dict[str, dict[str, Any]] | None) -> np.ndarray:
    """CA distance to nearest ligand_centers_af. Missing stays NaN, never 0."""
    genes = genes or {}
    out = np.full(len(rows), np.nan, dtype=float)
    for symbol, idxs in _groups(rows).items():
        centers = list((genes.get(symbol) or {}).get("ligand_centers_af") or [])
        if not centers:
            continue
        for i in idxs:
            xyz = _xyz(rows[i])
            if xyz is None:
                continue
            d = nearest_ligand_dist(xyz, centers)
            if d is not None:
                out[i] = d
    return out


def soft_train_labels(
    y: np.ndarray,
    dist: np.ndarray,
    *,
    radius: float = SOFT_RADIUS,
    floor: float = SOFT_FLOOR,
) -> np.ndarray:
    """Hard positives stay 1. Hard negatives within radius get clip(1-d/radius, floor, 1). Missing dist stays 0 if y=0."""
    y_arr = np.asarray(y, dtype=float)
    d_arr = np.asarray(dist, dtype=float)
    out = np.where(y_arr >= 0.5, 1.0, 0.0)
    near = (y_arr < 0.5) & np.isfinite(d_arr) & (d_arr <= float(radius))
    soft = 1.0 - d_arr[near] / float(radius)
    out[near] = np.clip(soft, float(floor), 1.0)
    return out


def ca8_sequence_edges(
    rows: list[dict[str, Any]],
    idxs: Iterable[int] | None = None,
    *,
    radius: float = CA8_RADIUS,
) -> tuple[np.ndarray, np.ndarray]:
    """Undirected edges: sequence neighbors and Cα <= radius Å. Isolated nodes get no edges (no 0-filled neighbors)."""
    idxs = list(range(len(rows))) if idxs is None else [int(i) for i in idxs]
    local = {g: k for k, g in enumerate(idxs)}
    src: list[int] = []
    dst: list[int] = []
    r2 = float(radius) * float(radius)
    buckets: dict[str, list[int]] = defaultdict(list)
    for g in idxs:
        buckets[str(rows[g].get("symbol") or "")].append(g)
    for members in buckets.values():
        coords = [_xyz(rows[g]) for g in members]
        pos = [int(rows[g]["protein_pos"]) for g in members]
        n = len(members)
        linked: set[tuple[int, int]] = set()
        for a in range(n):
            for b in range(a + 1, n):
                seq = abs(pos[a] - pos[b]) == 1
                spatial = False
                if coords[a] is not None and coords[b] is not None:
                    ca, cb = coords[a], coords[b]
                    d2 = (ca[0] - cb[0]) ** 2 + (ca[1] - cb[1]) ** 2 + (ca[2] - cb[2]) ** 2
                    spatial = d2 <= r2
                if not (seq or spatial):
                    continue
                i, j = local[members[a]], local[members[b]]
                pair = (i, j) if i < j else (j, i)
                if pair in linked:
                    continue
                linked.add(pair)
                src.extend([i, j])
                dst.extend([j, i])
    if not src:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    return np.asarray(src, dtype=np.int64), np.asarray(dst, dtype=np.int64)


def protein_score_rank(scores: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Percentile among finite scores in the same protein. Missing stays NaN."""
    out = np.full(len(scores), np.nan, dtype=float)
    for symbol in np.unique(groups):
        idx = np.where(groups == symbol)[0]
        finite = [(_finite(scores[i]), i) for i in idx]
        present = [v for v, _i in finite if v is not None]
        if len(present) < 2:
            continue
        for val, i in finite:
            if val is None:
                continue
            out[i] = float(sum(1 for v in present if v <= val) / len(present))
    return out


def protein_score_z(scores: np.ndarray, groups: np.ndarray) -> np.ndarray:
    """Z-score among finite scores in the same protein. <2 finite -> NaN, never 0-filled missing."""
    out = np.full(len(scores), np.nan, dtype=float)
    for symbol in np.unique(groups):
        idx = np.where(groups == symbol)[0]
        zs = protein_zscore([scores[i] for i in idx])
        for local, i in enumerate(idx):
            if zs[local] is not None:
                out[i] = float(zs[local])
    return out


def apply_rank_mode(scores: np.ndarray, groups: np.ndarray, mode: str) -> np.ndarray:
    if mode == "z":
        return protein_score_z(scores, groups)
    if mode == "rankz":
        rank = protein_score_rank(scores, groups)
        z = protein_score_z(scores, groups)
        z_rank = protein_score_rank(z, groups)
        out = np.full(len(scores), np.nan, dtype=float)
        both = np.isfinite(rank) & np.isfinite(z_rank)
        out[both] = 0.5 * rank[both] + 0.5 * z_rank[both]
        return out
    return protein_score_rank(scores, groups)


def nan_mean_stack(arrays: list[np.ndarray]) -> np.ndarray:
    stacked = np.stack([np.asarray(a, dtype=float) for a in arrays], axis=0)
    mask = np.isfinite(stacked)
    total = np.where(mask, stacked, 0.0).sum(axis=0)
    count = mask.sum(axis=0)
    out = np.full(stacked.shape[1], np.nan, dtype=float)
    ok = count > 0
    out[ok] = total[ok] / count[ok]
    return out


def fit_impute_keep(x_train: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Column median of finite train values. All-missing columns are dropped, never filled with 0."""
    x = np.asarray(x_train, dtype=float)
    med = np.array([np.nanmedian(col) if np.isfinite(col).any() else np.nan for col in x.T], dtype=float)
    keep = np.isfinite(med)
    return med, keep


def apply_impute_keep(x: np.ndarray, med: np.ndarray, keep: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)[:, keep]
    used = med[keep]
    out = x.copy()
    for j, value in enumerate(used):
        miss = ~np.isfinite(out[:, j])
        if miss.any():
            out[miss, j] = float(value)
    return out


def fit_standardize(x_train: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mean = np.nanmean(x_train, axis=0)
    std = np.nanstd(x_train, axis=0)
    std = np.where(np.isfinite(std) & (std > 1e-8), std, np.nan)
    return mean, std


def apply_standardize(x: np.ndarray, mean: np.ndarray, std: np.ndarray) -> np.ndarray:
    out = np.asarray(x, dtype=float).copy()
    ok = np.isfinite(mean) & np.isfinite(std)
    out[:, ok] = (out[:, ok] - mean[ok]) / std[ok]
    return out


def embed_block(embed: np.ndarray, tr: np.ndarray, mode: str, *, seed: int = PCA_SEED) -> np.ndarray:
    """Train-fold PCA 64/128 or full hidden. Missing rows stay NaN. Adds esm_emb_missing."""
    miss = np.where(np.all(np.isfinite(embed), axis=1), 0.0, 1.0).reshape(-1, 1)
    if mode == "full":
        return np.hstack([np.asarray(embed, dtype=float), miss])
    n_pca = 128 if mode == "pca128" else 64
    pca = fit_fold_pca(embed[tr], n_pca, seed=seed)
    pcs = apply_fold_pca(pca, embed, n_pca)
    return np.hstack([pcs, miss])


def embed_feature_names(mode: str) -> list[str]:
    if mode == "full":
        return ["esm_hidden"] + ["esm_emb_missing"]
    n_pca = 128 if mode == "pca128" else 64
    return pca_column_names(n_pca)


def leak_names(names: Iterable[str]) -> list[str]:
    return [c for c in names if "fpocket" in str(c).lower() or "p2rank" in str(c).lower()]


def _device(prefer: str | None = None):
    import torch

    if prefer:
        return torch.device(prefer)
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def _seed_all(seed: int) -> None:
    import torch

    np.random.seed(int(seed))
    torch.manual_seed(int(seed))
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(int(seed))


class ResidueMLP:
    """Two hidden layers + dropout, then logit."""

    def __init__(self, n_in: int, hidden: int = 128, dropout: float = 0.2):
        import torch
        from torch import nn

        self.net = nn.Sequential(
            nn.Linear(int(n_in), int(hidden)),
            nn.ReLU(),
            nn.Dropout(float(dropout)),
            nn.Linear(int(hidden), int(hidden)),
            nn.ReLU(),
            nn.Dropout(float(dropout)),
            nn.Linear(int(hidden), 1),
        )
        self._torch = torch

    def parameters(self):
        return self.net.parameters()

    def train(self):
        self.net.train()
        return self

    def eval(self):
        self.net.eval()
        return self

    def to(self, device):
        self.net.to(device)
        return self

    def state_dict(self):
        return self.net.state_dict()

    def load_state_dict(self, state):
        self.net.load_state_dict(state)
        return self

    def n_hidden_linear(self) -> int:
        from torch import nn

        return sum(1 for m in self.net if isinstance(m, nn.Linear)) - 1

    def n_dropout(self) -> int:
        from torch import nn

        return sum(1 for m in self.net if isinstance(m, nn.Dropout))

    def forward(self, x):
        return self.net(x).squeeze(-1)


class ResidueGNN:
    """One message-passing layer. Isolated nodes use self only; neighbor channel is not a 0-filled feature."""

    def __init__(self, n_in: int, hidden: int = 128, dropout: float = 0.2):
        import torch
        from torch import nn

        self.enc = nn.Linear(int(n_in), int(hidden))
        self.drop = nn.Dropout(float(dropout))
        self.upd = nn.Linear(int(hidden) * 2, int(hidden))
        self.cls = nn.Linear(int(hidden), 1)
        self._torch = torch
        self.n_layers = 1

    def parameters(self):
        return list(self.enc.parameters()) + list(self.upd.parameters()) + list(self.cls.parameters()) + list(self.drop.parameters())

    def train(self):
        self.enc.train()
        self.drop.train()
        self.upd.train()
        self.cls.train()
        return self

    def eval(self):
        self.enc.eval()
        self.drop.eval()
        self.upd.eval()
        self.cls.eval()
        return self

    def to(self, device):
        self.enc.to(device)
        self.drop.to(device)
        self.upd.to(device)
        self.cls.to(device)
        return self

    def state_dict(self):
        return {"enc": self.enc.state_dict(), "upd": self.upd.state_dict(), "cls": self.cls.state_dict()}

    def load_state_dict(self, state):
        self.enc.load_state_dict(state["enc"])
        self.upd.load_state_dict(state["upd"])
        self.cls.load_state_dict(state["cls"])
        return self

    def forward(self, x, src, dst):
        torch = self._torch
        h = self.drop(torch.relu(self.enc(x)))
        if src is not None and src.numel():
            agg = torch.zeros_like(h)
            deg = torch.zeros(h.shape[0], 1, device=h.device, dtype=h.dtype)
            agg.index_add_(0, dst, h[src])
            deg.index_add_(0, dst, torch.ones(src.shape[0], 1, device=h.device, dtype=h.dtype))
            has = deg > 0
            mean = torch.where(has, agg / deg.clamp(min=1.0), torch.zeros_like(h))
        else:
            mean = torch.zeros_like(h)
        h2 = self.drop(torch.relu(self.upd(torch.cat([h, mean], dim=-1))))
        return self.cls(h2).squeeze(-1)


def _pos_weight(y: np.ndarray):
    import torch

    y = np.asarray(y, dtype=float)
    n_pos = float((y >= 0.5).sum())
    n_neg = float((y < 0.5).sum())
    if n_pos <= 0:
        return None
    return torch.tensor([n_neg / n_pos], dtype=torch.float32)


def _early_auprc(y_hard: np.ndarray, logit) -> float:
    import torch

    from landfall.ml_metrics import auroc_auprc

    with torch.no_grad():
        pred = torch.sigmoid(logit).detach().cpu().numpy()
    rec = auroc_auprc(y_hard, pred)
    val = rec.get("auprc")
    return -1.0 if val is None else float(val)


def train_residue_mlp(
    x: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    tr: np.ndarray,
    va: np.ndarray | None = None,
    *,
    hidden: int = 128,
    dropout: float = 0.2,
    lr: float = 1e-3,
    seed: int = BOOT_SEED,
    epochs: int = 40,
    patience: int = 8,
    device: str | None = None,
) -> ResidueMLP:
    import torch

    dev = _device(device)
    _seed_all(seed)
    xt = torch.tensor(np.asarray(x[tr], dtype=np.float32), device=dev)
    yt = torch.tensor(np.asarray(y_train[tr], dtype=np.float32), device=dev)
    model = ResidueMLP(xt.shape[1], hidden=hidden, dropout=dropout).to(dev)
    opt = torch.optim.Adam(model.parameters(), lr=float(lr), weight_decay=1e-4)
    pw = _pos_weight(y_hard[tr])
    if pw is not None:
        pw = pw.to(dev)
    best_state = None
    best = -1.0
    bad = 0
    va = None if va is None or len(va) < 8 else va
    for _epoch in range(int(epochs)):
        model.train()
        opt.zero_grad()
        logit = model.forward(xt)
        loss = torch.nn.functional.binary_cross_entropy_with_logits(logit, yt, pos_weight=pw)
        loss.backward()
        opt.step()
        if va is None:
            continue
        model.eval()
        with torch.no_grad():
            xv = torch.tensor(np.asarray(x[va], dtype=np.float32), device=dev)
            score = _early_auprc(y_hard[va], model.forward(xv))
        if score > best:
            best = score
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            bad = 0
        else:
            bad += 1
            if bad >= patience:
                break
    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    return model


def predict_mlp(model: ResidueMLP, x: np.ndarray, *, device: str | None = None) -> np.ndarray:
    import torch

    dev = _device(device)
    model.to(dev).eval()
    with torch.no_grad():
        xt = torch.tensor(np.asarray(x, dtype=np.float32), device=dev)
        pred = torch.sigmoid(model.forward(xt)).detach().cpu().numpy()
    return np.asarray(pred, dtype=float)


def train_residue_gnn(
    x: np.ndarray,
    y_train: np.ndarray,
    y_hard: np.ndarray,
    src: np.ndarray,
    dst: np.ndarray,
    tr: np.ndarray,
    va: np.ndarray | None = None,
    *,
    hidden: int = 128,
    dropout: float = 0.2,
    lr: float = 1e-3,
    seed: int = BOOT_SEED,
    epochs: int = 40,
    patience: int = 8,
    device: str | None = None,
) -> ResidueGNN:
    import torch

    dev = _device(device)
    _seed_all(seed)
    xt = torch.tensor(np.asarray(x, dtype=np.float32), device=dev)
    yt = torch.tensor(np.asarray(y_train, dtype=np.float32), device=dev)
    src_t = torch.tensor(np.asarray(src, dtype=np.int64), device=dev)
    dst_t = torch.tensor(np.asarray(dst, dtype=np.int64), device=dev)
    tr_t = torch.tensor(np.asarray(tr, dtype=np.int64), device=dev)
    model = ResidueGNN(xt.shape[1], hidden=hidden, dropout=dropout).to(dev)
    opt = torch.optim.Adam(model.parameters(), lr=float(lr), weight_decay=1e-4)
    pw = _pos_weight(y_hard[tr])
    if pw is not None:
        pw = pw.to(dev)
    best_state = None
    best = -1.0
    bad = 0
    va = None if va is None or len(va) < 8 else va
    for _epoch in range(int(epochs)):
        model.train()
        opt.zero_grad()
        logit = model.forward(xt, src_t, dst_t)
        loss = torch.nn.functional.binary_cross_entropy_with_logits(logit[tr_t], yt[tr_t], pos_weight=pw)
        loss.backward()
        opt.step()
        if va is None:
            continue
        model.eval()
        with torch.no_grad():
            va_logit = model.forward(xt, src_t, dst_t)[torch.tensor(np.asarray(va, dtype=np.int64), device=dev)]
            score = _early_auprc(y_hard[va], va_logit)
        if score > best:
            best = score
            raw = model.state_dict()
            best_state = {
                "enc": {k: v.detach().cpu().clone() for k, v in raw["enc"].items()},
                "upd": {k: v.detach().cpu().clone() for k, v in raw["upd"].items()},
                "cls": {k: v.detach().cpu().clone() for k, v in raw["cls"].items()},
            }
            bad = 0
        else:
            bad += 1
            if bad >= patience:
                break
    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    return model


def predict_gnn(model: ResidueGNN, x: np.ndarray, src: np.ndarray, dst: np.ndarray, *, device: str | None = None) -> np.ndarray:
    import torch

    dev = _device(device)
    model.to(dev).eval()
    with torch.no_grad():
        xt = torch.tensor(np.asarray(x, dtype=np.float32), device=dev)
        src_t = torch.tensor(np.asarray(src, dtype=np.int64), device=dev)
        dst_t = torch.tensor(np.asarray(dst, dtype=np.int64), device=dev)
        pred = torch.sigmoid(model.forward(xt, src_t, dst_t)).detach().cpu().numpy()
    return np.asarray(pred, dtype=float)
