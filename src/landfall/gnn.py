"""Tiny CPU message-passing networks for L1 (graph readout) and L2 (node labels)."""

from __future__ import annotations

import torch
from torch import nn

EDGE_DIM = 12  # dist/10 + 8 RBF + unit direction xyz


class GraphReadoutNet(nn.Module):
    def __init__(self, n_in: int, hidden: int = 32, extra: int = 40, dropout: float = 0.1, n_layers: int = 2, edge_dim: int = EDGE_DIM):
        super().__init__()
        self.enc = nn.Linear(n_in, hidden)
        self.msg = nn.Linear(hidden + edge_dim, hidden)
        self.upd = nn.Linear(hidden * 2, hidden)
        self.drop = nn.Dropout(dropout)
        self.n_layers = max(1, int(n_layers))
        self.cls = nn.Linear(hidden * 2 + extra, 1)

    def _prop(self, h: torch.Tensor, src: torch.Tensor, dst: torch.Tensor, ed: torch.Tensor) -> torch.Tensor:
        m = torch.relu(self.msg(torch.cat([h[src], ed], dim=-1)))
        agg = torch.zeros_like(h)
        agg.index_add_(0, dst, m)
        return torch.relu(self.upd(torch.cat([h, agg], dim=-1)))

    def forward(
        self,
        x: torch.Tensor,
        src: torch.Tensor,
        dst: torch.Tensor,
        ed: torch.Tensor,
        center: int,
        extra: torch.Tensor,
    ) -> torch.Tensor:
        h = self.drop(torch.relu(self.enc(x)))
        if src.numel():
            for _ in range(self.n_layers):
                h = self.drop(self._prop(h, src, dst, ed))
        read = torch.cat([h[center], h.mean(dim=0)])
        return self.cls(torch.cat([read, extra])).squeeze(-1)


class NodeNet(nn.Module):
    def __init__(self, n_in: int, hidden: int = 24, dropout: float = 0.1, n_layers: int = 3, edge_dim: int = EDGE_DIM):
        super().__init__()
        self.enc = nn.Linear(n_in, hidden)
        self.msg = nn.Linear(hidden + edge_dim, hidden)
        self.upd = nn.Linear(hidden * 2, hidden)
        self.drop = nn.Dropout(dropout)
        self.n_layers = max(1, int(n_layers))
        self.cls = nn.Linear(hidden, 1)

    def forward(self, x: torch.Tensor, src: torch.Tensor, dst: torch.Tensor, ed: torch.Tensor) -> torch.Tensor:
        h = self.drop(torch.relu(self.enc(x)))
        if src.numel():
            for _ in range(self.n_layers):
                m = torch.relu(self.msg(torch.cat([h[src], ed], dim=-1)))
                agg = torch.zeros_like(h)
                agg.index_add_(0, dst, m)
                h = self.drop(torch.relu(self.upd(torch.cat([h, agg], dim=-1))))
        return self.cls(h).squeeze(-1)


def edges_to_tensors(edges: list[tuple[int, int]], dist: list, device: torch.device) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    if not edges:
        empty = torch.zeros(0, dtype=torch.long, device=device)
        return empty, empty, torch.zeros((0, EDGE_DIM), device=device)
    src = torch.tensor([a for a, _ in edges], dtype=torch.long, device=device)
    dst = torch.tensor([b for _, b in edges], dtype=torch.long, device=device)
    rows: list[list[float]] = []
    for item in dist:
        if isinstance(item, (list, tuple)):
            vec = [float(x) for x in item]
        else:
            vec = [float(item) / 10.0] + [0.0] * (EDGE_DIM - 1)
        if len(vec) < EDGE_DIM:
            vec = vec + [0.0] * (EDGE_DIM - len(vec))
        rows.append(vec[:EDGE_DIM])
    ed = torch.tensor(rows, dtype=torch.float32, device=device)
    return src, dst, ed
