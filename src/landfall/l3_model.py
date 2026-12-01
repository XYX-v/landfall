"""Two-tower MLP for L3. Compound vector and mutation vector stay separate until the head."""

from __future__ import annotations

import torch
from torch import nn


class TwoTower(nn.Module):
    def __init__(self, n_comp: int, n_mut: int, hidden: int = 32, dropout: float = 0.1):
        super().__init__()
        self.comp = nn.Sequential(
            nn.Linear(n_comp, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
        )
        self.mut = nn.Sequential(
            nn.Linear(n_mut, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden),
            nn.ReLU(),
        )
        self.cls = nn.Linear(hidden * 2, 1)

    def forward(self, x_comp: torch.Tensor, x_mut: torch.Tensor) -> torch.Tensor:
        h = torch.cat([self.comp(x_comp), self.mut(x_mut)], dim=-1)
        return self.cls(h).squeeze(-1)
