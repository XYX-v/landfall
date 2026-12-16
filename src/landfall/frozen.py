"""Official metrics files that must not be overwritten.

Product L1/L2 numbers live in results/l1_evo_test.json and results/l2_v5_test.json.
The parent models in results/models/{l1,l2}/metrics.json stay as l1-small-0.3
and l2-small-0.4. Train/publish scripts must call refuse_write before opening
those two paths for write.
"""

from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "results"

FROZEN_L1_METRICS = RESULTS / "models" / "l1" / "metrics.json"
FROZEN_L2_METRICS = RESULTS / "models" / "l2" / "metrics.json"
FROZEN_METRIC_FILES = (FROZEN_L1_METRICS, FROZEN_L2_METRICS)


class FrozenMetricsError(PermissionError):
    """Raised when a script would replace an official metrics.json."""


def is_frozen_metrics(path: Path | str) -> bool:
    target = Path(path).resolve()
    return any(target == frozen.resolve() for frozen in FROZEN_METRIC_FILES)


def refuse_write(path: Path | str) -> None:
    if is_frozen_metrics(path):
        raise FrozenMetricsError(
            f"refusing to overwrite frozen official metrics: {Path(path)}. "
            "Product numbers live in results/l1_evo_test.json and results/l2_v5_test.json."
        )
