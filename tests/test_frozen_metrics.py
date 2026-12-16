import json
from pathlib import Path

import pytest

from landfall.frozen import (
    FROZEN_L1_METRICS,
    FROZEN_L2_METRICS,
    FrozenMetricsError,
    is_frozen_metrics,
    refuse_write,
)


ROOT = Path(__file__).resolve().parents[1]


def test_refuse_write_official_l1_l2():
    with pytest.raises(FrozenMetricsError):
        refuse_write(FROZEN_L1_METRICS)
    with pytest.raises(FrozenMetricsError):
        refuse_write(FROZEN_L2_METRICS)
    assert is_frozen_metrics(ROOT / "results" / "models" / "l1" / "metrics.json")
    assert not is_frozen_metrics(ROOT / "results" / "l1_evo_test.json")


def test_official_metrics_still_parent_models():
    l1 = json.loads(FROZEN_L1_METRICS.read_text(encoding="utf-8"))
    assert l1["model_version"] == "l1-small-0.3"
    l2 = json.loads(FROZEN_L2_METRICS.read_text(encoding="utf-8"))
    assert l2["model_version"] == "l2-small-0.4"


def test_product_numbers_match_readme_rounding():
    l1 = json.loads((ROOT / "results" / "l1_evo_test.json").read_text(encoding="utf-8"))
    assert round(l1["test"]["auroc"], 4) == 0.9517
    assert round(l1["test"]["auprc"], 4) == 0.9726
    l2 = json.loads((ROOT / "results" / "l2_v5_test.json").read_text(encoding="utf-8"))
    assert round(l2["test"]["auprc"], 4) == 0.4484
    assert round(l2["test"]["auroc"], 4) == 0.8448
    pocket = json.loads((ROOT / "results" / "l2_pocket_summary.json").read_text(encoding="utf-8"))
    assert pocket["landfall_pocket_on_frozen_test"]["mean_center_hit_4A"] == 0.0
    assert pocket["model_version"] == "l2-small-0.4"
