"""Unit tests for L1 v2 unlabeled MSA profile / ESM extra features."""

import numpy as np

from landfall.evo import AA
from landfall.evo_features import (
    ESM_EXTRA_FEATURES,
    PROFILE_FEATURES,
    column_profile,
    henikoff_weights,
    rectangular_msa,
    site_esm_extra,
    site_msa_profile,
)
from pipeline.l1_evo_gate import FEATURE_BOTH
from pipeline.train_l1 import FEATURE_C


def test_l1_v2_features_are_label_free():
    for col in PROFILE_FEATURES + ESM_EXTRA_FEATURES:
        assert col not in {"am_pathogenicity", "y", "clnsig"}
        assert "am_pathogenicity" not in FEATURE_C
        assert "am_pathogenicity" not in FEATURE_BOTH


def test_henikoff_and_profile_logodds():
    # Three sequences, two identical. The unique sequence should get more weight.
    seqs = ["AAAA", "AAAA", "ACCC"]
    columns = ["".join(s[i] for s in seqs) for i in range(4)]
    msa = rectangular_msa(columns, n_homologs=2)
    weights = henikoff_weights(msa)
    assert weights.shape[0] == 3
    assert abs(float(weights.sum()) - 1.0) < 1e-9
    assert weights[2] > weights[0]
    rec = column_profile(msa[:, 1], weights)
    assert rec is not None
    log_odds, entropy, n_eff = rec
    assert n_eff > 1.0
    assert entropy > 0.0
    i_a = AA.index("A")
    i_c = AA.index("C")
    assert log_odds[i_a] > log_odds[i_c]
    cache = {"n_homologs": 2, "columns": columns}
    site = site_msa_profile(cache, 2, "A", "C")
    assert site["msa_profile_missing"] == 0.0
    assert site["msa_lo_wt"] > site["msa_lo_mut"]
    assert site["msa_lo_diff"] == site["msa_lo_wt"] - site["msa_lo_mut"]
    empty = site_msa_profile(None, 1, "A", "C")
    assert empty["msa_profile_missing"] == 1.0
    assert empty["msa_lo_wt"] is None
    assert empty["msa_neff"] is None
    thin = site_msa_profile({"n_homologs": 0, "columns": ["A", "C"]}, 1, "A", "C")
    assert thin["msa_profile_missing"] == 1.0


def test_esm_extra_entropy_rank_window_z():
    # Position 2 strongly prefers C; mutation to A is disfavored there.
    n = 9
    logp = np.full((n, 20), -3.0)
    i_a = AA.index("A")
    i_c = AA.index("C")
    logp[:, i_a] = -0.2
    logp[1, i_c] = -0.01
    logp[1, i_a] = -4.0
    cache = {"logp": logp.tolist()}
    rec = site_esm_extra(cache, 2, "A", "C")
    assert rec["esm_extra_missing"] == 0.0
    assert rec["esm_entropy"] is not None and rec["esm_entropy"] > 0.0
    assert rec["esm_mut_rank"] == 1.0
    assert rec["esm_llr_win3_mean"] is not None
    assert rec["esm_llr_win7_min"] <= rec["esm_llr_win7_mean"]
    # Same (A->C) llr is larger at pos 2 than the protein mean -> positive z.
    assert rec["esm_llr_z_protein"] is not None and rec["esm_llr_z_protein"] > 0.0
    missing = site_esm_extra(None, 1, "A", "C")
    assert missing["esm_extra_missing"] == 1.0
    assert missing["esm_entropy"] is None
    assert missing["esm_mut_rank"] is None
    assert missing["esm_llr_z_protein"] is None
