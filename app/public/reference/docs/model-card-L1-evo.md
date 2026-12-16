# Model card L1-evo — Swiss-Prot MSA + ESM-2 650M missense GBDT

- model_version: `l1-evo-0.1`
- candidate: `msa+esm`
- parent: `l1-small-0.3` (not overwritten)
- git_commit: `3e0aa0ad02df29c0b5d9dc4ba82ba8d354100146` (`results/l1_evo_test.json`)
- trained_at: 2026-12-01T13:47:29+00:00
- preregistered_in: `docs/rule-revision-2026-12-01.md`

## Task
Predict ClinVar P/LP vs B/LB for ≥2-star missense SNVs. Split unit is the frozen 4-mer min-containment sequence cluster used by `l1-small-0.3`. This card does not replace `docs/model-card-L1.md`.

## Features
C features from `l1-small-0.3` plus Swiss-Prot MSA and ESM extras (`pipeline/l1_evo_gate.py` `FEATURE_BOTH`; `results/l1_evo_test.json` `feature_cols`):

- existing C: blosum62, delta_hydro, delta_volume, delta_charge, plddt, burial, in_pocket, lig_dist, ss_H, ss_E, ss_C, loeuf, mis_z, cons, cons_missing, wt_freq, mut_logratio, win_plddt, win_burial, win_hydro, nb_charge, nb_polar, ss_boundary, exposure, cleft, convexity
- new: **msa_depth**, **msa_gap_frac**, **esm_llr**, **esm_wt_logp**, **esm_missing**

AlphaMissense is **not** a feature. Any C+AM comparison is an **集成** (ensemble) baseline only. Missing values stay missing (not filled with 0).

## Train-fold gate (`results/l1_evo_gate.json`)
GroupKFold on train clusters only. Test labels unused. n_train=9227.

- baseline C (without new): AUROC/AUPRC 0.8540755411426113 / 0.9382640823231876
- MSA only: AUROC/AUPRC 0.8991014992902251 / 0.9582409336522398 (paired ΔAUROC +0.04502595814761379, passed)
- ESM only: AUROC/AUPRC 0.9406881154547915 / 0.9739328346204357 (paired ΔAUROC +0.08661257431218017, passed)
- both: AUROC/AUPRC 0.9549080481089218 / 0.9809296227692058 (paired ΔAUROC +0.10083250696631052, passed)

Choice: `msa+esm` (both singles passed and combo vs base passed).

## Frozen test (`results/l1_evo_test.json`, `results/models/l1-evo-0.1/metrics.json`)
**Third use** of the official ≥2-star test clusters (frozen_test_use_count=3). Official `results/models/l1/metrics.json` was not overwritten.

- n_test=3318 (n_pos=2229, n_neg=1089)
- l1-evo-0.1 GBDT AUROC/AUPRC: 0.951687435964935 / 0.9726072505252813
- bootstrap CI (n_boot=200): AUROC 0.9442259305724849–0.9575498174566344; AUPRC 0.9670486515512298–0.9782890207375307
- official l1-small-0.3 GBDT test AUROC: 0.9000035429131231; Δ = +0.05168389305181187
- AlphaMissense on the same official test (`results/models/l1/metrics.json` B_alphamissense): AUROC/AUPRC 0.9607080298472014 / 0.9787522216283748 (n=3317) — external baseline, not a feature

## 1-star external set (`results/l1_evo_star1_external.json`)
ClinVar 1-star missense on the same 33 frozen test-cluster genes. **Not** the official test. Labels are noisier than ≥2-star.

- n_scored=3563 (n_pos=1555, n_neg=2008)
- l1-evo-0.1 AUROC/AUPRC: 0.9325421785526704 / 0.9162260464661587
- AlphaMissense AUROC/AUPRC: 0.9442138199613124 / 0.9338603090400899
- mapping: n_input=4453, n_mapped=3563, n_unmapped=181, n_aa_mismatch=709

For comparison, `l1-small-0.3` on the same slice (`results/l1_star1_external.json`): GBDT AUROC/AUPRC 0.880788742137559 / 0.846396765547684.

## Ablation
Train-fold OOF only (`results/l1_evo_gate.json`). No extra frozen-test scoring.

- baseline C: AUROC 0.8540755411426113
- MSA only: AUROC 0.8991014992902251
- ESM only: AUROC 0.9406881154547915
- both: AUROC 0.9549080481089218

## Weak genes
From `results/l1_evo_gap_diagnosis.txt` (read-only vs stored `per_gene` and `rows.json`; no rescoring):

- size-weighted within-gene AUROC: evo 0.942972 vs AM 0.962357 (32 genes with both classes)
- largest evo−AM gaps (n≥40): CAPN3 (0.823 vs 0.986), DMD (0.672 vs 0.829), FANCA (0.906 vs 0.963)
- **DMD**: stored AUROC 0.6724637681159421, n=74, n_pos=5. Small-sample uncertainty is high; do not treat this as a stable gene-level failure.

## Limits
- ESM-2 650M was pretrained on UniRef50. Homologs of held-out test proteins may appear in that corpus. This is a leakage risk for the ESM features and is disclosed, not removed.
- Frozen-test AUROC remains below AlphaMissense (0.951687 vs 0.960708). AM is an external baseline only; C+AM would be labelled 集成 and is not this model.
- Some genes stay weak (DMD and others in the gap list). Within-gene AUROC with few positives is noisy.
- Official l1-small-0.3 artifacts under `results/models/l1/` are unchanged. Demo scores use `l1-evo-0.1`.
- Research/teaching only. Not a clinical test and not a clinical conclusion.
