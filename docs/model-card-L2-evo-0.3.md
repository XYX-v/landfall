# Model card L2-evo-0.3 — ligand-binding residue ranking

- model_version: `l2-evo-0.3`
- candidate: `C` (multi-seed MLP + `l2-evo-0.2` GBDT equal blend; ESM full hidden)
- parent: `l2-evo-0.2` / `l2-small-0.4` (official `results/models/l2/metrics.json` not overwritten)
- git_commit: `369952bf750b913511cdf95088212dcd7feec4dd` (`results/l2_v5_test.json`)
- trained_at: 2026-12-01T18:19:42+00:00
- preregistered_in: `docs/rule-revision-2026-12-01.md` (`2026-12-02T02:04:55+08:00`)
- frozen_test_use_count: **5**

Research/teaching only. Not a clinical test. Numbers only from `results/`.

## Task
On ligand-free AlphaFold models, rank UniProt residues that contact a drug-like ligand or organic cofactor (5 Å, SIFTS-mapped mmCIF). Sugars, metals, and crystallisation artifacts are excluded from the main label. This card does not replace `docs/model-card-L2.md`.

## Data
Train: 116 proteins / 31486 residues (ok, AF present, length ≥60, ≥8 positives, not in frozen 32). Test: frozen 32 proteins / 8374 residues / 830 positives (`results/l2_v5_test.json`). Labels: `results/l2_labels.json`, schema `druglike-v1`. Split unit is the same 4-mer min-containment cluster used by `l2-small-0.4`.

## Train-fold gate (`results/l2_v5_gate.json`)
GroupKFold on train proteins. Frozen 32 unused. Baseline `spatial+rankz+embed32+pocket2s` AUPRC 0.32858266176226353. Best id `C` AUPRC 0.42781781092371984, Δ +0.09923514916145632, paired bootstrap 95% CI 0.0907268651761354–0.10629675289378865 (n_boot=200, seed `20261201`), `passed: true`. Hyperparameters frozen from that gate (`embed=full`, `hidden=128`, `dropout=0.1`, `lr=0.001`; MLP seeds 20261201/02/03). Missing features stayed NaN (train-fold median of finite values, never 0).

## Frozen test (`results/l2_v5_test.json`, `results/models/l2-evo-0.3/metrics.json`)
**Fifth use** of the same 32 proteins (`l2-small-0.4`, `l2-small-0.5` unused, `l2-evo-0.1`, `l2-evo-0.2`, this model). Official `results/models/l2/` was not overwritten.

- n_test=8374 (n_pos=830, n_neg=7544)
- l2-evo-0.3 AUPRC/AUROC: **0.4484 / 0.8448** (exact 0.44841023784299516 / 0.844845181361714)
- bootstrap 95% CI (n_boot=200): AUPRC 0.41481692476864035–0.4886379281396911; AUROC 0.8308953087290064–0.8574623736463046
- vs l2-evo-0.2 on the same rows: AUPRC Δ +0.11866959409717792, paired 95% CI 0.10374722657318083–0.13428496637351614, `passed: true`

## External independent validation (`results/l2_external_validation.json`)
Not a sixth frozen-32 scoring. COACH420 + BioLiP NR, UniProt and 4-mer cluster exclusion vs all used Landfall proteins, labels recomputed with the training rule.

- 30 proteins / 10933 residues / 734 positives
- l2-evo-0.3 AUPRC/AUROC: **0.3869 / 0.8327** (exact 0.3868681254310377 / 0.8327126691108522)
- protein bootstrap 95% CI: AUPRC 0.2984321494400012–0.4817060745311469; AUROC 0.7724464090666211–0.8807932078169192
- vs frozen 32: AUPRC −0.06154211241195745

## External baselines (not Landfall features, not “Landfall predicted pockets”)
Frozen 32 (`results/l2_external_baselines.json`, copied into `l2_v5_test.json`):

- fpocket residue AUPRC/AUROC: **0.36049545244035613 / 0.7471292114374785** (n=8374)
- P2Rank residue AUPRC/AUROC: 0.2483336213564984 / 0.6381483487006703 (n=8197)

External 30: P2Rank AUPRC/AUROC 0.17933733191341006 / 0.6740157731133944 (29 proteins). fpocket unavailable (Docker daemon down).

## Pocket location
Pocket-center hit remains **0/32** from `l2-small-0.4` (`results/l2_pocket_summary.json`). This round did not score localization. **Do not claim that Landfall predicts pocket coordinates.** Residue ranking is the reported task.

## Limits
- ESM-2 650M was pretrained on UniRef50. Homologs of held-out or external proteins may appear in that corpus. This leakage risk is disclosed, not removed.
- Frozen 32 has been scored five times. Do not treat a redraw of these proteins as a new independent test.
- External AUPRC is lower than frozen 0.4484; the frozen number is not a generalization claim.
- Missing MSA / ESM / ESM-hidden caches are tagged missing and are not filled with 0.
- Research/teaching only. Not a clinical conclusion.
