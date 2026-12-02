# Landfall evaluation

Every number below is copied from a file under `results/`. This page is the checklist for the in-app Models view and the paper. Product models: `l1-evo-0.1`, `l2-evo-0.3`, `l3-small-0.1` (volume rule). Official `results/models/l1/` and `results/models/l2/` were not overwritten. Test sets are not reused to retune.

## Mapping

| Check | File | Value |
|---|---|---|
| Consequence vs VEP REST, 2000 ClinVar SNVs | `results/consequence_vs_vep.json` | 2000/2000, concordance 1.0 |
| SIFTS residue AA, 1000 samples | `results/sifts_residue_check.json` | 996/1000, concordance 0.996 |

## L1 pathogenicity (cluster hold-out)

Product: `l1-evo-0.1` (`results/l1_evo_test.json`; frozen-test use count 3). Parent `l1-small-0.3` remains under `results/models/l1/`.

| Model | AUROC | AUPRC | source |
|---|---|---|---|
| A1 LOEUF | 0.760 | 0.844 | `results/models/l1/metrics.json` test.baselines.A_loeuf |
| A2 ClinVar-embedded AF | 0.191 | 0.175 | same, A_clinvar_pop_af |
| B AlphaMissense (external) | 0.961 | 0.979 | B_alphamissense |
| C GBDT `l1-small-0.3` | 0.900 | 0.943 | test.models.C_gbdt |
| D structure GNN | 0.911 | 0.950 | test.models.D_gnn |
| **C `l1-evo-0.1` (product)** | **0.9517** | **0.9726** | `results/l1_evo_test.json` test |
| C no structure | 0.739 | 0.848 | test.ablation.no_structure |
| C no pocket | 0.898 | 0.941 | test.ablation.no_pocket |
| C no pLDDT | 0.902 | 0.945 | test.ablation.no_plddt |

`l1-evo-0.1` exact: AUROC 0.951687435964935 / AUPRC 0.9726072505252813 (n=3318). Demo missense tables: `demo-data/scores/l1_*.json`. ESM pretraining may include homologs of test proteins.

## L2 ligand-binding residues (cluster hold-out)

Product: `l2-evo-0.3` (`results/l2_v5_test.json`; frozen-test use count **5**). Parent `l2-small-0.4` remains under `results/models/l2/`. fpocket / P2Rank are external baselines, not Landfall features and not “Landfall predicted pockets”.

| Model | AUROC | AUPRC | source |
|---|---|---|---|
| B0 conservation | 0.505 | 0.102 | `results/l2_b0_conservation.json` (n=1085 residues with homologs) |
| B1 fpocket | 0.747 | 0.360 | `results/l2_external_baselines.json` |
| B1 P2Rank | 0.638 | 0.248 | same |
| B2 GBDT `l2-small-0.4` | 0.700 | 0.225 | `results/models/l2/metrics.json` |
| D GNN (trained, unused) | 0.693 | 0.183 | same |
| **`l2-evo-0.3` frozen 32 (product)** | **0.8448** | **0.4484** | `results/l2_v5_test.json` test |
| `l2-evo-0.3` external 30 | 0.8327 | 0.3869 | `results/l2_external_validation.json` |

Exact frozen: AUROC 0.844845181361714 / AUPRC 0.44841023784299516 (n=8374, 32 proteins). Exact external: AUROC 0.8327126691108522 / AUPRC 0.3868681254310377 (n=10933, 30 proteins).

Pocket-level Landfall mean recall 0.091, mean Top-20 hit 0.249, mean center-hit@4Å **0.0** (`results/l2_pocket_summary.json`, still `l2-small-0.4`). **Do not claim pocket-coordinate prediction.** Metal contacts: 79 residues on 7/32 test proteins, not in the main label (`results/l2_metal_stratum.json`).

## L3 ≥10× potency loss

Feasibility pass: 10650 pairs, 182 targets, 6137 scaffolds (`results/l3_feasibility.json`). Product remains the **volume rule** (`l3-small-0.1`). Learned models did not replace it. Label noise ceiling: **40.7%** of multi-compound mutations mix y across compounds (`results/l3_v2_diagnosis.json` `label_noise.frac_multi_compound_mutations_mixed` = 0.40718562874251496). That mixed-y is mostly compound-specific SAR, not a reason to claim a better mutation-only model.

| Protocol | Model | AUROC | AUPRC | source |
|---|---|---|---|---|
| Target hold-out (official) | volume rule | 0.718 | 0.342 | `results/models/l3/metrics.json` |
| Target hold-out | logreg | 0.557 | 0.238 | same |
| Target hold-out | GBDT | 0.504 | 0.213 | same |
| Target hold-out | two-tower MLP | 0.423 | 0.204 | same |
| Scaffold hold-out | GBDT | 0.806 | 0.493 | same |
| Train OOF only | ligsite “in pocket” rule | 0.502 / 0.139 | `results/l3_pocket_rule_train.json` |

Per-target n: `results/l3_per_target.json`. Dual tower is two MLPs, not molecular graphs. ONNX export: `results/onnx_check.json` (unverified unless skl2onnx is installed).
