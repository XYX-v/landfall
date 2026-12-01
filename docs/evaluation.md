# Landfall evaluation

Every number below is copied from a file under `results/`. This page is the checklist for the in-app Models view and the paper. Models are frozen: `l1-small-0.3`, `l2-small-0.4`, `l3-small-0.1`. Test sets are not reused.

## Mapping

| Check | File | Value |
|---|---|---|
| Consequence vs VEP REST, 2000 ClinVar SNVs | `results/consequence_vs_vep.json` | 2000/2000, concordance 1.0 |
| SIFTS residue AA, 1000 samples | `results/sifts_residue_check.json` | 996/1000, concordance 0.996 |

## L1 pathogenicity (cluster hold-out)

| Model | AUROC | AUPRC | source |
|---|---|---|---|
| A1 LOEUF | 0.760 | 0.844 | `results/models/l1/metrics.json` test.baselines.A_loeuf |
| A2 ClinVar-embedded AF | 0.191 | 0.175 | same, A_clinvar_pop_af |
| B AlphaMissense (external) | 0.961 | 0.979 | B_alphamissense |
| C GBDT | 0.900 | 0.943 | test.models.C_gbdt |
| D structure GNN | 0.911 | 0.950 | test.models.D_gnn |
| C no structure | 0.739 | 0.848 | test.ablation.no_structure |
| C no pocket | 0.898 | 0.941 | test.ablation.no_pocket |
| C no pLDDT | 0.902 | 0.945 | test.ablation.no_plddt |

GBDT/GNN Brier 0.118 / 0.113. Fail cases and per-gene tables are in the same metrics file. Domain annotations are displayed, not trained. Demo 20×L GBDT tables: `demo-data/scores/l1_*.json` and `results/l1_demo_precompute.json`.

## L2 ligand-binding residues (cluster hold-out)

| Model | AUROC | AUPRC | source |
|---|---|---|---|
| B0 conservation | 0.505 | 0.102 | `results/l2_b0_conservation.json` (n=1085 residues with homologs) |
| B1 fpocket | 0.747 | 0.360 | `results/l2_external_baselines.json` |
| B1 P2Rank | 0.638 | 0.248 | same |
| B2 GBDT (official Landfall) | 0.700 | 0.225 | `results/models/l2/metrics.json` |
| D GNN (trained, unused in product) | 0.693 | 0.183 | same |

Pocket-level Landfall mean recall 0.091, mean Top-20 hit 0.249, mean center-hit@4Å 0.0 (`results/l2_pocket_summary.json`). P2Rank localization is stronger. Metal contacts: 79 residues on 7/32 test proteins, not in the main label (`results/l2_metal_stratum.json`).

## L3 ≥10× potency loss

Feasibility pass: 10650 pairs, 182 targets, 6137 scaffolds (`results/l3_feasibility.json`).

| Protocol | Model | AUROC | AUPRC | source |
|---|---|---|---|---|
| Target hold-out (official) | volume rule | 0.718 | 0.342 | `results/models/l3/metrics.json` |
| Target hold-out | logreg | 0.557 | 0.238 | same |
| Target hold-out | GBDT | 0.504 | 0.213 | same |
| Target hold-out | two-tower MLP | 0.423 | 0.204 | same |
| Scaffold hold-out | GBDT | 0.806 | 0.493 | same |
| Train OOF only | ligsite “in pocket” rule | 0.502 / 0.139 | `results/l3_pocket_rule_train.json` |

Per-target n: `results/l3_per_target.json`. Dual tower is two MLPs, not molecular graphs. ONNX export: `results/onnx_check.json` (unverified unless skl2onnx is installed).
