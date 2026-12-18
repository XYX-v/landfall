# Landfall PRD (A+B)

Research and teaching only. Not for clinical decisions. Version target: **v1.1.0** (frozen snapshot was v1.0.2).

This is the product PRD. The stepwise history lives in `docs/plan-a-b.md`.

## Product

| Surface | Who | Data | Where |
|---|---|---|---|
| Atlas | course / public | 18 genes, 26 records | GitHub Pages `#/v/…` |
| Lab | batch / local | 26 demo; 250-gene L1/L2 on this machine | `#/lab`, `landfall annotate` |
| Course | teacher / student | 6 real demo cases | `#/course` |
| Audit | research reading | frozen `results/` | `#/audit` |
| Evidence graph | research / class | 26-record derived view | `#/graph` |

Audit and Graph **read existing files**. They are not a new evaluation, not a leaderboard, and not a clinical report.

## In

- Missense lookup, batch CSV/VCF, local `--scope panel`
- Predict-then-reveal classroom cases
- Frozen-test audit (per-gene L1, calibration, recorded failures)
- Evidence filters over the 26 records, including an EGFR intersect that hits **0**
- `#/drug/:id` reverse lookup from `l3_examples`; gene overview (domains / structure / ClinVar n / L1–L2 tables)
- MAF + multi-allelic VCF; duplicate queries reported, never dropped
- Frozen-file L1 1-star external and L2 external 30 on `#/audit` (no invented domain/substitution strata)
- Opt-in local API; public hosts never probe `127.0.0.1:8000` until clicked

## Out

- Clinical advice, treatment ranking, uploaded “beat the frozen set” loops
- Invented AM / ClinVar / 3D for panel-only genes
- Filling missing scores with 0
- Overwriting `results/models/{l1,l2,l3}/metrics.json`
- Classroom usability numbers without real testers

## Honesty numbers (from `results/` / demo JSON)

- L1 `l1-evo-0.1`: AUROC 0.9517 / AUPRC 0.9726, below AlphaMissense 0.961 / 0.979
- L2 `l2-evo-0.3`: AUPRC 0.4484 / AUROC 0.8448; centre hit **0/32** (`l2-small-0.4` pocket summary)
- L3 product: volume rule `l3-small-0.1`; learned models lose on new targets
- Panel: L1 227/250, L2 105/260
- BRAF V600E: L1 0.992, AM 0.993, L2 0.597, ligand 8.48 Å

## User-owned (not this repo)

Paper, 3-minute recording, filled `docs/usability.md`, course email name/id.
