# UI data contract (demo index + scores)

For the Models / gene views. **Do not delete existing `web/src/data/types.ts` fields.** New keys below are additive. Numbers only from `results/` via publish scripts. Research/teaching; not clinical.

Product models: `l1-evo-0.1`, `l2-evo-0.3`, `l3-small-0.1` (volume rule).

## `demo-data/index.json` / `web/public/demo-data/index.json`

Existing `DemoIndex` keys stay. After this drop:

### `l2` (updated in place)

| Field | Meaning | Source |
|---|---|---|
| `model_version` | Product L2, now `l2-evo-0.3` | `results/l2_v5_test.json` |
| `n_test` | Frozen 32 residue n (8374) | same `test.n` |
| `gbdt_auroc` / `gbdt_auprc` | Product frozen-test AUROC / AUPRC (0.8448 / 0.4484) | same `test` |
| `gnn_auroc` / `gnn_auprc` | Unused GNN from `l2-small-0.4` | unchanged historical |
| `fpocket_auroc` / `fpocket_auprc` | External baseline on frozen 32 (AUPRC 0.360) | `results/l2_external_baselines.json` |
| `p2rank_auroc` / `p2rank_auprc` | External baseline on frozen 32 | same |
| `n_test_genes` | 32 | `n_test_proteins` |
| `mean_pocket_recall` | Still `l2-small-0.4` localization | `results/l2_pocket_summary.json` |
| `b0_conservation_auroc` / `b0_conservation_auprc` | Conservation baseline | `results/l2_b0_conservation.json` |
| `metal_n_residues` / `metal_n_genes` | Metal stratum, not main labels | `results/l2_metal_stratum.json` |

### `l2` new optional fields (add only)

| Field | Type | Meaning |
|---|---|---|
| `frozen_test_use_count` | number | 5. Same 32 proteins scored five times. |
| `gbdt_auroc_ci` / `gbdt_auprc_ci` | `[lo, hi]` | Frozen-test bootstrap, n_boot=200 |
| `external_auroc` / `external_auprc` | number | Independent 30-protein panel |
| `external_n_proteins` / `external_n` | number | 30 / 10933 |
| `pocket_center_hit` | string | `l2-small-0.4 0/32; not scored this round` |
| `parent_model` | string | `l2-small-0.4` (official metrics.json kept) |
| `note` | string | ESM homolog leakage; do not claim pocket location |

fpocket / P2Rank are **not** Landfall features and **not** “Landfall predicted pockets”.

### `l2_evo` (new top-level, parallel to `l1_evo`)

| Field | Meaning |
|---|---|
| `model_version` | `l2-evo-0.3` |
| `n` / `n_pos` / `n_neg` | Frozen-test sizes |
| `source` | `results/l2_v5_test.json` |
| `official_test_used` | true |
| `frozen_test_use_count` | 5 |
| `auroc` / `auprc` / `*_ci` | Frozen-test point + CI |
| `train_fold_auprc` / `train_fold_id` | Gate C, AUPRC 0.4278 |
| `roc` / `pr` | **Empty arrays.** Residue curve points were not stored with the frozen-test payload. Use `auroc`/`auprc`. Do not invent curves. |
| `status` | `ok` if adopted |
| `note` | Why roc/pr are empty |

### `l2_external` (new top-level)

| Field | Meaning |
|---|---|
| `source` | `coach420+biolip_nr` |
| `official_test_used` | false |
| `frozen_32_scored` | false |
| `n_proteins` / `n` / `n_pos` | 30 / 10933 / 734 |
| `auroc` / `auprc` / CIs / `mean_per_protein_auprc` | `l2-evo-0.3` on the external panel |
| `p2rank_auroc` / `p2rank_auprc` | External tool on that panel (29 proteins) |
| `fpocket_*` | null if Docker was down; `fpocket_unavailable` true |
| `delta_vs_frozen32_auprc` | External minus frozen (negative) |
| `note` | Independent panel; ESM homolog risk |

### `adopted_variants`

`task: "L2-evo"` now has `model_version: "l2-evo-0.3"` and a summary that includes frozen 5th-use AUPRC/AUROC plus external 30-protein numbers.

### `failed_gates`

Unchanged shape `{ task, status, summary }`. Still includes earlier L1/L2/L3 gates that did not replace the product.

### `l1` / `l1_evo`

Unchanged keys. Product L1 scores in `scores/l1_*.json` are `l1-evo-0.1`. Index `l1` still holds `l1-small-0.3` plus GNN; `l1_evo` holds the adopted GBDT OOF curves. Models page should label `l1-evo-0.1` as product (frozen test 0.9517 / 0.9726).

### `l3`

Unchanged. Volume rule. Call out noise ceiling 40.7% from `results/l3_v2_diagnosis.json` in copy, not as a new index field unless you add `l3.noise_ceiling` later (additive only).

## `scores/l2_*.json`

Written for demo genes under both `demo-data/scores/` and `web/public/demo-data/scores/`. Panel genes also live in `results/panel_scores/l2_*.json`.

| Field | Meaning |
|---|---|
| `model_version` | `l2-evo-0.3` |
| `predictor` | `mlp_gbdt_blend` (UI may keep reading `residues[].p_gbdt`) |
| `n` | Scored residues |
| `n_missing` | Residues not scored |
| `missing` | `null` or a tag: `no_uniprot`, `no_af`, `msa`, `esm`, `esm_hidden`, or `+` joins. **Never 0-filled.** |
| `residues` | `{ pos, p_gbdt }[]` — `p_gbdt` is the 0.3 blend. Empty if `missing` is set. |

If `missing` is set, show “score unavailable” / cache missing; do not plot a flat zero track or call it a predicted pocket.

## What the UI must not say

- Do not present fpocket/P2Rank as Landfall pockets.
- Do not claim pocket-center / coordinate prediction (0/32 on `l2-small-0.4`; not re-scored).
- Do not hide ESM homolog leakage or frozen-test use count 5.
- Do not treat the external 0.3869 AUPRC as the frozen-set number, or the reverse.
