# Data release

Research and teaching only. Missing stays missing.

## Atlas (Pages)

Shipped with the static site:

- `demo-data/` — 18 gene bundles, 26 queries, catalog, scores, `graph.json`
- `app/public/demo-data/lookup.json` — reference sequence and score coverage per gene, so any missense substitution can be checked and opened
- `app/public/data/meta.json` — models/research numbers copied from `results/`
- `app/public/reference/results/` — selected frozen JSON for source chips and `#/audit`

Not shipped: `results/panel_scores/` (gitignored). Public Pages cannot score the 250-gene panel.

## Lab local release `2026.12`

| Layer | What | Where |
|---|---|---|
| Demo missense | 26 full records, bundles, AM, ClinVar, 3D; other substitutions read the same bundles | `demo-data/` |
| Panel L1 | `l1-evo-0.1`, 227/250 covered | `results/panel_scores/l1_*.json` |
| Panel L2 | `l2-evo-0.3`, 105/260 covered | `results/panel_scores/l2_*.json` |
| Panel list | 250 genes, 240 UniProt | `results/gene_panel_250.json` |
| Support matrix | file vs summary status | `docs/panel-support-matrix.md` |
| Lab release index | coverage + per-gene file paths, no score copies | `results/lab_release.json` |

Panel-only rows have **no** gene bundle, AM, ClinVar, pockets, or `#/v/…` page. Do not mix `results/backup_panel_l1_small/` (`l1-small-0.3`) with product evo scores.

Schema: `landfall.annotation.v1` (`docs/lab-api.md`). Evidence graph: `landfall.graph.v1` (`demo-data/graph.json`).

## Rebuild graph view

```powershell
python -m landfall graph --write
```

Writes `demo-data/graph.json` and `app/public/demo-data/graph.json` from catalog, gene pockets, L1 cells, and `index.json` `l3_examples`.

## Local panel index

```powershell
python -m landfall release --out results\lab_release.json --sample 50
```

Does **not** copy `panel_scores` into Pages. `--sample 50` writes `results/panel-batch-sample.csv` from real L1 cells when those files exist. Example MAF: `docs/maf-example.maf`.
