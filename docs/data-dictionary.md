# Data dictionary (demo pack)

Fields the public site actually reads. Not a list of every pipeline column.

## `demo-data/index.json`

Gene list, query list, failed gates, adopted model versions. Counts on the atlas HUD come from here and from `coverage.json`.

## `demo-data/queries.json`

One object per omnibox record (`query`, `gene`, `status`, `parsed`, `consequences`, `coord_lock`, ClinVar/gnomAD-at-site). `status: "resolved"` is required before `#/v/GENE/MUT` can open a report.

## `demo-data/genes/<SYM>.json`

Bundle: UniProt features, transcripts, ClinVar, gnomAD, GTEx, AlphaMissense strip/saturation, ChEMBL activities/pairs/impacts, structure metadata (`public_cif` may point at a file that is **not** shipped; Cα traces are in `app/public/structures/`).

## `demo-data/scores/l1_<SYM>.json`

`cells[]` with `pos`, `wt`, `alt`, `p_gbdt`. Model version `l1-evo-0.1`. Missing cell → no score, not 0.

## `demo-data/scores/l2_<SYM>.json`

`residues[]` with `pos`, `p_gbdt`. `n_missing` / `missing` must display as gaps. Version `l2-evo-0.3`. Not a pocket coordinate.

## `app/public/structures/<SYM>.json`

Derived Cα traces (AF B-factor = pLDDT) plus experimental ligand atoms named in the pocket table. `af.source_url` is the AlphaFold mmCIF the atoms mode may fetch. No coordinates are edited after parse.

## `results/`

Frozen evaluation ledger. Linked from Models / Research / Data. Official `results/models/l1` and `l2` `metrics.json` are write-once.

## Null policy

`null`, absent keys, and `missing: true` render as `—` / 未写入. Filling 0 is a bug.
