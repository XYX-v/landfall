# Landfall

Look up one human variant: transcript, structure, pocket, compounds, and three model scores.

Research and teaching only. **Not for clinical decisions.**

[![CI](https://github.com/XYX-v/landfall/actions/workflows/ci.yml/badge.svg)](https://github.com/XYX-v/landfall/actions/workflows/ci.yml)
[![Pages](https://img.shields.io/badge/site-xyx--v.github.io%2Flandfall-5eead4)](https://xyx-v.github.io/landfall/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

- **Site:** https://xyx-v.github.io/landfall/
- **Source:** https://github.com/XYX-v/landfall
- **Release:** https://github.com/XYX-v/landfall/releases/tag/v1.2.0
- Demo set: **18 genes**. Any missense substitution in them opens a page. **26** substitutions have a full record (transcript lock, pockets, compounds); the others show the scores, ClinVar rows and 3D already stored for that gene. Missing stays missing — never filled with 0.
- Earlier snapshots stay available as tags, e.g. `v1.1.3`.
- v1.1 pages still resolve (`#/lab` `#/course` `#/audit` `#/graph` `#/drug`) but are not in the main nav. Header layout with those items: tag **v1.1.1**.

[![QR for the public site](docs/qr-pages.png)](https://xyx-v.github.io/landfall/)

## Open

Production Pages: [https://xyx-v.github.io/landfall/](https://xyx-v.github.io/landfall/)

Local:

```powershell
.\dev.ps1
```

Or `cd app; npm install; npm run dev`. `/` focuses search; `⌘K` opens the command palette.

Try `BRAF V600E`, `EGFR T790M`, `ABL1 T315I`, or a substitution without a full record such as `TP53 R175G`. On a gene page, type a site such as `R175` to list its 19 substitutions.

## Models

Numbers copied from `results/`, not rounded into a new claim.

| Layer | Job | Product | Frozen test | Limit |
|---|---|---|---|---|
| L1 | missense pathogenicity | `l1-evo-0.1` | AUROC **0.9517** / AUPRC **0.9726** | below AlphaMissense 0.961 / 0.979 |
| L2 | ligand-contact residues | `l2-evo-0.3` | AUPRC **0.4484** / AUROC **0.8448** | ranks residues, not pocket coordinates (centre hit **0/32** was measured on the earlier `l2-small-0.4`) |
| L3 | ≥10× potency drop | volume rule `l3-small-0.1` | AUPRC **0.342** | learned models lose on new targets; 40.7% label mix |

Sources: `results/l1_evo_test.json`, `results/l2_v5_test.json`, `results/models/l3/metrics.json`, `results/l2_pocket_summary.json`, `results/l3_v2_diagnosis.json`. Official `results/models/l1/` and `results/models/l2/` were not overwritten.

- L2 covers **105** of the evaluated genes; **155** are missing (never scored as 0).
- Consequence vs VEP **2000/2000**; SIFTS **996/1000**.

Every number on Models and Data opens its `results/` file.

## CLI / API / Docker

```powershell
pip install -e ".[api]"
python -m landfall --version
python -m landfall lookup "BRAF V600E"
python -m landfall annotate docs\batch-example.csv --format csv --out lab-demo.csv
python -m landfall annotate docs\vcf-example.vcf --scope demo
python -m landfall annotate docs\maf-example.maf
python -m landfall lookup "MSH2 M1A" --scope panel
python -m landfall release --out results\lab_release.json
python -m landfall serve-api
```

Then (PowerShell uses `curl.exe`, not the `curl` alias):

```powershell
curl.exe -s http://127.0.0.1:8000/health
curl.exe -s "http://127.0.0.1:8000/v1/query?q=BRAF%20V600E"
curl.exe -s -X POST http://127.0.0.1:8000/v1/annotate -H "Content-Type: application/json" --data-binary "@docs/annotate-example.json"
```

OpenAPI UI: `http://127.0.0.1:8000/docs`. Frozen spec: `app/public/reference/openapi.json`. On GitHub Pages, click **Connect local API** (session only) before the site will call `127.0.0.1:8000`. Details: `docs/lab-api.md`.

```powershell
cd app; npm run build
docker compose up --build
```

Then `http://localhost:8080/` (site) and `http://localhost:8000/docs` (API).

## Reproduce

A clone is enough to run the tests, the CLI on the 18 genes, and the site. Raw downloads and the 250-gene panel scores are not in the repository; `docs/reproduce.md` says what needs them.

## Tests

Some Python tests need PyTorch. Lookup, batch annotation and the site do not.

```powershell
pip install -e ".[api,dev]"
pip install torch
python -m pytest -q
cd app; npm test
cd app; npm run build
```

## Docs

| File | What |
|---|---|
| `docs/lab-api.md` | Batch annotate schema, CLI, `/v1/annotate` |
| `docs/course-guide.md` | Classroom cases and instructor links |
| `docs/reproduce.md` | What runs from a clone, and what needs files that are not in the repository |
| `docs/prd-a-b.md` | A+B product PRD |
| `docs/data-release.md` | What Pages ships vs local panel files |
| `docs/panel-support-matrix.md` | 250-gene L1/L2 file coverage |
| `docs/panel-batch-50.csv` | 50 real panel missense queries (`--scope panel`) |
| `docs/maf-example.maf` | MAF missense + unsupported rows |
| `docs/usage.md` | How to read a variant page |
| `docs/demo-script.md` | 3-minute recording voice-over |
| `docs/release.md` | Pages, tag, local setup |
| `docs/evaluation.md` | Metrics and honesty limits |
| `docs/architecture.md` | How the pipeline, data files and site fit together |

## Layout

| Path | What |
|---|---|
| `app/` | Public site |
| `src/landfall/` | Lookup / annotate Python |
| `demo-data/` | Pipeline JSON; copied into `app/public/demo-data/` |
| `results/` | Frozen evaluation JSON |
| `.github/` | CI and Pages |

`web/` and `site/` are old workbenches. See `docs/architecture.md`.

## Licence

Code MIT. ChEMBL-derived tables: CC BY-SA 3.0, see `NOTICE.md`. AlphaMissense: CC BY 4.0.
