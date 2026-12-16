# Landfall architecture

Research and teaching only. Not for clinical decisions. Product is the static site in `app/`. `web/` and `site/` are frozen legacy trees — do not extend them.

```
app/                 Public site (Vite + React). This is the product.
  public/demo-data   Served JSON (published from repo-root demo-data/)
  public/reference   Exact copies of results/ and docs/ that numbers link to
src/landfall         Lookup / annotate / FastAPI (read-only JSON, no live models)
api/                 Thin re-export: `from landfall.service import app`
pipeline/            Offline downloads, slices, training, gates (not the site)
results/             Frozen evaluation ledger. Official models/l1 and models/l2
                     metrics.json must not be overwritten.
demo-data/           Pipeline write target; `npm run data` copies it into app/
docs/                Model cards and this file
web/  site/          Legacy. Not this product.
```

## Start

| Command | What |
|---|---|
| `.\dev.ps1` or `cd app; npm run dev` | Site at the Vite URL |
| `python -m landfall serve` | Same: `npm run dev` inside `app/` |
| `python -m landfall serve-api` | FastAPI on `127.0.0.1:8000` |
| `python -m landfall build` | `app/dist` static pack |
| `python -m landfall export --query "BRAF V600E"` | Batch table (same as annotate) |
| `docker compose up --build` | nginx `:8080` + API `:8000` |
| `python -m landfall lookup "BRAF V600E"` | JSON lookup over demo-data |
| `python -m pytest -q` | Python tests |
| `cd app; npm test` | Honesty script + vitest |
| `cd app; npm run build` | Static `app/dist/` |

Optional live API: set `VITE_LANDFALL_API` or run `serve-api`. The static pack works without it.

Environment: `LANDFALL_DEMO_DATA` overrides the demo JSON directory. `VITE_LANDFALL_API` points the site at a lookup server.

## Honesty

- 18 genes, 26 precomputed queries. The browser does not annotate new variants.
- Missing values stay missing (`null` / `—`). Never fill with 0.
- L1 and AlphaMissense are separate fields. They are never summed.
- L2 ranks residues. It does not predict pocket coordinates (`not_a_pocket_location`).
- GBA is in the gene list and has scores, but no demo query.
- EGFR T790M AlphaMissense is missing (`null`), not 0.
- Official `results/models/l1/metrics.json` (`l1-small-0.3`) and `results/models/l2/metrics.json` (`l2-small-0.4`) are write-once.

## Site map

| Hash | Role |
|---|---|
| `#/` `#/search` | Atlas: gene-grouped catalog |
| `#/v/GENE/MUT` | Instrument: 3D + one report panel at a time (`?sec=` `?t=` `?tour=`) |
| `#/gene/SYMBOL` | Atlas gene page (GBA is an honest empty) |
| `#/compare` | Dual traces |
| `#/models` `#/research` `#/data` `#/about` `#/guide` `#/api` `#/desk` | Lab: failure-first numbers, lookup API, local pins |
| `#/?play=1` | Autoplay the 3-minute gold path |

Hash routing is custom (`app/src/lib/url.ts`). In-page report panels use `?sec=pockets`, never `#sec-pockets` (that would clobber the route).
