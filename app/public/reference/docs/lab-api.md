# Landfall Lab API / CLI

Research and teaching only. Not for clinical decisions. Missing scores stay missing and are never filled with 0.

The public Pages site annotates missense substitutions in the 18 demo genes in the browser, from the gene files it ships. The local API (`python -m landfall serve-api`) after an explicit **Connect local API** click. The site never probes `127.0.0.1:8000` on a public host until that opt-in.

## Schema

`POST /v1/annotate` and `python -m landfall annotate` return `landfall.annotation.v1`.

Top-level:

- `schema`: `landfall.annotation.v1`
- `release`: `2026.12` (override with `--release`)
- `disclaimer`
- `n`, `rows`

Each row keeps the older flat columns (`query`, `gene`, `l1_p`, `l2_p`, …) and adds:

- `input_id`, `status`, `reason`, `lookup_status`
- `mutation`, `transcript`, `catalog_hit`, `detail_href`
- `am_p`, `l3_available`, `*_reason`
- `scores.l1|am|l2|l3` with `value`, `available`, and `reason` when missing

`status`:

| status | meaning |
|---|---|
| `ok` | Curated demo record; L1, AlphaMissense and L2 all present |
| `partial` | Some layers missing, or scored from tables but not in the 26-record atlas |
| `unsupported` | Unrecognized query, or gene/kind outside the demo set |
| `ambiguous` | Several demo records match |
| `missing` | Score file missing |

`detail_href` (`#/v/GENE/MUT`) is set only for catalog hits. `BRAF V600K` can receive L1/L2 (and saturation AM) from the local API; it has no atlas page, so there is no drill-down and no invented ClinVar/3D.

## CLI

```powershell
python -m landfall annotate docs\batch-example.csv --format csv --out lab-demo.csv
```

CSV may use `input_id,query` or `gene,ref,pos,alt`. One failing row does not fail the batch.

## HTTP

```powershell
python -m landfall serve-api
curl.exe -s http://127.0.0.1:8000/v1/meta
curl.exe -s -X POST http://127.0.0.1:8000/v1/annotate -H "Content-Type: application/json" --data-binary "@docs/annotate-example.json"
```

Body may be `{ "queries": ["BRAF V600E"] }` or `{ "rows": [{ "id": "r1", "query": "BRAF V600E" }] }`.

`GET /v1/query` is unchanged (lookup payload, not the annotation table).

## Product UI

`#/lab` pastes or uploads the same lists. Without the local API it annotates the 26 full records and any other missense substitution in the 18 genes from static `demo-data/`. Connecting the API sends the list to `/v1/annotate`.
