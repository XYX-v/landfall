# Landfall Lab API / CLI

Research and teaching only. Not for clinical decisions. Missing scores stay missing and are never filled with 0.

The public Pages site annotates missense substitutions in the 18 demo genes in the browser, from the gene files it ships. The local API (`python -m landfall serve-api`) adds the 250-gene panel and the command-line schema. The site calls it only after an explicit **Connect local API** click and never probes `127.0.0.1:8000` on a public host before that.

## Schema

`POST /v1/annotate` and `python -m landfall annotate` return `landfall.annotation.v1`.

Top-level:

- `schema`: `landfall.annotation.v1`
- `release`: `2026.12` (override with `--release`)
- `disclaimer`
- `scope`: `demo` (18 genes) or `panel` (250-gene local `results/panel_scores`)
- `n`, `n_duplicates`, `duplicates`, `rows`

Each row keeps the older flat columns (`query`, `gene`, `l1_p`, `l2_p`, …) and adds:

- `input_id`, `status`, `reason`, `lookup_status`
- `mutation`, `transcript`, `consequence`, `catalog_hit`, `detail_href`
- `am_p`, `l3_available`, `*_reason`
- `scores.l1|am|l2|l3` with `value`, `available`, and `reason` when missing
- `evidence.gtex` is not filled on the row (`available: false` + reason). GTEx stays on the gene bundle.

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
python -m landfall annotate docs\vcf-example.vcf --out lab-vcf.json
python -m landfall annotate docs\maf-example.maf --out lab-maf.json
python -m landfall annotate --query "MSH2 M1A" --scope panel
python -m landfall release --out results\lab_release.json --sample 50
python -m landfall annotate docs\panel-batch-50.csv --scope panel --format csv --out lab-panel-50.csv
```

CSV may use `input_id,query` or `gene,ref,pos,alt`. VCF (`.vcf` or `#CHROM`) maps missense via CSQ/ANN or a genomic SNV; multi-allelic ALTs are split. Indel / splice / nonsense become `UNSUPPORTED …` and stay in the table. MAF (`.maf` or `Hugo_Symbol`) keeps non-missense rows the same way. Duplicate queries stay in the table (`duplicate_of`). One failing row does not fail the batch.

`--scope panel` reads `results/panel_scores/` on this machine. GitHub Pages does not ship those files. Panel rows have no atlas page, ClinVar, or AlphaMissense. Missing stays missing. Do not mix `results/backup_panel_l1_small/` (`l1-small-0.3`) with the product evo tables.

## HTTP

```powershell
python -m landfall serve-api
curl.exe -s http://127.0.0.1:8000/v1/meta
curl.exe -s -X POST http://127.0.0.1:8000/v1/annotate -H "Content-Type: application/json" --data-binary "@docs/annotate-example.json"
```

Body may be `{ "queries": ["BRAF V600E"] }` or `{ "rows": [{ "id": "r1", "query": "BRAF V600E" }], "scope": "demo" }`. `scope` is `demo` or `panel`.

`GET /v1/query?q=…&scope=panel` is the lookup payload, not the annotation table.

`GET /v1/graph?preset=egfr-intersect` filters the 26 demo evidence rows. Empty is a valid answer. CLI: `python -m landfall graph --preset egfr-intersect`. Compound reverse lookup: `--drug DASATINIB`.

## Product UI

`#/lab` pastes or uploads CSV / JSON / VCF. Without the local API it annotates the 26 full records and any other missense substitution in the 18 genes from static `demo-data/`; rows it cannot place say why. Connecting the API sends the list to `/v1/annotate`. The 250-gene panel toggle requires that connection.

`#/drug/DASATINIB` reverse-looks up `l3_examples`. `#/gene/EGFR` shows domain / structure / ClinVar / L1–L2 table counts and links to `#/graph?gene=EGFR`.

Coverage table: `docs/panel-support-matrix.md`. Local index: `results/lab_release.json` (CLI `landfall release`). Classroom walkthrough: `docs/course-guide.md`.
