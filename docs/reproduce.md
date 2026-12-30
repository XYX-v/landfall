# What runs from a clone

Research and teaching only. Not for clinical decisions.

## Works from a clone alone

The repository already contains the frozen results, the demo data and the 3D files the site reads. Nothing below downloads data.

```powershell
git clone https://github.com/XYX-v/landfall.git
cd landfall

# Python package, lookup and batch annotation on the 18 genes
pip install -e ".[api,dev]"

# Python tests also need PyTorch; lookup and annotation do not
pip install torch
python -m pytest -q
python -m landfall lookup "BRAF V600E"
python -m landfall annotate docs\batch-example.csv --format csv --out lab-demo.csv
python -m landfall serve-api

# Site
cd app
npm ci
npm test
npm run build
npm run dev
```

`npm run data` recopies `demo-data/` into the site and rebuilds `lookup.json`. `npm run font` rebuilds the Chinese font subset and needs Python with `fonttools` and `brotli`.

## Not in the repository

| Files | Why | Needed for |
|---|---|---|
| `data/raw/` | Original downloads: database exports, AlphaFold and PDB mmCIF files. Several GB, and each file keeps its own licence. | Rerunning `pipeline/` from the raw sources, and `npm run structures` |
| `results/panel_scores/` | Per-gene L1/L2 tables for the 250-gene panel | `--scope panel` in the CLI and API, and the panel toggle on `#/lab` |

Without `results/panel_scores/`, panel queries report missing scores; they are not filled in. Coverage of those files is listed in `docs/panel-support-matrix.md`.

## Rebuilding from raw sources

`DATA_MANIFEST.json` records every source URL, retrieval time and checksum status. The download and processing steps are the scripts in `pipeline/`; `docs/data-dictionary.md` describes the files they write, and `docs/evaluation.md` lists the result files behind each reported number. Model training is not needed to check the reported metrics: the frozen test outputs are under `results/`.
