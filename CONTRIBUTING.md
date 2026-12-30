# Contributing to Landfall

Research and teaching only. Not for clinical decisions.

## Honesty

- Do not invent numbers, URLs, or clinical claims.
- Missing values stay missing. Never fill with `0`.
- Do not overwrite `results/models/{l1,l2,l3}/metrics.json`.
- L1 and AlphaMissense stay separate fields. L2 does not predict pocket coordinates.
- EGFR T790M AlphaMissense stays `null`.

## Product

The public site is `app/`. Do not extend `web/` or `site/`. Do not copy UI from PanLoom.

## Checks before a pull request

```powershell
pip install -e ".[api,dev]"
pip install torch
python -m pytest -q
cd app; npm test
cd app; npm run build
python -m landfall lookup "BRAF V600E"
```

On Unix the same commands work without PowerShell syntax.

## Style

- Windows + PowerShell is a first-class environment; do not require `&&` or bash heredocs in docs.
- Frontend: TypeScript, hash routing, no runtime Google Fonts.
- Python 3.11+, package code under `src/landfall/`.
