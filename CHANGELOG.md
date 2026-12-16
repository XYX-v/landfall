# Changelog

## 1.0.1 — 2026-12-16

- Public URLs, QR, curl examples (`docs/annotate-example.json`), and OpenAPI dump.
- CI installs numpy / scikit-learn / CPU torch so pytest can import the training modules.

## 1.0.0 — 2026-12-16

Public course release of the Landfall mutation landing atlas.

- Static site in `app/` (Vite + React + TypeScript, hash routing, PWA).
- 18 demo genes, 26 precomputed queries. Browser does not annotate new variants.
- Product models: `l1-evo-0.1`, `l2-evo-0.3`, volume rule `l3-small-0.1`.
- REST lookup API (`landfall serve-api`) over the same demo JSON.
- CLI: `lookup`, `annotate`, `genes`, `serve`, `serve-api`, `build`, `export`.
- Session export: HTML / JSON / CSV / `reproduce.sh`.
- Docker Compose: static site + optional API.
- GitHub Actions: tests and GitHub Pages. Public site: https://xyx-v.github.io/landfall/
- Public source: https://github.com/XYX-v/landfall — tag `v1.0.0`.
