# Changelog

## 1.0.0 — 2026-12-16

Public course release of the Landfall mutation landing atlas.

- Static site in `app/` (Vite + React + TypeScript, hash routing, PWA).
- 18 demo genes, 26 precomputed queries. Browser does not annotate new variants.
- Product models: `l1-evo-0.1`, `l2-evo-0.3`, volume rule `l3-small-0.1`.
- REST lookup API (`landfall serve-api`) over the same demo JSON.
- CLI: `lookup`, `annotate`, `genes`, `serve`, `serve-api`, `build`, `export`.
- Session export: HTML / JSON / CSV / `reproduce.sh`.
- Docker Compose: static site + optional API.
- GitHub Actions: tests and GitHub Pages workflow (enable Pages after the public repo exists).
