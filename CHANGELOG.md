# Changelog

## 1.2.0 — 2026-12-30

- Any missense substitution in the 18 genes opens a page. Without a full record it shows what the gene bundle and score tables hold (L1, L2, AlphaMissense, ClinVar, 3D); absent values stay —. The 26 full records are unchanged.
- Gene pages take a site or substitution; a site alone lists its 19 options. A wrong wild-type letter or out-of-range site is explained, not corrected.
- `#/lab` on the public site reads the same bundles in the browser. The local API is only needed for the 250-gene panel.
- ClinVar rows come from every `clinvar.sites` entry. The page previously read `lollipops`, which stops at 400 rows in 15 of the 18 genes.
- GBA: AlphaFold model AF-P04062-F1 added. Its ClinVar count shows — because no row matched the gene symbol; it used to show 0.
- Scores no longer count up from 0. The tour is six steps and starts only on request; the full tour is on the guide page.
- The 3D preview on the home, gene and compare pages, and the variant-page viewer, turn continuously; the viewer pauses while dragged and everything rests under a reduced-motion preference.
- Phone variant page scrolls as one page. No text under 12 px, and text contrast raised in both themes.
- Service worker cache is `landfall-v2`. Frozen `results/models/` unchanged.
- README and docs describe the current site. `docs/reproduce.md` lists what runs from a clone.

## 1.1.4 — 2026-12-18

- `#/lock`: one variant, five numberings (genome / cDNA / UniProt / AlphaFold / PDB auth vs label). `residue_hit` missing ⇒ AF/PDB stay —. KRAS MANE 188 vs UniProt 189 is a length split, not a missing score.
- `#/pair/:gene/:mut/:chembl`: five-case compound pairs. Experimental Δ first; y / split / predictor live on impacts. `pairs.method` is max pChEMBL, not the same document. EGFR T790M uses `l3_examples`, not the L858R bundle.
- `#/disagree`: 26-row missing matrix. GNN is present on 3 records only (legacy `l1-small-0.3`). No mixed-version GBDT vs GNN scatter. Public nav unchanged.

## 1.1.3 — 2026-12-18

- Variant overview juxtaposes five recorded fields at the site (L1 GBDT, L1 GNN, AlphaMissense, experimental pocket, ChEMBL ≥10×). Missing stays —. `neighbors_10A` draws on the existing 3D viewer. Public nav is unchanged.

## 1.1.2 — 2026-12-18

- Public nav is the atlas again (guide / models / research / compare / data / about). Lab, Course, audit, graph, and drug stay at their hash routes and on About. Tag **v1.1.1** is unchanged for paper screenshots.

## 1.1.1 — 2026-12-18

- `#/graph`: EGFR intersect stays 0; a gate matrix shows pass / fail / missing per row (T790M L3 `n_pos=37` is present; AM missing stays —).
- `#/lab`: set-level honesty report and row expand (layer identity, reason, SourceChip). Off-catalog rows have no atlas link.
- `#/course`: field-matching questions; record links jump with `?sec=`; reveals use SourceChip.
- `#/audit`: failure ScoreStrips first, from live catalog fields and frozen `results/`; curves link to Models.
- `#/drug/:id`: WT/mutant pChEMBL, Δ, ≥10×, origin, split — same columns as the compounds tab.
- Gene overview: SourceChip on structure, domains, ClinVar, and L1/L2 tables.
- Package / CLI version **1.1.1**. Atlas 26 records and frozen `results/models/` unchanged.

## 1.1.0 — 2026-12-18

- `landfall.annotation.v1` on `annotate` / `POST /v1/annotate`: `input_id`, `status` (`ok` / `partial` / `unsupported` / `ambiguous` / `missing`), `reason`, AlphaMissense, release. One bad row does not fail the batch.
- `GET /v1/meta`. Example list: `docs/batch-example.csv`.
- Product page `#/lab`: paste / CSV / VCF / load 26 demo queries, table, CSV/JSON export. Local API is opt-in; catalog hits only drill to `#/v/…`.
- Course Mode `#/course`: six real demo cases, predict-then-reveal, instructor `?role=instructor`, progress in this browser.
- `--scope panel` / Lab panel toggle: 250-gene L1/L2 from local `results/panel_scores` (`l1-evo-0.1`, `l2-evo-0.3`). Pages does not ship those files. No atlas page, AM, or ClinVar on panel-only rows.
- VCF: missense via CSQ/ANN or genomic SNV; indels stay as `unsupported`, never dropped. Example: `docs/vcf-example.vcf`. Support matrix: `docs/panel-support-matrix.md`.
- `#/audit`: frozen `results/` only (L1 per-gene, calibration, CIs, 1-star external, L2 external 30, recorded failures). Domain / substitution / conservation strata are **not** in `results/` and are not invented. Not a new evaluation.
- `#/graph`: 26-record evidence filters. EGFR intersect is **0**. DASATINIB reverse lookup is ABL1 T315I. CLI `landfall graph`. URL `?gene=` / `?drug=`.
- `#/drug/:id`: compound reverse lookup from `l3_examples`. Gene pages show structure / domain / ClinVar / score-table counts.
- VCF multi-allelic split; splice/nonsense/indel stay `unsupported`. MAF: `docs/maf-example.maf`. Duplicate queries keep `duplicate_of`.
- `landfall release` writes `results/lab_release.json` (index only; no panel score copies).
- Disclaimer strip on search / variant / gene pages (those pages have no footer).
- Package / CLI version **1.1.0**.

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
