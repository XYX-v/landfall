# Landfall — public site

A from-scratch static website for the Landfall mutation-investigation project.
Research/teaching only. **Not for clinical decisions.**

This directory is independent of the old `web/` workbench and of `site/`.
No old UI file is imported, read at runtime, or copied.

## What users can do

The site is task-oriented, not a dashboard:

- `#/guide` — four concrete tasks, the six-block reading order, and five
  discussion prompts for the course.
- `#/v/BRAF/V600E` — investigate one variant; a “how to read this variant”
  summary and a six-item investigation checklist sit above the long report.
- `#/v/BRAF/V600E?tour=1` — the seven-step, ~5-minute course route. It scrolls
  each section and explains what to look at; close it any time.
- `#/compare?left=BRAF:V600E&right=EGFR:T790M` — compare two variants field by
  field.
- `#/gene/BRAF` — browse every demo variant in one gene, plus its MANE
  transcript, structure availability and L2 coverage. GBA has no demo variant
  and says so instead of hiding the gene.
- `#/models`, `#/research`, `#/data` — product numbers, failed gates, frozen-test
  ledger, external validation, provenance and licences.
- `#/lab` — paste or upload CSV / VCF; connect the local API to annotate beyond
  the 26 static rows. The 250-gene panel stays on this machine.
- `#/course` — six real demo cases. Instructor notes: `#/course?role=instructor`.

New variants cannot be annotated live on Pages: the static build contains 26 precomputed
records across 18 genes. Search explains this, lists same-gene demo records, and
links to the gene page instead of returning a dead end.

## Run

```powershell
cd E:\生物信息学\landfall\app
npm install --ignore-scripts   # esbuild's postinstall is not needed for the build to run here
npm run dev
```

Requires Node 20+ (developed on Node 24).

## Build (static)

```powershell
npm run build      # dist/
npm run preview
```

`dist/` is a fully static site: HashRouter, no server rewrites, no runtime CDN,
no Google Fonts. Deploy the folder to GitHub Pages / Gitee Pages / any static
host.

The default Vite base is relative (`./`), so `dist/` also works from a project
sub-path such as `https://name.github.io/landfall/` without a rebuild. Override
only if you need an absolute base:

```powershell
$env:BASE_PATH="/landfall/"
npm run build
```

`BASE_PATH` is read by `vite.config.ts`. The service worker, icons, manifest
and every `public/` fetch follow the same base.

## Data pipeline

The site never invents a number. `scripts/prepare-data.mjs`:

1. copies the read-only demo bundles from `../demo-data/` (fallback: `../web/public/demo-data/`)
2. copies the exact `results/` and `docs/` files that each number links to,
   into `public/reference/`
3. copies the self-hosted IBM Plex fonts
4. derives `public/data/meta.json` from `results/*.json`

The 3D payloads are derived separately by `scripts/build-structures.mjs`:
AlphaFold CIF (CA trace, B-factor = pLDDT) and the experimental CIF
(CA trace + HETATM ligand groups named in `structure.experimental.pockets`).
Output: `public/structures/<SYMBOL>.json`. No coordinates, pLDDT values or
pocket memberships are edited.

```powershell
npm run data        # demo bundles + reference files + meta.json
npm run structures  # public/structures/*.json
python scripts/build-font.py   # subset the Chinese webfont to used glyphs
```

`scripts/prepare-data.mjs` overwrites the subset font with the full one, so run
`npm run font` afterwards (it is already done in the committed `public/`).
Subsetting the 29k-glyph SC font can take several minutes.

`preview/` contains the 1366 / 1920 / 390 screenshots used for the final review.

## Structure of the site

```
src/
  lib/          routing, i18n, data hooks, search, export, theme store
  atlas/        gene groups and catalog HUD
  instrument/   variant session, 3D strip, report panels
  lab/          Models, Research, Data, About, Guide
  components/   chrome, palette, source drawer, charts, protein tracks,
                canvas 3D viewer, AlphaMissense saturation, page sections
  pages/        Search, Variant, Compare, Gene
  styles/       tokens, chrome, desks
public/
  demo-data/    copied read-only bundles
  structures/   derived 3D payloads
  data/meta.json
  reference/    results/ and docs/ files linked from the UI
  fonts/        IBM Plex (SIL OFL 1.1), subset SC
  manifest.webmanifest, sw.js, icons/
```

## Scientific presentation rules used here

- L1, L2 and L3 are separate rows; L1 and AlphaMissense are never summed.
- L2 ranks residues; it does **not** predict pocket coordinates. Pocket-centre
  hit is shown as 0/32 from `l2-small-0.4`.
- fpocket / P2Rank are labelled external baselines, never Landfall features.
- Missing values are shown as 未写入 / missing, never as 0. Transcript switches
  invalidate UniProt-based L1/L2/AlphaMissense readings instead of silently
  reusing them.
- Frozen-test use counts (L1 3, L2 5, L3 1) are displayed.
- Every block links the file it came from; the raw file opens from
  `public/reference/`.

## PWA

- `manifest.webmanifest` + 192/512/maskable icons.
- Hand-written `sw.js`: precaches the shell, cache-first for hashed assets,
  stale-while-revalidate for demo JSON / structure payloads, navigation
  fallback to `index.html`.
- Registered only in production builds.

## Licences

Code MIT (repository `LICENSE`). ChEMBL-derived tables CC BY-SA 3.0.
AlphaFold / AlphaMissense CC BY 4.0. gnomAD CC0. IBM Plex SIL OFL 1.1.
See `public/reference/NOTICE.md` and `DATA_MANIFEST.json`.
