# Using Landfall

Research and teaching only. Not for clinical decisions.

The product is the static site in `app/`. Hash routes never hit the server, so GitHub/Gitee Pages work without rewrites.

## Start

```powershell
.\dev.ps1
```

Or `cd app; npm install; npm run dev`. Open the URL Vite prints. Default theme is dark.

Three-minute walkthrough (read aloud while recording): `docs/demo-script.md`. Public site: https://xyx-v.github.io/landfall/

Any missense substitution in the 18 genes opens, for example `#/v/TP53/R175G`. Without a full record the page shows the L1, L2, AlphaMissense and ClinVar values stored for that gene, plus 3D where a structure file exists; anything not stored is `—`.

Batch table: `#/lab`. Paste queries or upload CSV / VCF. The public site reads the same gene files in the browser, so other missense in the 18 genes is annotated without the local API. Connect the local API (`python -m landfall serve-api`) only for the 250-gene panel. Classroom cases: `#/course`. Frozen-file audit: `#/audit`. Evidence filters: `#/graph`. See `docs/lab-api.md`, `docs/course-guide.md`, `docs/prd-a-b.md`, and `docs/reproduce.md`.

## Five investigations

Each case is a real demo query. Expected numbers come from `demo-data/` and `results/`. Missing stays `—`.

### 1. BRAF V600E — activation segment, ligand in view

Open `#/v/BRAF/V600E`.

- Coordinates lock genome / cDNA / UniProt / structure on one rail.
- L1 **0.992**, AlphaMissense **0.993**, L2 **0.597**, pocket distance **8.48 Å**. The two pathogenicity scores are not added.
- ClinVar at this site is conflicting, 1★ — a score is not a review star.
- Experimental structure `1uwh` has ligand BAX. Cα trace is on-page; optional atoms load from the AlphaFold CIF URL already stored in `structures/BRAF.json`.

### 2. EGFR T790M — gatekeeper, honest missing AlphaMissense

Open `#/v/EGFR/T790M`.

- AlphaMissense is **`—`**, never `0`. L1 is still present.
- Pocket distance is not recorded for T790M (the experimental pocket distance was written for L858R). The page says so instead of borrowing a neighbour.
- Compare with L858R: `#/compare?left=EGFR:T790M&right=EGFR:L858R`.

### 3. ABL1 T315I — gatekeeper, L3 pairs, no experimental pocket

Open `#/v/ABL1/T315I`.

- No experimental pocket distance. L3 uses ChEMBL same-document WT/mutant pairs for a ≥10× potency drop, not a clinical resistance call.
- Superposition notes for the kinase domain live on the Data page (`results/superposition.json`).

### 4. KRAS G12C — classic oncogene, isoforms

Open `#/v/KRAS/G12C`.

- Switch transcripts in the picker. Consequence, protein position, GTEx isoform row and AlphaMissense update together.
- If a transcript is not coding at this site, stop reading structure and model scores for that isoform.

### 5. TP53 R175H — DNA-binding, saturation map

Open `#/v/TP53/R175H`.

- Protein track + AlphaMissense saturation: each cell is one substitution. Clicking a cell is a hypothetical mutation, not a new annotation.
- Several TP53 demo variants exist (R175H, R248Q, R273H) for same-gene compare.
- A substitution without its own ClinVar row, such as `#/v/TP53/R175G`, still lists the ClinVar rows at residue 175.

## Keyboard

| Key | Action |
|---|---|
| `/` | Focus search |
| `⌘/Ctrl+K` | Command palette |
| `Esc` | Close overlays |
| `←` `→` | Variant report tabs |

## Export

On a variant page: HTML report, JSON, CSV, `reproduce.sh`.
