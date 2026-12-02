# Landfall UI concepts v2

High-fidelity static prototypes after user feedback that v1 A/B/C felt conceptual and rough. Methods come from verified GitHub skills and live 1440×900 captures of real sites. Open `P1/index.html` or `P2/index.html` in a browser (no build).

Product (only input used): research/teaching static site. Enter a mutation (BRAF V600E). Show transcript/protein locus, 3D site, pocket/ligands, compound assays, population/clinical-database evidence, and in-house L1/L2/L3 with honest evaluation. Audience: undergrad instructors and peers. GitHub Pages, zh/en, light/dark. Non-clinical.

Do not copy materials from the reference sites. Variant-level numbers that are not in the repo stay as `—`. Frozen test metrics on the model panel are from `docs/evaluation.md` / README.

## Skills (stars via `gh repo view`, 2026-12-03)

| Name | Stars | License | URL |
|------|------:|---------|-----|
| anthropics/skills `frontend-design` | 203575 | Apache-2.0 | https://github.com/anthropics/skills |
| nextlevelbuilder/ui-ux-pro-max-skill | 157480 | MIT | https://github.com/nextlevelbuilder/ui-ux-pro-max-skill |
| VoltAgent/awesome-design-md | 131117 | MIT | https://github.com/VoltAgent/awesome-design-md |
| shadcn-ui/ui | 129783 | MIT | https://github.com/shadcn-ui/ui |
| pbakaus/impeccable | 120835 | Apache-2.0 | https://github.com/pbakaus/impeccable |

Executable checklist: `analysis.md`.

## Reference sites

14 URLs captured at 1440×900 into `refs/`. **Mutation Mapper blocked** (Cloudflare 403). Apple.com first screen that day was a memorial photography page; MacBook Pro is the product-page capture.

## Prototypes

| | P1 | P2 |
|--|----|----|
| Open | `P1/index.html`, `P1/report.html` | `P2/index.html`, `P2/report.html` |
| Fonts | IBM Plex Serif/Sans/Mono, OFL | Inter + IBM Plex Mono, OFL |
| Default | Light paper, teal accent | Dark instrument, one blue accent |
| Signature | Isoform ruler pin follows the mutation | Command palette (Ctrl/⌘K) |
| Layout | Search-first science product (AlphaFold/Stripe craft) | App shell + command (Linear/Raycast craft) |

Both: zh/en, light/dark, `prefers-reduced-motion`, examples BRAF V600E / EGFR T790M / ABL1 T315I, report sections 位置 / 结构 / 口袋与配体 / 化合物活性 / 人群与证据 / 模型与诚实评估.

Final frames: `P1/home-light.png`, `P1/home-dark.png`, `P1/report-light.png`, `P1/report-dark.png` (same names under `P2/`).

## Review loop (browser, 1440×900, light/dark)

Checklist each round: grid, type scale, whitespace rhythm, contrast, icon/stroke consistency, restrained motion, template/rough/crowded/hollow.

### Round 1 (`r1/`)

Before: `r1/P1-home-light.png` etc.

Issues: first screen too crowded (how-to + bars in the hero viewport); how-to column orphan wrap; report used four equal cards (template kit); protein track unlabeled and hollow; P2 structure was empty ellipses; “report” suffix and middots; Mutation Mapper N/A.

Fixes: hero `min-height: 100dvh − nav`; three how-to columns; report facts as one 4-cell strip; kinase label on the track; N/C ends; ribbon schematic; P2 selected row + ↵; drop middots.

### Round 2 (`r2/`)

Before: `r2/P1-home-light.png` vs after in `r3/`.

Issues: map card still tall/empty; P1 and P2 structure drawings were the same sine wave; P2 light command shadow felt SaaS; selected hit too quiet.

Fixes: tighter map padding; P2 lobes as geometric rects + cleft (not P1 ribbon); dashed pocket on P1; command shadow reduced; accent inset on selected hit.

### Round 3 (`r3/` → copied to `P*/`)

Remaining: kinase label on P2 track too faint on grey fill. Raised to full ink. Copied frames to each prototype folder. Residual: no real 3D/Mol*; Latin-only self-host (CJK is system UI).

## Recommendation

**Ship P1.** Instructors and classmates get a paper-like first screen: type the mutation, see the pin, open the report. Closer to AlphaFold DB / gnomAD job-to-be-done, easier to print and to implement as static Pages. P2 is the stronger “product” object (command palette, dark shell) and can follow as an optional theme, not the default teaching surface.

## Cost and risk

- **Cost:** P1 is CSS + one pin animation + i18n object. P2 adds a palette overlay and keyboard routing. Neither needs a bundler. Fonts are small woff2 subsets.
- **Risk:** CJK metrics differ from Plex/Inter; command palette needs focus trap before production; honest `—` will look empty until data is wired; do not treat L1/L2/L3 test AUROC/AUPRC as per-variant scores.
- **Out of scope here:** `web/`, `site/`, `results/`, `pipeline/`, PanLoom, git commit.
