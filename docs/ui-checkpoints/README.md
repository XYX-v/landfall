# UI checkpoints (M0–M2)

Screenshots from Chrome (Cursor browser MCP) against `vite preview` at `http://127.0.0.1:4173/` on 2026-12-03. Dark/light × 1366×768 and 1920×1080.

## M0 — design skeleton

Token sheet (dark default, copper accent, colorblind pathogenicity palette), IBM Plex self-hosted under `web/public/fonts/` (OFL 1.1, see `NOTICE.md` there), motion tokens + Settings 「减少动效」, geometric skeleton on demo load.

| File | Scene |
|---|---|
| `m0/m0-empty-dark-1920.png` | Empty theater, dark, 1920×1080 |
| `m0/m0-empty-light-1920.png` | Empty theater, light, 1920×1080 |
| `m0/m0-empty-dark-1366.png` | Empty theater, dark, 1366×768 |
| `m0/m0-empty-light-1366.png` | Empty theater, light, 1366×768 |

Older files `m0-empty-workspace-*.png` in this folder predate the theater and are not this drop.

## M1 — theater layout

3D stage fills the center; coords / track / protein ruler / chem tray / evidence / outline / drawer stay mounted. Structure / chemistry / models are CSS zoom depths (investigation testids remain in the DOM).

| File | Scene |
|---|---|
| `m1/m1-theater-dark-1920.png` | BRAF V600E theater, dark, 1920×1080 |
| `m1/m1-theater-light-1920.png` | same, light |
| `m1/m1-theater-dark-1366.png` | same, dark, 1366×768 |
| `m1/m1-theater-light-1366.png` | same, light |

## M2 — linkage and first run

Classic landings BRAF V600E / EGFR T790M / ABL1 T315I; URL `q/iso/ev/drawer/pins`; 4-step onboarding (`landfall.onboarded`); command palette pin / isoform / pocket / demo. Needle + coord crossfade + Mol* `select({focus})`.

| File | Scene |
|---|---|
| `m2/m2-v600e-dark-1920.png` | V600E locked coords + Mol* + isoforms, dark 1920 |
| `m2/m2-v600e-light-1920.png` | same, light |
| `m2/m2-v600e-dark-1366.png` | same, dark 1366 |
| `m2/m2-v600e-light-1366.png` | same, light |

Performance numbers: `perf-m2.md`.
