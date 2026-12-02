# W1 performance (measured, not invented)

**When:** 2026-12-03  
**Where:** Windows, Chrome via Cursor browser CDP, `vite preview` of `web` production build at `http://127.0.0.1:4173/`  
**What is not in this file:** Lighthouse, axe, cold Mol* first WebGL frame, median of N runs.

## First screen (home)

| Run | first-paint | first-contentful-paint | navigation loadEventEnd | notes |
|---|---:|---:|---:|---|
| Hash navigation to `page=home&theme=light` (HTTP cache warm) | 60 ms | 60 ms | 34 ms | `performance.getEntriesByType('paint')` after hash change, **not** a full document reload |

HUD first paint on this machine is **under 3 s**. This row is hash-nav, so it understates a true cold load. Full reload + Mol* first frame: **未测** (jsDelivr `pdbe-molstar@3.3.2` deferred). Headless Edge `--screenshot` had **no WebGL**; 3D frames in `w1/` are from Cursor Chrome.

## Isoform switch

Click of `ENST00000496384` on BRAF V600E explore (dark 1920). Timed with `performance.now()` from click until `[data-testid=view-track]` text contained that ENST (rAF poll).

| Metric | Value |
|---|---|
| Click → track caption includes `ENST00000496384` | **320.5 ms** |
| Track after switch | `这里看什么：外显子与密码子落点。转录本轨道ENST00000496384 · 19 exons` |

Slightly **over** the 300 ms HUD budget with this polling method (includes rAF wait). Mol* residue `select` fly is plugin-internal and **未单独计时**. Reduced-motion was off.

## Method notes

- One-shot, not a median.
- jsdom Vitest does not measure wall time.
- No new runtime dependencies in W1.
