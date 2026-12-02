# M2 performance (measured, not invented)

**When:** 2026-12-03  
**Where:** Windows, Chrome via Cursor browser CDP, `vite preview` of `web` production build at `http://127.0.0.1:4173/`  
**What is not in this file:** Lighthouse, axe, Mol* first-frame on a cache-disabled cold start.

## First screen (HUD)

| Run | first-paint | first-contentful-paint | navigation loadEventEnd | notes |
|---|---:|---:|---:|---|
| Warm reload of empty theater | 532 ms | 532 ms | 280 ms | Paint entries after a hash/theme navigation; demo JSON already on disk |
| Cold `location.replace` with `?cold=` (HTTP cache still warm) | 104 ms | 104 ms | 54 ms | `localStorage` workspace key cleared; assets served locally |

HUD first paint is **under 3 s** on this machine. Mol* (`pdbe-molstar@3.3.2` from jsDelivr) is deferred; canvas showed up after pinning BRAF V600E but **that first WebGL frame was not timed**. Treat Mol* TTF as **未测**.

## Isoform switch

Click of `ENST00000496384` on BRAF V600E (non-pressed chip → `aria-pressed`, track caption updates).

| Metric | Value |
|---|---|
| `performance.now()` around click + two `requestAnimationFrame`s | **14.4 ms** |
| Track after switch | `转录本轨道 ENST00000496384 · 19 exons` |

Under the 300 ms budget for HUD/track/protein/evidence commit. Mol* residue `select` fly is plugin-internal and **未单独计时**.

## Method notes

- Reduced-motion off during the isoform click.
- Numbers are one-shot, not a median of N.
- jsdom Vitest does not measure these; see comment in `linkage.test.tsx` (isoform row still asserts DOM, not wall time).
