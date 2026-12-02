# S1 performance

Measured 2026-12-03, Playwright Chromium, `site/dist` at `http://127.0.0.1:4174/` (warm `vite preview`). Viewport 1920×1080. Script: `site/scripts/perf.mjs`. One run, not averaged.

## Bundle

| Asset | Raw | gzip |
|---|---:|---:|
| `dist/assets/index-*.js` | 226.3 kB | 75.0 kB |
| `dist/assets/index-*.css` | 14.4 kB | 4.1 kB |
| Animation libraries | 0 | CSS / Web Animations only. No Motion, no GSAP. |

Mol* is loaded from jsDelivr CDN (`pdbe-molstar@3.3.2`), not in the Vite bundle.

## Runtime (Playwright)

| Probe | ms | Note |
|---|---:|---|
| Home `domContentLoaded` | 48 | HTML shell; demo JSON still in flight |
| Home `[data-testid=page-home]` | 221 | Route painted; not Mol* first frame |
| Navigation Timing `domContentLoadedEventEnd` | 44 | `transferSize` 1225 = index.html only |
| Chapter nav → `#ch-pocket` in view | 380 | Includes CSS `scroll-behavior: smooth` (~300 ms). Over the 300 ms HUD budget if counted as swap. |
| Isoform click → track `data-transcript` | 933 | Full report re-render + Hash search update. **Over 300 ms.** jsdom unit test of the same linkage does not include Mol* or layout. |

Mol* first pixel / Lighthouse / 60 fps: **未测**.

## Honest reading

- Home shell is fast. The expensive part is `loadDemo()` pulling every gene JSON (same cost as the old app). Home metrics only need `index.json`; eager gene load is leftover, not fixed in S1.
- Chapter change is a scroll, not a view unmount. Smooth scrolling is why 380 ms.
- Isoform switch at 933 ms is a real gap versus the 300 ms HUD cap. Do not claim it passes.
