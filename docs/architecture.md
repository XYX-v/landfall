# Landfall architecture (M0)

Single-page workspace. Data pipeline, mapping, and models are not wired yet.

```
web/          React + Vite workspace (this milestone)
src/landfall  Python CLI stub
pipeline/     downloads and builds (later)
core/         consequence / SIFTS / superposition (later)
api/          optional FastAPI (later)
results/      numbers cited by the paper (later)
```

Layout state lives in `web/src/store/workspace.ts` and is mirrored to the URL hash so a session can be restored without inventing variant data.
