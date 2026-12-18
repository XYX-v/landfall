# Publish

Public repository: https://github.com/XYX-v/landfall  
Public site: https://xyx-v.github.io/landfall/

Do not invent another URL. If Pages is down, leave the README site line as this one and fix the Actions run.

## GitHub Pages

Workflow: `.github/workflows/pages.yml` (GitHub Actions → `app/dist`).

```powershell
gh api --method POST /repos/XYX-v/landfall/pages -f build_type=workflow
gh workflow run pages.yml
```

Settings → Pages → Source must be **GitHub Actions**. Hash routes work with Vite `base: "./"`.

## Release tag

Frozen snapshot (atlas + five-way + 10 Å neighbors): **v1.1.3** / `freeze-2026-12-18-v1.1.3`. Earlier freeze: `v1.0.2` / `freeze-2026-12-18`. Lab/Course/audit/graph in the header: tag **v1.1.1**.

```powershell
git tag v1.1.3
git tag freeze-2026-12-18-v1.1.3
git push origin v1.1.3 freeze-2026-12-18-v1.1.3
gh release create v1.1.3 --title "Landfall 1.1.3" --notes "Variant-page five-way juxtaposition and 10 Å neighbors. Missing stays —. Public nav unchanged. Research and teaching only. Atlas 26 records unchanged."
```

## Course email

- To: huanhu@fzu.edu.cn
- Subject: `学号_姓名_课程名称` (fill your own)
- Body: repository + Pages. Do not attach the code archive.
- Attach: the paper (when it exists).
- Confirm on QQ.

Template (`docs/email-draft.txt`): fill 学号 / 姓名 / 课程名称, then send.

## Local productization

```powershell
pip install -e ".[api]"
python -m landfall lookup "BRAF V600E"
python -m landfall serve-api
cd app; npm run build
docker compose up --build
```

If Docker Hub times out, pull `python:3.12-slim`, `node:20-alpine`, and `nginx:alpine` from a local mirror, `docker tag` them to those names, then rerun compose. Do not commit a mirror into the Dockerfiles.
