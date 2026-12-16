# Publish (public GitHub / Gitee)

The course needs a **public** repository and a link that opens without login. Cursor-hosted copies are not public. This file is the checklist. Do not write a Pages URL into README until the live site exists.

## 1. Create the public repo

On GitHub or Gitee, create `landfall` (or `fzu-landfall`). Public. Do not upload `data/raw/`, `.venv/`, or `node_modules/` (already gitignored).

```powershell
cd E:\生物信息学\landfall
git status
# if this folder is not a git repo yet:
# git init -b main
# git add -A
# git commit -m "Landfall 1.0.0 course release"
git remote add origin https://github.com/<you>/landfall.git
git push -u origin main
```

Gitee: use the HTTPS remote the website prints.

## 2. GitHub Pages

1. Repo → Settings → Pages → Source: GitHub Actions.
2. The workflow `.github/workflows/pages.yml` builds `app/` and deploys `app/dist`.
3. After the first green run, the URL is `https://<user>.github.io/landfall/` (project Pages). Hash routes work with the relative Vite base.
4. Paste that URL at the top of `README.md` only after you have opened it in a private window and finished BRAF V600E.

## 3. Release tag

```powershell
git tag v1.0.0
git push origin v1.0.0
```

## 4. Email (course)

- To: huanhu@fzu.edu.cn
- Subject: `学号_姓名_课程名称`
- Body: repository URL + Pages URL. Do not attach the code archive.
- Attach: the paper (when it exists).
- Confirm on QQ.

## 5. Local productization still required on the machine

```powershell
pip install -e ".[api]"
python -m landfall lookup "BRAF V600E"
python -m landfall serve-api
# other terminal:
cd app; npm run build
docker compose up --build
```

Site without Docker: `cd app; npm run preview` after `npm run build`.
