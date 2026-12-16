"""Subset the bundled IBM Plex Sans SC to the glyphs this site actually uses.

The full font (3.8 MB) is copied from web/public/fonts by prepare-data.mjs; this
script replaces the deployed copy with a ~120 kB subset. Re-run after `npm run data`.
"""
import glob
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT.parent / "web" / "public" / "fonts" / "IBMPlexSansSC-Regular.woff2"
OUT = ROOT / "public" / "fonts" / "IBMPlexSansSC-Regular.woff2"

chars = set()
for pattern in ["src/**/*.tsx", "src/**/*.ts", "index.html"]:
    for path in glob.glob(str(ROOT / pattern), recursive=True):
        chars.update(pathlib.Path(path).read_text(encoding="utf-8"))
chars.update(chr(c) for c in range(32, 127))
chars.update("·—–…×≥≤±→←↑↓↗↘✓✕★☆°ÅµΔΣΩαβγδλπσφ")
chars.discard("\n")
chars.discard("\r")
chars.discard("\t")
tmp = ROOT / "scripts" / "font-chars.txt"
tmp.write_text("".join(sorted(chars)), encoding="utf-8")

subprocess.check_call(
    [
        sys.executable,
        "-m",
        "fontTools.subset",
        str(SRC),
        f"--text-file={tmp}",
        "--flavor=woff2",
        "--layout-features=*",
        f"--output-file={OUT}",
    ]
)
print(f"subset {OUT} -> {OUT.stat().st_size / 1024:.0f} KB for {len(chars)} glyphs")
