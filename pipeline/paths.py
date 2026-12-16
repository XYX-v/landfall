from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
CONFIG = ROOT / "config"
DATA = ROOT / "data"
RAW = DATA / "raw"
CACHE = DATA / "cache"
SLICES = DATA / "slices"
DEMO = ROOT / "demo-data"
WEB_DEMO = ROOT / "web" / "public" / "demo-data"
APP_DEMO = ROOT / "app" / "public" / "demo-data"
RESULTS = ROOT / "results"
MANIFEST = ROOT / "DATA_MANIFEST.json"
GENES = CONFIG / "genes.json"
SOURCES = CONFIG / "sources.json"


def ensure_dirs() -> None:
    for path in (
        RAW,
        RAW / "pdb",
        RAW / "alphafold",
        CACHE / "ensembl",
        CACHE / "uniprot",
        SLICES,
        DEMO / "genes",
        DEMO / "structures",
        WEB_DEMO / "genes",
        APP_DEMO / "genes",
        RESULTS,
    ):
        path.mkdir(parents=True, exist_ok=True)
