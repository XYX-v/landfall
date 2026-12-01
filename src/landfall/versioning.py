"""model_version / data_version / git_commit helpers. Missing git is recorded as null."""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path
from typing import Any


def git_commit(root: Path) -> str | None:
    try:
        text = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=str(root),
            text=True,
            timeout=8,
            stderr=subprocess.DEVNULL,
        )
        return text.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def data_version(paths: list[Path]) -> str:
    h = hashlib.sha256()
    for path in paths:
        if not path.exists():
            h.update(f"missing:{path}\n".encode())
            continue
        st = path.stat()
        h.update(f"{path.name}:{st.st_size}:{int(st.st_mtime)}\n".encode())
    return h.hexdigest()[:16]


def stamp(root: Path, *, model_version: str, data_paths: list[Path]) -> dict[str, Any]:
    return {
        "model_version": model_version,
        "data_version": data_version(data_paths),
        "git_commit": git_commit(root),
    }
