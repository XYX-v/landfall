"""Uvicorn entry: `uvicorn api.main:app --app-dir .` from the repo root, or `landfall serve-api`."""

from landfall.service import app

__all__ = ["app"]
