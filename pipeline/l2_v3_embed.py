"""Cache ESM-2 last-layer residue hidden states for L2 v3. Train proteins only."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo import windows, window_for_position  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.evo_proteins import with_sequence  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, ensure_dirs  # noqa: E402

HIDDEN_DIR = CACHE / "esm_hidden"
MODELS = [
    "facebook/esm2_t33_650M_UR50D",
    "facebook/esm2_t30_150M_UR50D",
    "facebook/esm2_t6_8M_UR50D",
]


def hidden_path(acc: str) -> Path:
    return HIDDEN_DIR / f"{acc}.npy"


def hidden_meta_path(acc: str) -> Path:
    return HIDDEN_DIR / f"{acc}.json"


def load_hidden(acc: str) -> np.ndarray | None:
    path = hidden_path(acc)
    if not path.exists() or path.stat().st_size < 8:
        return None
    arr = np.load(path)
    if arr.ndim != 2:
        return None
    return arr


def _try_load(name: str, device: str):
    import torch
    from transformers.models.esm.modeling_esm import EsmForMaskedLM
    from transformers.models.esm.tokenization_esm import EsmTokenizer

    tok = EsmTokenizer.from_pretrained(name)
    kwargs = {}
    if device == "cuda":
        kwargs["torch_dtype"] = torch.float16
    model = EsmForMaskedLM.from_pretrained(name, **kwargs)
    model.to(device)
    model.eval()
    return tok, model


def _forward_hidden(tok, model, seq: str, device: str) -> np.ndarray:
    import torch

    length = len(seq)
    dim = int(model.config.hidden_size)
    out = np.full((length, dim), np.nan, dtype=np.float16)
    spans = windows(length)
    tables: list[np.ndarray] = []
    for start, end in spans:
        chunk = seq[start:end]
        batch = tok(chunk, return_tensors="pt", add_special_tokens=True)
        batch = {k: v.to(device) for k, v in batch.items()}
        with torch.no_grad():
            hidden = model.esm(**batch).last_hidden_state[0, 1 : 1 + (end - start)]
            tables.append(hidden.float().cpu().numpy().astype(np.float16, copy=False))
        del batch, hidden
        if device == "cuda":
            torch.cuda.empty_cache()
    for i in range(length):
        wi = window_for_position(i, spans)
        start, _end = spans[wi]
        out[i] = tables[wi][i - start]
    return out


def ensure_hidden(accessions: list[str], *, sequences: dict[str, str] | None = None) -> dict[str, Any]:
    """Embed requested accessions. Skips existing cache. Does not take labels."""
    ensure_dirs()
    HIDDEN_DIR.mkdir(parents=True, exist_ok=True)
    wanted = [a for a in dict.fromkeys(accessions) if a]
    seq_map = dict(sequences or {})
    if len(seq_map) < len(wanted):
        catalog = {r["uniprot"]: r.get("seq") or "" for r in with_sequence("l2")}
        for acc in wanted:
            if acc not in seq_map:
                seq_map[acc] = catalog.get(acc) or ""
    pending = []
    reused = []
    skipped = []
    for acc in wanted:
        seq = seq_map.get(acc) or ""
        cached = load_hidden(acc)
        if cached is not None and seq and cached.shape[0] == len(seq):
            reused.append(acc)
            continue
        if cached is not None and not seq:
            reused.append(acc)
            continue
        if not seq:
            skipped.append({"uniprot": acc, "reason": "no_sequence"})
            continue
        pending.append(acc)
    summary: dict[str, Any] = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "official_test_used": False,
        "n_requested": len(wanted),
        "n_reused": len(reused),
        "n_pending": len(pending),
        "n_skipped": len(skipped),
        "skipped": skipped,
        "model": None,
        "device": None,
        "status": "ok",
    }
    if not pending:
        summary["note"] = "All requested hidden-state caches already present."
        return summary
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tok = model = None
    chosen = None
    errors = []
    candidates = MODELS if device == "cuda" else [MODELS[-1]]
    for name in candidates:
        try:
            print({"loading": name, "device": device}, flush=True)
            tok, model = _try_load(name, device)
            _forward_hidden(tok, model, "MKTLLLTLVVVTIVCLDLGYT", device)
            chosen = name
            print({"loaded": name}, flush=True)
            break
        except Exception as exc:  # noqa: BLE001
            errors.append({"model": name, "error": f"{type(exc).__name__}: {exc}"})
            print({"load_fail": name, "error": str(exc)[:400]}, flush=True)
            tok = model = None
            if device == "cuda":
                torch.cuda.empty_cache()
    if model is None or tok is None or chosen is None:
        summary["status"] = "load_fail"
        summary["errors"] = errors
        return summary
    summary["model"] = chosen
    summary["device"] = device
    summary["gpu"] = torch.cuda.get_device_name(0) if device == "cuda" else None
    written = []
    for acc in pending:
        seq = seq_map[acc]
        hidden = _forward_hidden(tok, model, seq, device)
        np.save(hidden_path(acc), hidden)
        meta = {
            "uniprot": acc,
            "length": len(seq),
            "dim": int(hidden.shape[1]),
            "model": chosen,
            "device": device,
            "n_windows": len(windows(len(seq))),
            "note": "Unmasked last-layer hidden. Pretraining corpora may include homologs of test proteins.",
        }
        hidden_meta_path(acc).write_text(json.dumps(meta, ensure_ascii=False) + "\n", encoding="utf-8")
        written.append(acc)
        print({"hidden": acc, "L": len(seq), "dim": int(hidden.shape[1])}, flush=True)
    summary["n_written"] = len(written)
    summary["errors"] = errors
    summary["note"] = "Train-fold embeddings only when called from l2_v3_gate. Frozen 32 not scored."
    return summary


def main() -> int:
    ensure_dirs()
    metrics = json.loads((RESULTS / "models" / "l2" / "metrics.json").read_text(encoding="utf-8"))
    frozen = set((metrics.get("split") or {}).get("test_symbols") or metrics.get("test_symbols") or [])
    labels = json.loads((RESULTS / "l2_labels.json").read_text(encoding="utf-8"))
    accs = []
    for gene in labels.get("genes") or []:
        symbol, acc = gene.get("symbol"), gene.get("uniprot")
        if not symbol or not gene.get("ok") or not acc:
            continue
        if str(symbol) in frozen or str(acc) in frozen:
            continue
        accs.append(str(acc))
    payload = ensure_hidden(accs)
    (RESULTS / "l2_v3_embed.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "model", "device", "n_requested", "n_reused", "n_pending", "n_written") if k in payload}, ensure_ascii=False), flush=True)
    return 0 if payload.get("status") == "ok" else 1


if __name__ == "__main__":
    raise SystemExit(main())
