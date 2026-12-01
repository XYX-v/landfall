"""One unmasked ESM forward pass per protein. Writes per-accession logp tables."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo import AA, windows, window_for_position  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.evo_proteins import with_sequence  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, RESULTS, ensure_dirs  # noqa: E402

ESM_DIR = CACHE / "esm"
MODELS = [
    "facebook/esm2_t33_650M_UR50D",
    "facebook/esm2_t30_150M_UR50D",
    "facebook/esm2_t6_8M_UR50D",
]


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


def _aa_index(tok) -> list[int]:
    ids = []
    for aa in AA:
        tid = tok.convert_tokens_to_ids(aa)
        ids.append(int(tid))
    return ids


def _forward_seq(tok, model, seq: str, device: str, aa_ids: list[int]) -> list[list[float]]:
    import torch

    spans = windows(len(seq))
    tables = []
    for start, end in spans:
        chunk = seq[start:end]
        batch = tok(chunk, return_tensors="pt", add_special_tokens=True)
        batch = {k: v.to(device) for k, v in batch.items()}
        with torch.no_grad():
            logits = model(**batch).logits[0, 1 : 1 + (end - start)]
            logp = torch.log_softmax(logits.float(), dim=-1)
            cols = logp[:, aa_ids].cpu()
        tables.append(cols.tolist())
        del batch, logits, logp, cols
        if device == "cuda":
            torch.cuda.empty_cache()
    out: list[list[float]] = []
    for i in range(len(seq)):
        wi = window_for_position(i, spans)
        start, _end = spans[wi]
        out.append([round(float(v), 5) for v in tables[wi][i - start]])
    return out


def main() -> int:
    ensure_dirs()
    ESM_DIR.mkdir(parents=True, exist_ok=True)
    scope = sys.argv[1] if len(sys.argv) > 1 else "l1"
    proteins = with_sequence(scope)
    print({"scope": scope, "n_proteins": len(proteins)}, flush=True)
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    chosen = None
    tok = model = None
    errors = []
    candidates = MODELS if device == "cuda" else [MODELS[-1]]
    for name in candidates:
        try:
            print({"loading": name, "device": device}, flush=True)
            tok, model = _try_load(name, device)
            probe = "MKTLLLTLVVVTIVCLDLGYT"
            _forward_seq(tok, model, probe, device, _aa_index(tok))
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
        payload = {
            "retrieved_at": utc_now(),
            "git_commit": git_commit(ROOT),
            "status": "load_fail",
            "errors": errors,
            "official_test_used": False,
        }
        (RESULTS / "esm_features.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(json.dumps(payload, ensure_ascii=False), flush=True)
        return 1
    aa_ids = _aa_index(tok)
    summaries = []
    for rec in proteins:
        dest = ESM_DIR / f"{rec['uniprot']}.json"
        if dest.exists() and dest.stat().st_size > 100:
            summaries.append({"uniprot": rec["uniprot"], "symbol": rec.get("symbol"), "length": rec["length"], "reused": True})
            print({"reused": rec["uniprot"]}, flush=True)
            continue
        logp = _forward_seq(tok, model, rec["seq"], device, aa_ids)
        doc = {
            "uniprot": rec["uniprot"],
            "symbol": rec.get("symbol"),
            "length": rec["length"],
            "model": chosen,
            "aa_order": AA,
            "device": device,
            "n_windows": len(windows(rec["length"])),
            "logp": logp,
            "note": "Unmasked forward pass. Pretraining corpora may include homologs of test proteins.",
        }
        dest.write_text(json.dumps(doc, ensure_ascii=False) + "\n", encoding="utf-8")
        summaries.append({"uniprot": rec["uniprot"], "symbol": rec.get("symbol"), "length": rec["length"], "n_windows": doc["n_windows"], "reused": False})
        print({"esm": rec["uniprot"], "L": rec["length"], "windows": doc["n_windows"]}, flush=True)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "status": "ok",
        "official_test_used": False,
        "model": chosen,
        "device": device,
        "gpu": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "n_proteins": len(proteins),
        "scope": scope,
        "errors": errors,
        "proteins": summaries,
        "note": "Wild-type marginal logits, not masked-marginal. Pretraining may include homologs of test proteins. Not AlphaMissense.",
    }
    out_name = "esm_features.json" if scope == "l1" else f"esm_features_{scope}.json"
    (RESULTS / out_name).write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: payload[k] for k in ("status", "model", "device", "n_proteins", "scope")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
