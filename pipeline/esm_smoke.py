"""One-forward ESM-2 tiny smoke test on GPU. Does not score Landfall rows."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.versioning import git_commit  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import RESULTS, ensure_dirs  # noqa: E402


def main() -> int:
    ensure_dirs()
    import torch
    from transformers.models.esm.modeling_esm import EsmForMaskedLM
    from transformers.models.esm.tokenization_esm import EsmTokenizer

    name = "facebook/esm2_t6_8M_UR50D"
    device = "cuda" if torch.cuda.is_available() else "cpu"
    tok = EsmTokenizer.from_pretrained(name)
    model = EsmForMaskedLM.from_pretrained(name).to(device)
    model.eval()
    seq = "MKTLLLTLVVVTIVCLDLGYT"
    batch = tok(seq, return_tensors="pt").to(device)
    with torch.no_grad():
        out = model(**batch)
        logits = out.logits[0, 1:-1]
        logp = torch.log_softmax(logits, dim=-1)
        wt_ids = batch["input_ids"][0, 1:-1]
        wt_logp = logp.gather(1, wt_ids.unsqueeze(1)).squeeze(1)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "model": name,
        "device": device,
        "cuda": bool(torch.cuda.is_available()),
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
        "n_residues": int(wt_logp.numel()),
        "mean_wt_logp": float(wt_logp.mean().cpu()),
        "note": "Smoke test only. Not an L1 feature and not a scored Landfall table.",
    }
    dest = RESULTS / "esm_smoke.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(payload, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
