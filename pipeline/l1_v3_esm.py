"""L1 v3 ESM caches: 150M wt-marginal, optional ESM-1v, masked-marginal, hidden states.

Does not overwrite data/cache/esm/ (650M). Frozen test labels unused.
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT))

from landfall.evo import AA, windows, window_for_position  # noqa: E402
from landfall.versioning import git_commit  # noqa: E402
from pipeline.evo_proteins import with_sequence  # noqa: E402
from pipeline.l2_v3_embed import ensure_hidden  # noqa: E402
from pipeline.net import utc_now  # noqa: E402
from pipeline.paths import CACHE, CONFIG, RESULTS, ensure_dirs  # noqa: E402

ESM_150_DIR = CACHE / "esm_150m"
ESM_1V_DIR = CACHE / "esm_1v"
ESM_MM_DIR = CACHE / "esm_mm"
MODEL_650 = "facebook/esm2_t33_650M_UR50D"
MODEL_150 = "facebook/esm2_t30_150M_UR50D"
MODEL_8M = "facebook/esm2_t6_8M_UR50D"
MODEL_1V = "facebook/esm1v_t33_650M_UR90S_1"
MM_BATCH = 8
MM_MODELS = [MODEL_650, MODEL_150, MODEL_8M]


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _try_load(name: str, device: str, *, local_only: bool = False):
    import torch
    from transformers.models.esm.modeling_esm import EsmForMaskedLM
    from transformers.models.esm.tokenization_esm import EsmTokenizer

    kwargs = {}
    if device == "cuda":
        kwargs["torch_dtype"] = torch.float16
    tok = EsmTokenizer.from_pretrained(name, local_files_only=local_only)
    model = EsmForMaskedLM.from_pretrained(name, local_files_only=local_only, **kwargs)
    model.to(device)
    model.eval()
    return tok, model


def _aa_index(tok) -> list[int]:
    return [int(tok.convert_tokens_to_ids(aa)) for aa in AA]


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


def _write_logp(dest: Path, rec: dict[str, Any], logp: list[list[float]], model_name: str, device: str, note: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(
        json.dumps(
            {
                "uniprot": rec["uniprot"],
                "symbol": rec.get("symbol"),
                "length": rec["length"],
                "model": model_name,
                "aa_order": AA,
                "device": device,
                "n_windows": len(windows(rec["length"])),
                "logp": logp,
                "note": note,
            },
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )


def _load_model_chain(names: list[str], device: str, *, local_only: bool = False):
    import torch

    errors = []
    for name in names:
        try:
            print({"loading": name, "device": device, "local_only": local_only}, flush=True)
            tok, model = _try_load(name, device, local_only=local_only)
            probe = "MKTLLLTLVVVTIVCLDLGYT"
            _forward_seq(tok, model, probe, device, _aa_index(tok))
            print({"loaded": name}, flush=True)
            return tok, model, name, errors
        except Exception as exc:  # noqa: BLE001
            errors.append({"model": name, "error": f"{type(exc).__name__}: {exc}"[:400]})
            print({"load_fail": name, "error": str(exc)[:400]}, flush=True)
            if device == "cuda":
                torch.cuda.empty_cache()
    return None, None, None, errors


def _proteins_l1() -> list[dict[str, Any]]:
    return with_sequence("l1")


def _l1_positions() -> dict[str, set[int]]:
    panel = _load(CONFIG / "train_panel.json")
    uniprot_of = {g["symbol"]: g["uniprot"] for g in panel["genes"]}
    by_acc: dict[str, set[int]] = defaultdict(set)
    rows_path = RESULTS / "models" / "l1" / "rows.json"
    if not rows_path.exists():
        return {}
    for row in _load(rows_path):
        acc = row.get("uniprot") or uniprot_of.get(row.get("symbol"), "") or ""
        if not acc:
            continue
        try:
            by_acc[str(acc)].add(int(row["protein_pos"]))
        except (TypeError, ValueError, KeyError):
            continue
    return by_acc


def ensure_150m(proteins: list[dict[str, Any]]) -> dict[str, Any]:
    ESM_150_DIR.mkdir(parents=True, exist_ok=True)
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    pending = []
    reused = []
    for rec in proteins:
        dest = ESM_150_DIR / f"{rec['uniprot']}.json"
        if dest.exists() and dest.stat().st_size > 100:
            reused.append(rec["uniprot"])
        else:
            pending.append(rec)
    summary: dict[str, Any] = {
        "status": "ok",
        "model": None,
        "device": device,
        "n_reused": len(reused),
        "n_pending": len(pending),
        "n_written": 0,
        "errors": [],
    }
    if not pending:
        summary["model"] = MODEL_150
        return summary
    names = [MODEL_150] if device == "cuda" else [MODEL_150, MODEL_8M]
    tok, model, chosen, errors = _load_model_chain(names, device, local_only=False)
    summary["errors"] = errors
    if model is None or tok is None or chosen is None:
        summary["status"] = "load_fail"
        return summary
    summary["model"] = chosen
    aa_ids = _aa_index(tok)
    written = 0
    for rec in pending:
        logp = _forward_seq(tok, model, rec["seq"], device, aa_ids)
        _write_logp(
            ESM_150_DIR / f"{rec['uniprot']}.json",
            rec,
            logp,
            chosen,
            device,
            "Unmasked forward pass (150M preferred). Pretraining may include homologs of test proteins.",
        )
        written += 1
        print({"esm_150": rec["uniprot"], "L": rec["length"]}, flush=True)
    summary["n_written"] = written
    del model
    if device == "cuda":
        torch.cuda.empty_cache()
    return summary


def ensure_1v(proteins: list[dict[str, Any]]) -> dict[str, Any]:
    ESM_1V_DIR.mkdir(parents=True, exist_ok=True)
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    pending = []
    reused = []
    for rec in proteins:
        dest = ESM_1V_DIR / f"{rec['uniprot']}.json"
        if dest.exists() and dest.stat().st_size > 100:
            reused.append(rec["uniprot"])
        else:
            pending.append(rec)
    summary: dict[str, Any] = {
        "status": "skipped",
        "model": MODEL_1V,
        "device": device,
        "n_reused": len(reused),
        "n_pending": len(pending),
        "n_written": 0,
        "errors": [],
        "reason": None,
    }
    if not pending:
        summary["status"] = "ok"
        return summary
    tok, model, chosen, errors = _load_model_chain([MODEL_1V], device, local_only=True)
    summary["errors"] = errors
    if model is None:
        summary["reason"] = "ESM-1v not local; 650M download is not small, skipped"
        return summary
    summary["status"] = "ok"
    summary["model"] = chosen
    aa_ids = _aa_index(tok)
    written = 0
    for rec in pending:
        logp = _forward_seq(tok, model, rec["seq"], device, aa_ids)
        _write_logp(
            ESM_1V_DIR / f"{rec['uniprot']}.json",
            rec,
            logp,
            chosen,
            device,
            "Unmasked ESM-1v forward. Pretraining may include homologs of test proteins.",
        )
        written += 1
        print({"esm_1v": rec["uniprot"], "L": rec["length"]}, flush=True)
    summary["n_written"] = written
    del model
    if device == "cuda":
        torch.cuda.empty_cache()
    return summary


def _forward_masked(
    tok,
    model,
    seq: str,
    device: str,
    aa_ids: list[int],
    positions_1: list[int],
    *,
    batch_size: int = MM_BATCH,
) -> dict[str, list[float]]:
    import torch

    length = len(seq)
    spans = windows(length)
    by_window: dict[int, list[int]] = defaultdict(list)
    for pos1 in positions_1:
        p0 = int(pos1) - 1
        if p0 < 0 or p0 >= length:
            continue
        by_window[window_for_position(p0, spans)].append(p0)
    mask_id = int(tok.mask_token_id)
    out: dict[str, list[float]] = {}
    for wi, pos_list in by_window.items():
        start, end = spans[wi]
        chunk = seq[start:end]
        for i in range(0, len(pos_list), batch_size):
            batch_pos = pos_list[i : i + batch_size]
            texts = [chunk] * len(batch_pos)
            batch = tok(texts, return_tensors="pt", add_special_tokens=True, padding=True)
            ids = batch["input_ids"]
            for b, p0 in enumerate(batch_pos):
                loc = p0 - start
                ids[b, 1 + loc] = mask_id
            batch = {k: v.to(device) for k, v in batch.items()}
            with torch.no_grad():
                logits = model(**batch).logits
                logp = torch.log_softmax(logits.float(), dim=-1)
                for b, p0 in enumerate(batch_pos):
                    loc = p0 - start
                    row = logp[b, 1 + loc, aa_ids].cpu().tolist()
                    out[str(p0 + 1)] = [round(float(v), 5) for v in row]
            del batch, logits, logp
    if device == "cuda":
        torch.cuda.empty_cache()
    return out


def ensure_masked_marginal(proteins: list[dict[str, Any]], positions: dict[str, set[int]]) -> dict[str, Any]:
    ESM_MM_DIR.mkdir(parents=True, exist_ok=True)
    import torch

    device = "cuda" if torch.cuda.is_available() else "cpu"
    pending = []
    reused = []
    skipped = []
    for rec in proteins:
        acc = rec["uniprot"]
        dest = ESM_MM_DIR / f"{acc}.json"
        wanted = sorted(positions.get(acc) or [])
        if not wanted:
            skipped.append({"uniprot": acc, "reason": "no_l1_positions"})
            continue
        if dest.exists() and dest.stat().st_size > 100:
            try:
                cached = _load(dest)
                have = set((cached.get("positions") or {}).keys())
                if all(str(p) in have for p in wanted):
                    reused.append(acc)
                    continue
            except (OSError, json.JSONDecodeError, TypeError):
                pass
        pending.append((rec, wanted, dest))
    summary: dict[str, Any] = {
        "status": "ok",
        "model": None,
        "device": device,
        "gpu": torch.cuda.get_device_name(0) if device == "cuda" else None,
        "n_reused": len(reused),
        "n_pending": len(pending),
        "n_written": 0,
        "n_skipped": len(skipped),
        "skipped": skipped[:20],
        "errors": [],
        "batch_size": MM_BATCH,
    }
    if device != "cuda":
        summary["status"] = "no_gpu"
        summary["reason"] = "masked marginal needs GPU ~8GB"
        return summary
    if not pending:
        summary["model"] = MODEL_650
        return summary
    tok, model, chosen, errors = _load_model_chain(MM_MODELS, device, local_only=False)
    summary["errors"] = errors
    if model is None or tok is None or chosen is None:
        summary["status"] = "load_fail"
        return summary
    summary["model"] = chosen
    aa_ids = _aa_index(tok)
    written = 0
    for rec, wanted, dest in pending:
        try:
            pos_map = _forward_masked(tok, model, rec["seq"], device, aa_ids, wanted, batch_size=MM_BATCH)
        except Exception as exc:  # noqa: BLE001
            summary["errors"].append({"uniprot": rec["uniprot"], "error": f"{type(exc).__name__}: {exc}"[:400]})
            print({"mm_fail": rec["uniprot"], "error": str(exc)[:400]}, flush=True)
            torch.cuda.empty_cache()
            continue
        dest.write_text(
            json.dumps(
                {
                    "uniprot": rec["uniprot"],
                    "symbol": rec.get("symbol"),
                    "length": rec["length"],
                    "model": chosen,
                    "kind": "masked_marginal",
                    "aa_order": AA,
                    "device": device,
                    "n_positions": len(pos_map),
                    "positions": pos_map,
                    "note": "Masked-marginal logits at L1 variant positions only. Pretraining may include homologs of test proteins.",
                },
                ensure_ascii=False,
            )
            + "\n",
            encoding="utf-8",
        )
        written += 1
        print({"esm_mm": rec["uniprot"], "n_pos": len(pos_map), "L": rec["length"]}, flush=True)
    summary["n_written"] = written
    if written == 0 and pending:
        summary["status"] = "mm_fail"
    del model
    torch.cuda.empty_cache()
    return summary


def ensure_l1_hidden(proteins: list[dict[str, Any]]) -> dict[str, Any]:
    accs = [r["uniprot"] for r in proteins]
    seqs = {r["uniprot"]: r.get("seq") or "" for r in proteins}
    return ensure_hidden(accs, sequences=seqs)


def main() -> int:
    ensure_dirs()
    proteins = _proteins_l1()
    positions = _l1_positions()
    print({"n_proteins": len(proteins), "n_acc_with_pos": len(positions)}, flush=True)
    s150 = ensure_150m(proteins)
    print({"step": "esm_150", **{k: s150.get(k) for k in ("status", "model", "n_reused", "n_written")}}, flush=True)
    s1v = ensure_1v(proteins)
    print({"step": "esm_1v", **{k: s1v.get(k) for k in ("status", "model", "reason", "n_reused", "n_written")}}, flush=True)
    smm = ensure_masked_marginal(proteins, positions)
    print({"step": "esm_mm", **{k: smm.get(k) for k in ("status", "model", "reason", "n_reused", "n_written")}}, flush=True)
    shid = ensure_l1_hidden(proteins)
    print({"step": "esm_hidden", **{k: shid.get(k) for k in ("status", "model", "n_reused", "n_pending", "n_written") if k in shid}}, flush=True)
    payload = {
        "retrieved_at": utc_now(),
        "git_commit": git_commit(ROOT),
        "official_test_used": False,
        "n_proteins": len(proteins),
        "n_acc_with_positions": len(positions),
        "n_positions": int(sum(len(v) for v in positions.values())),
        "esm_150": s150,
        "esm_1v": s1v,
        "esm_mm": smm,
        "esm_hidden": {k: shid.get(k) for k in ("status", "model", "device", "n_requested", "n_reused", "n_pending", "n_written", "n_skipped", "errors") if k in shid},
        "note": "L1 proteins only. Test labels unused. AlphaMissense is not a feature. ESM pretraining may include homologs of test proteins. Did not overwrite data/cache/esm/.",
    }
    dest = RESULTS / "l1_v3_esm.json"
    dest.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str) + "\n", encoding="utf-8")
    print(json.dumps({"wrote": str(dest), "status_150": s150.get("status"), "status_1v": s1v.get("status"), "status_mm": smm.get("status")}, ensure_ascii=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
