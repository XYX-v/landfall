"""ChEMBL mutant–compound pairing helpers. No invented activity values."""

from __future__ import annotations

import hashlib
import math
import re
from typing import Any, Iterable

from landfall.structure_features import substitution_features

SUB_RE = re.compile(r"([A-Z])(\d+)([A-Z])")
AA = set("ACDEFGHIKLMNPQRSTVWY")
FP_DIM = 64
FP_NGRAM = 3
PHYSCHEM = [
    "mw_freebase",
    "alogp",
    "hba",
    "hbd",
    "psa",
    "rtb",
    "aromatic_rings",
    "heavy_atoms",
    "qed_weighted",
    "num_ro5_violations",
]
MUT_FEATURES = [
    "blosum62",
    "delta_hydro",
    "delta_volume",
    "delta_charge",
    "n_subs",
    "pos_frac",
    "aa_mismatch",
]
FP_FEATURES = [f"fp_{i}" for i in range(FP_DIM)]
FEATURE_TABLE = MUT_FEATURES + PHYSCHEM
FEATURE_C = FEATURE_TABLE + FP_FEATURES
FEATURE_NO_COMPOUND = list(MUT_FEATURES)
FEATURE_NO_MUTATION = list(PHYSCHEM) + FP_FEATURES
GEOM_FEATURES = [
    "plddt",
    "burial",
    "exposure",
    "cleft",
    "ligsite",
    "pocketness",
    "hemisphere",
    "sasa",
    "plddt_low",
    "af_aa_mismatch",
    "geom_missing",
]
FEATURE_MUT_GEOM = MUT_FEATURES + GEOM_FEATURES


def parse_mutation(text: str | None) -> list[dict[str, Any]]:
    raw = (text or "").replace(" ", "").upper()
    out: list[dict[str, Any]] = []
    seen: set[tuple[str, int, str]] = set()
    for match in SUB_RE.finditer(raw):
        wt, pos, mut = match.group(1), int(match.group(2)), match.group(3)
        if wt not in AA or mut not in AA or wt == mut:
            continue
        key = (wt, pos, mut)
        if key in seen:
            continue
        seen.add(key)
        out.append({"wt": wt, "pos": pos, "mut": mut})
    return out


def mutation_features(subs: list[dict[str, Any]], sequence: str | None) -> dict[str, float]:
    if not subs:
        return {k: 0.0 for k in MUT_FEATURES}
    acc = {"blosum62": 0.0, "delta_hydro": 0.0, "delta_volume": 0.0, "delta_charge": 0.0}
    mismatch = 0.0
    seq = sequence or ""
    for sub in subs:
        rec = substitution_features(sub["wt"], sub["mut"])
        for key in acc:
            acc[key] += float(rec[key])
        pos = int(sub["pos"])
        if seq and 1 <= pos <= len(seq) and seq[pos - 1].upper() != sub["wt"]:
            mismatch += 1.0
    n = float(len(subs))
    first = int(subs[0]["pos"])
    return {
        "blosum62": acc["blosum62"] / n,
        "delta_hydro": acc["delta_hydro"] / n,
        "delta_volume": acc["delta_volume"] / n,
        "delta_charge": acc["delta_charge"] / n,
        "n_subs": n,
        "pos_frac": (first / len(seq)) if seq else 0.0,
        "aa_mismatch": mismatch / n,
    }


def smiles_hash(smiles: str | None, *, dim: int = FP_DIM, ngram: int = FP_NGRAM) -> list[float]:
    vec = [0.0] * dim
    text = (smiles or "").strip()
    if len(text) < ngram:
        return vec
    for i in range(len(text) - ngram + 1):
        digest = hashlib.md5(text[i : i + ngram].encode("utf-8"), usedforsecurity=False).digest()
        idx = int.from_bytes(digest[:4], "little") % dim
        sign = 1.0 if digest[4] % 2 == 0 else -1.0
        vec[idx] += sign
    norm = math.sqrt(sum(v * v for v in vec))
    if norm > 0:
        vec = [v / norm for v in vec]
    return vec


def drop_label(wt_p: float, mutant_p: float, *, log10_fold: float = 1.0) -> int:
    """1 if mutant is ≥10× weaker on the pChEMBL scale (Δp ≥ 1)."""
    return 1 if (float(wt_p) - float(mutant_p)) >= float(log10_fold) else 0


def attach_features(row: dict[str, Any], sequence: str | None) -> dict[str, Any]:
    subs = parse_mutation(row.get("mutation"))
    feats = mutation_features(subs, sequence)
    for col in PHYSCHEM:
        val = row.get(col)
        feats[col] = float(val) if val is not None and val != "" else None
    fp = smiles_hash(row.get("canonical_smiles"))
    for i, val in enumerate(fp):
        feats[f"fp_{i}"] = val
    feats["n_subs_int"] = len(subs)
    feats["first_pos"] = int(subs[0]["pos"]) if subs else None
    feats["first_wt"] = subs[0]["wt"] if subs else None
    feats["first_mut"] = subs[0]["mut"] if subs else None
    return feats


def scaffold_key(inchi_key: str | None) -> str:
    text = (inchi_key or "").strip()
    if len(text) >= 14:
        return text[:14]
    return text or "NA"


def rule_score(row: dict[str, Any], *, kind: str) -> float:
    if kind == "charge":
        return abs(float(row.get("delta_charge") or 0.0))
    if kind == "volume":
        return abs(float(row.get("delta_volume") or 0.0))
    if kind == "blosum":
        return -float(row.get("blosum62") or 0.0)
    raise KeyError(kind)


def site_geom_features(atom: dict[str, Any] | None, wt: str | None = None) -> dict[str, float | None]:
    empty: dict[str, float | None] = {k: None for k in GEOM_FEATURES}
    empty["geom_missing"] = 1.0
    if not atom:
        return empty
    aa = (atom.get("aa") or "").upper()
    wt_aa = (wt or "").upper()
    mismatch = None
    if wt_aa in AA and aa in AA:
        mismatch = 1.0 if aa != wt_aa else 0.0
    out: dict[str, float | None] = {}
    for key in GEOM_FEATURES:
        if key == "geom_missing":
            out[key] = 0.0
            continue
        if key == "af_aa_mismatch":
            out[key] = mismatch
            continue
        val = atom.get(key)
        if val is None or val == "":
            out[key] = None
        else:
            out[key] = float(val)
    return out


def mean_geom_features(items: list[dict[str, float | None]]) -> dict[str, float | None]:
    if not items:
        empty: dict[str, float | None] = {k: None for k in GEOM_FEATURES}
        empty["geom_missing"] = 1.0
        return empty
    out: dict[str, float | None] = {}
    for key in GEOM_FEATURES:
        vals = [float(v[key]) for v in items if v.get(key) is not None]
        if not vals:
            out[key] = 1.0 if key == "geom_missing" else None
        elif key == "geom_missing":
            out[key] = min(vals)
        else:
            out[key] = sum(vals) / len(vals)
    return out


def pick_rule(train: Iterable[dict[str, Any]], y_key: str = "y") -> dict[str, Any]:
    from landfall.ml_metrics import auroc_auprc

    rows = list(train)
    y = [r.get(y_key) for r in rows]
    best: dict[str, Any] | None = None
    log = []
    for kind in ("charge", "volume", "blosum"):
        rec = auroc_auprc(y, [rule_score(r, kind=kind) for r in rows])
        log.append({"kind": kind, **rec})
        auprc = rec.get("auprc")
        if auprc is None:
            continue
        if best is None or float(auprc) > float(best["train_auprc"]):
            best = {"kind": kind, "train_auprc": float(auprc), "train_auroc": rec.get("auroc")}
    return {"kind": (best or {"kind": "blosum"})["kind"], "train": best, "search": log}
