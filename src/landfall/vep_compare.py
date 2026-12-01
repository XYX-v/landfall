"""Compare Landfall SNV consequences to Ensembl VEP. No invented concordance."""

from __future__ import annotations

import re
from typing import Any

from landfall.consequence import Consequence

ENST_VERSION = re.compile(r"(ENST\d+)\.\d+")
MC_MISSENSE = re.compile(r"missense_variant", re.I)
MC_NONSENSE = re.compile(r"stop_gained|nonsense", re.I)
MC_FRAMESHIFT = re.compile(r"frameshift", re.I)


def strip_enst_version(text: str) -> str:
    return ENST_VERSION.sub(r"\1", text)


def hgvs_c_core(text: str | None) -> str | None:
    if not text:
        return None
    raw = strip_enst_version(text).replace(" ", "")
    if ":c." in raw:
        raw = "c." + raw.split(":c.", 1)[1]
    if not raw.startswith("c."):
        return None
    return raw


_SAME_AA = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)\1$")


def hgvs_p_core(text: str | None) -> str | None:
    if not text:
        return None
    raw = text.replace("%3D", "=").replace(" ", "")
    if ":p." in raw:
        raw = "p." + raw.split(":p.", 1)[1]
    raw = raw.replace("(", "").replace(")", "")
    raw = raw.replace("Xaa", "Ter").replace("*", "Ter")
    if not raw.startswith("p."):
        return None
    same = _SAME_AA.match(raw)
    if same:
        return f"p.{same.group(1)}{same.group(2)}="
    return raw


def clinvar_coding_class(mc: str | None) -> str | None:
    text = mc or ""
    flags = {
        "missense": bool(MC_MISSENSE.search(text)),
        "nonsense": bool(MC_NONSENSE.search(text)),
        "frameshift": bool(MC_FRAMESHIFT.search(text)),
    }
    hit = [key for key, ok in flags.items() if ok]
    if len(hit) != 1:
        return None
    return hit[0]


def vcf_line_to_vep(chrom: str, pos: int, ref: str, alt: str, var_id: str = ".") -> str:
    chrom = str(chrom).replace("chr", "").replace("CHR", "")
    return f"{chrom} {pos} {var_id} {ref} {alt}"


def pick_vep_transcript(rec: dict[str, Any]) -> dict[str, Any] | None:
    rows = rec.get("transcript_consequences") or []
    if not rows:
        return None
    mane = [row for row in rows if row.get("mane_select")]
    if mane:
        return mane[0]
    canonical = [row for row in rows if row.get("canonical")]
    if canonical:
        return canonical[0]
    return rows[0]


CODING_SO = {
    "missense_variant",
    "synonymous_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
}
VEP_CODING_SO = {"missense_variant", "stop_gained"}


def so_match(ours: str, vep_terms: list[str]) -> bool:
    terms = set(vep_terms or [])
    if ours in terms:
        return True
    if ours == "stop_gained" and ("stop_gained" in terms or "nonsense" in terms):
        return True
    return False


def vep_coding_on_chosen(vep_terms: list[str] | None) -> bool:
    return bool(VEP_CODING_SO & set(vep_terms or []))


def attribute(
    *,
    ours: Consequence | None,
    vep_tx: dict[str, Any] | None,
    vep_rec: dict[str, Any] | None,
    fetch_error: str | None = None,
) -> dict[str, Any]:
    reasons: list[str] = []
    if fetch_error:
        reasons.append("transcript_fetch_failed")
    if vep_rec is None:
        reasons.append("vep_no_record")
    if vep_tx is None:
        reasons.append("vep_no_transcript")
    if ours is None:
        reasons.append("landfall_no_consequence")
        return {
            "so_ok": False,
            "hgvsc_ok": False,
            "hgvsp_ok": False,
            "concordant": False,
            "unevaluable": True,
            "reasons": reasons,
        }
    if ours.so_term == "not_snv":
        reasons.append("landfall_snv_only")
    if ours.note and "transcript CDS has" in ours.note:
        reasons.append("cds_ref_mismatch")
    vep_terms = list(vep_tx.get("consequence_terms") or []) if vep_tx else []
    so_ok = so_match(ours.so_term, vep_terms)
    c_ours = hgvs_c_core(ours.hgvs_c)
    c_vep = hgvs_c_core((vep_tx or {}).get("hgvsc"))
    p_ours = hgvs_p_core(ours.hgvs_p)
    p_vep = hgvs_p_core((vep_tx or {}).get("hgvsp"))
    if ours.so_term in CODING_SO:
        c_ok = c_ours is not None and c_ours == c_vep
        p_ok = p_ours is not None and p_ours == p_vep
    else:
        c_ok = c_ours == c_vep
        p_ok = p_ours == p_vep
    if not so_ok:
        reasons.append("so_mismatch")
    if not c_ok:
        reasons.append("hgvsc_mismatch")
    if not p_ok:
        reasons.append("hgvsp_mismatch")
    unevaluable = "vep_no_record" in reasons or "vep_no_transcript" in reasons or "transcript_fetch_failed" in reasons
    concordant = so_ok and c_ok and p_ok
    return {
        "so_ok": so_ok,
        "hgvsc_ok": c_ok,
        "hgvsp_ok": p_ok,
        "concordant": concordant,
        "unevaluable": unevaluable,
        "reasons": reasons,
        "ours_so": ours.so_term,
        "vep_so": vep_terms,
        "ours_hgvsc": ours.hgvs_c,
        "vep_hgvsc": (vep_tx or {}).get("hgvsc"),
        "ours_hgvsp": ours.hgvs_p,
        "vep_hgvsp": (vep_tx or {}).get("hgvsp"),
        "vep_transcript_id": (vep_tx or {}).get("transcript_id"),
        "ours_transcript_id": ours.transcript_id,
    }
