export const AA1 = "ACDEFGHIKLMNPQRSTVWY";
const THREE: Record<string, string> = {
  Ala: "A", Arg: "R", Asn: "N", Asp: "D", Cys: "C", Gln: "Q", Glu: "E", Gly: "G",
  His: "H", Ile: "I", Leu: "L", Lys: "K", Met: "M", Phe: "F", Pro: "P", Ser: "S",
  Thr: "T", Trp: "W", Tyr: "Y", Val: "V", Ter: "*", Sec: "U", Pyl: "O",
};
const ONE_TO_THREE: Record<string, string> = Object.fromEntries(
  Object.entries(THREE).map(([three, one]) => [one, three]),
);

export function aa3to1(x: string | null | undefined): string | null {
  if (!x) return null;
  const t = x.trim();
  if (t.length === 1) return t.toUpperCase();
  const key = t[0].toUpperCase() + t.slice(1).toLowerCase();
  return THREE[key] ?? null;
}

export function aa1to3(x: string | null | undefined): string {
  if (!x) return "";
  return ONE_TO_THREE[x.toUpperCase()] ?? x;
}

export function fmt(v: number | null | undefined, digits = 3): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  return v.toFixed(digits);
}

export function fmtInt(v: number | null | undefined): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  return Math.round(v).toLocaleString("en-US");
}

export function fmtStars(stars: number | null | undefined): string {
  if (stars === null || stars === undefined) return "—";
  return `${stars}★`;
}

export function fmtPct(v: number | null | undefined, digits = 1): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  return `${(v * 100).toFixed(digits)}%`;
}

export function fmtAf(v: number | null | undefined): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  if (v === 0) return "0";
  if (v < 0.0001) return v.toExponential(1);
  return v.toFixed(5).replace(/0+$/, "").replace(/\.$/, "");
}

export function fmtDelta(v: number | null | undefined, digits = 3): string {
  if (v === null || v === undefined || !Number.isFinite(v)) return "—";
  return `${v >= 0 ? "+" : ""}${v.toFixed(digits)}`;
}

export function clamp(v: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, v));
}

export function plddtColor(v: number | null | undefined): string {
  if (v === null || v === undefined) return "var(--muted)";
  if (v < 50) return "var(--plddt-1)";
  if (v < 70) return "var(--plddt-2)";
  if (v < 90) return "var(--plddt-3)";
  return "var(--plddt-4)";
}

/** Canvas cannot resolve CSS custom properties. AlphaFold DB bands: <50 / 50–70 / 70–90 / >90. */
export function plddtHex(v: number | null | undefined): string {
  const light = document.documentElement.dataset.theme === "light";
  if (v === null || v === undefined) return light ? "#6b7380" : "#8a8a84";
  if (v < 50) return "#FF7D45";
  if (v < 70) return light ? "#d4a017" : "#FFDB13";
  if (v < 90) return light ? "#1a8fbf" : "#65CBF3";
  return light ? "#0053D6" : "#5b8cff";
}

const CLNSIG_ZH: Record<string, string> = {
  Pathogenic: "致病",
  Likely_pathogenic: "可能致病",
  Uncertain_significance: "意义不明",
  Likely_benign: "可能良性",
  Benign: "良性",
  drug_response: "药物反应",
  association: "关联",
  risk_factor: "风险因素",
  Affects: "影响功能",
  not_provided: "未提供",
  Conflicting_classifications_of_pathogenicity: "致病性解释冲突",
  Conflicting_interpretations_of_pathogenicity: "致病性解释冲突",
};

export function clnsigShort(v: string | null | undefined, lang: "zh" | "en"): string {
  if (!v) return lang === "zh" ? "未提供" : "not provided";
  if (v.includes("Conflicting")) return lang === "zh" ? "意义冲突" : "conflicting";
  if (v.toLowerCase().includes("pathogenic")) return lang === "zh" ? "致病" : "pathogenic";
  if (v.toLowerCase().includes("benign")) return lang === "zh" ? "良性" : "benign";
  if (v === "drug_response") return lang === "zh" ? "药物反应" : "drug response";
  if (v === "association") return lang === "zh" ? "关联" : "association";
  return lang === "zh" ? "其他" : "other";
}

export function clnsig(v: string | null | undefined, lang: "zh" | "en"): string {
  if (!v) return lang === "zh" ? "未提供" : "not provided";
  if (lang === "en") return v.replaceAll("_", " ");
  return v
    .split("|")
    .map((part) => CLNSIG_ZH[part] ?? part.replaceAll("_", " "))
    .join(" / ");
}

export function amClass(v: string | null | undefined, lang: "zh" | "en"): string {
  if (!v) return "—";
  if (lang === "en") return v.replaceAll("_", " ");
  const map: Record<string, string> = {
    likely_pathogenic: "可能致病",
    likely_benign: "可能良性",
    ambiguous: "不确定",
    pathogenic: "致病",
    benign: "良性",
  };
  return map[v] ?? v;
}

export function soTerm(v: string | null | undefined, lang: "zh" | "en"): string {
  if (!v) return "—";
  if (lang === "en") return v.replaceAll("_", " ");
  const map: Record<string, string> = {
    missense_variant: "错义突变",
    stop_gained: "终止获得",
    synonymous_variant: "同义突变",
    reference_mismatch: "参考序列不一致",
    out_of_range: "超出该转录本范围",
    frameshift_variant: "移码突变",
  };
  return map[v] ?? v.replaceAll("_", " ");
}
