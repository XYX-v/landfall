import { loadJson } from "./data";
import { fmt } from "./format";
import { deriveRecord, resolveMutation, type LookupFile, type Resolution } from "./lookup";
import { findQuery, mutationOf, parseInput, searchQueries } from "./query";
import type { GeneBundle, L1ScoreFile, L2ScoreFile, QueryRecord } from "./types";

export const ANNOTATION_SCHEMA = "landfall.annotation.v1";
export const ANNOTATION_RELEASE = "2026.12";
export const ANNOTATION_DISCLAIMER = "research/teaching only; not for clinical decision-making";

export type AnnStatus = "ok" | "partial" | "missing" | "unsupported" | "ambiguous";

export type ScoreCell = {
  value: number | null;
  available: boolean;
  model?: string | null;
  reason?: string | null;
};

export type LabRow = {
  schema: string;
  input_id: string;
  query: string;
  status: AnnStatus;
  lookup_status?: string | null;
  reason: string | null;
  gene: string | null;
  mutation: string | null;
  protein_pos: number | null;
  aa_ref: string | null;
  aa_alt: string | null;
  transcript: string | null;
  catalog_hit: boolean;
  detail_href: string | null;
  l1_p: number | null;
  l1_missing: boolean | null;
  l1_model: string | null;
  l1_reason: string | null;
  am_p: number | null;
  am_missing: boolean;
  l2_p: number | null;
  l2_missing: boolean | null;
  l2_model: string | null;
  l2_reason: string | null;
  l3_available: boolean;
  l3_reason: string | null;
  scores: { l1: ScoreCell; am: ScoreCell; l2: ScoreCell; l3: ScoreCell };
  clinvar_summary: string | null;
  gnomad_af: number | null;
  structure_summary: string | null;
  candidates?: Array<{ query?: string; gene?: string }> | null;
  error: string | null;
  disclaimer: string;
  model_domain?: string | null;
};

export type HonestyReport = {
  n: number;
  byStatus: Record<AnnStatus, number>;
  missingAm: string[];
  noStructure: string[];
  noAtlas: string[];
  highScoreConflict: string[];
};

const EMPTY_STATUS: Record<AnnStatus, number> = {
  ok: 0,
  partial: 0,
  missing: 0,
  unsupported: 0,
  ambiguous: 0,
};

export function honestyReport(rows: LabRow[]): HonestyReport {
  const byStatus = { ...EMPTY_STATUS };
  const missingAm: string[] = [];
  const noStructure: string[] = [];
  const noAtlas: string[] = [];
  const highScoreConflict: string[] = [];
  for (const row of rows) {
    byStatus[row.status] += 1;
    const scored = row.status === "ok" || row.status === "partial";
    if (scored && !row.scores.am.available) missingAm.push(row.query);
    if (scored && !row.structure_summary) noStructure.push(row.query);
    if (row.model_domain === "panel" || (scored && !row.detail_href)) noAtlas.push(row.query);
    const cv = row.clinvar_summary || "";
    if (/冲突|conflict/i.test(cv) && row.scores.l1.available && row.scores.am.available) {
      highScoreConflict.push(row.query);
    }
  }
  return { n: rows.length, byStatus, missingAm, noStructure, noAtlas, highScoreConflict };
}

export type AnnotatePayload = {
  schema: string;
  release: string;
  disclaimer: string;
  n: number;
  rows: LabRow[];
  scope?: string;
};

export type ParseItem = { input_id?: string; query: string };

function splitCsvLine(line: string, delimiter: string): string[] {
  const out: string[] = [];
  let cur = "";
  let quoted = false;
  for (let i = 0; i < line.length; i++) {
    const ch = line[i];
    if (quoted) {
      if (ch === '"' && line[i + 1] === '"') {
        cur += '"';
        i++;
      } else if (ch === '"') {
        quoted = false;
      } else {
        cur += ch;
      }
    } else if (ch === '"') {
      quoted = true;
    } else if (ch === delimiter) {
      out.push(cur.trim());
      cur = "";
    } else {
      cur += ch;
    }
  }
  out.push(cur.trim());
  return out;
}

function delimiterOf(header: string): string | null {
  if (header.includes("\t")) return "\t";
  if (header.includes(",")) return ",";
  return null;
}

const AA3: Record<string, string> = {
  ALA: "A", ARG: "R", ASN: "N", ASP: "D", CYS: "C", GLN: "Q", GLU: "E",
  GLY: "G", HIS: "H", ILE: "I", LEU: "L", LYS: "K", MET: "M", PHE: "F",
  PRO: "P", SER: "S", THR: "T", TRP: "W", TYR: "Y", VAL: "V", TER: "*",
};

function looksLikeVcf(text: string): boolean {
  const head = text.trimStart();
  return head.startsWith("##fileformat=VCF") || head.startsWith("#CHROM") || head.slice(0, 4000).includes("\n#CHROM");
}

function looksLikeMaf(text: string): boolean {
  for (const line of text.split(/\r?\n/)) {
    if (!line.trim() || line.startsWith("#")) continue;
    const header = line.toLowerCase();
    return header.includes("hugo_symbol") && (header.includes("hgvsp") || header.includes("amino_acid") || header.includes("variant_classification"));
  }
  return false;
}

function nonMissenseLabel(consequence: string): string {
  const text = consequence.toLowerCase();
  if (text.includes("splice")) return "splice";
  if (text.includes("stop") || text.includes("nonsense")) return "nonsense";
  if (text.includes("frame")) return "frameshift";
  if (text.includes("insert") || text.includes("delet") || text.includes("indel")) return "indel";
  return "non_missense";
}

function aaToken(token: string): string | null {
  const t = token.trim();
  if (!t) return null;
  if (t === "*" || t.toUpperCase() === "TER") return "*";
  if (t.length === 1) return t.toUpperCase();
  return AA3[t.toUpperCase()] || null;
}

function fromHgvsP(raw: string): string | null {
  const m = /(?:p\.)?\(?([A-Za-z]{3}|[A-Z*])(\d+)([A-Za-z]{3}|[A-Z*]|\*|fs)\)?/i.exec(raw.replace(/\s/g, ""));
  if (!m || m[3].toLowerCase() === "fs") return null;
  const r = aaToken(m[1]);
  const a = aaToken(m[3]);
  if (!r || !a) return null;
  return `${r}${m[2]}${a}`;
}

function csqFormat(meta: string[]): string[] | null {
  for (const line of meta) {
    if (!line.includes("ID=CSQ") && !line.includes("ID=ANN")) continue;
    const m = /Format: ([^>"]+)/.exec(line);
    if (m) return m[1].split("|").map((x) => x.trim());
  }
  return null;
}

function csqRecords(info: string, fmt: string[] | null): Array<Record<string, string>> {
  const key = info.includes("CSQ=") ? "CSQ=" : info.includes("ANN=") ? "ANN=" : "";
  if (!key) return [];
  const blob = info.split(key, 2)[1]?.split(";", 1)[0] || "";
  const out: Array<Record<string, string>> = [];
  for (const rec of blob.split(",")) {
    const parts = rec.split("|");
    let fields: Record<string, string> = {};
    if (fmt?.length) {
      fmt.forEach((name, i) => {
        fields[name] = parts[i] || "";
      });
    } else if (parts.length >= 12) {
      fields = {
        Allele: parts[0] || "",
        Consequence: parts[1] || "",
        SYMBOL: parts[3] || "",
        HGVSp: key === "CSQ=" ? parts[11] || "" : parts[10] || "",
      };
    } else {
      continue;
    }
    if (!fields.Consequence && !fields.Annotation) fields.Consequence = parts[1] || "";
    out.push(fields);
  }
  return out;
}

export function parseVcfText(text: string): ParseItem[] {
  const lines = text.replace(/^\uFEFF/, "").split(/\r?\n/);
  const meta = lines.filter((ln) => ln.startsWith("##"));
  const fmt = csqFormat(meta);
  const body = lines.filter((ln) => ln && !ln.startsWith("##"));
  if (!body.length) return [];
  const header = body[0];
  const rows = header.startsWith("#CHROM") || header.startsWith("CHROM") ? body.slice(1) : body;
  const out: ParseItem[] = [];
  rows.forEach((line, i) => {
    const cols = line.includes("\t") ? line.split("\t") : line.split(/\s+/);
    if (cols.length < 5) {
      out.push({ input_id: `vcf-${i + 1}`, query: line.trim() || `unparsed-row-${i + 1}` });
      return;
    }
    const [chromRaw, pos, vid, ref, altBlob] = cols;
    const info = cols[7] || "";
    const ident = !vid || vid === "." ? `vcf-${i + 1}` : vid;
    const alts = altBlob.split(",").filter(Boolean);
    const records = csqRecords(info, fmt);
    alts.forEach((alt, j) => {
      const rid = alts.length > 1 ? `${ident}/alt${j + 1}` : ident;
      const alleleCsq = records.filter((rec) => !rec.Allele || rec.Allele === alt || rec.Allele.toUpperCase() === alt.toUpperCase());
      const use = alleleCsq.length ? alleleCsq : records;
      let mapped: string | null = null;
      let other: string | null = null;
      for (const rec of use) {
        const consequence = rec.Consequence || rec.Annotation || "";
        const symbol = rec.SYMBOL || rec.Gene_Name || "";
        const hgvsP = rec.HGVSp || rec["HGVS.p"] || "";
        if (consequence.toLowerCase().includes("missense")) {
          const mut = fromHgvsP(hgvsP);
          if (/^[A-Z][A-Z0-9-]+$/.test(symbol) && mut) {
            mapped = `${symbol} ${mut}`;
            break;
          }
        } else if (consequence) {
          other = nonMissenseLabel(consequence);
        }
      }
      if (mapped) {
        out.push({ input_id: rid, query: mapped });
        return;
      }
      if (other) {
        out.push({ input_id: rid, query: `UNSUPPORTED ${other} ${chromRaw}:${pos} ${ref}>${alt}` });
        return;
      }
      const chrom = chromRaw.replace(/chr/gi, "");
      if (ref.length === 1 && alt.length === 1 && /[A-Za-z]/.test(ref) && /[A-Za-z]/.test(alt)) {
        out.push({ input_id: rid, query: `chr${chrom}:${pos}${ref[0]}>${alt[0]}` });
      } else {
        out.push({ input_id: rid, query: `UNSUPPORTED ${chrom}:${pos} ${ref}>${alt}` });
      }
    });
  });
  return out;
}

export function parseMafText(text: string): ParseItem[] {
  const lines = text.replace(/^\uFEFF/, "").split(/\r?\n/).filter((ln) => ln.trim() && !ln.startsWith("#"));
  if (!lines.length) return [];
  const header = lines[0];
  const delim = header.includes("\t") ? "\t" : ",";
  const keys = splitCsvLine(header, delim).map((k) => k.trim().toLowerCase());
  const out: ParseItem[] = [];
  lines.slice(1).forEach((line, i) => {
    const cols = splitCsvLine(line, delim);
    const rec: Record<string, string> = {};
    keys.forEach((k, idx) => {
      rec[k] = (cols[idx] || "").trim();
    });
    const gene = rec.hugo_symbol || rec.gene || "";
    const klass = (rec.variant_classification || rec.consequence || "").toLowerCase();
    const ident = rec.tumor_sample_barcode || rec.input_id || `maf-${i + 1}`;
    const hgvs = rec.hgvsp_short || rec.hgvsp || rec.amino_acid_change || "";
    const vtype = (rec.variant_type || "").toUpperCase();
    if (!klass.includes("missense") && vtype && vtype !== "SNP" && vtype !== "SNV") {
      out.push({ input_id: ident, query: `UNSUPPORTED ${klass || vtype} ${gene} ${hgvs}`.trim() });
      return;
    }
    if (!klass.includes("missense") && klass && ["frame", "splice", "nonsense", "stop", "insert", "delet", "silent", "utr", "intron"].some((x) => klass.includes(x))) {
      out.push({ input_id: ident, query: `UNSUPPORTED ${klass} ${gene} ${hgvs}`.trim() });
      return;
    }
    const mut = hgvs ? fromHgvsP(hgvs) : null;
    if (/^[A-Z][A-Z0-9-]+$/.test(gene) && mut) {
      out.push({ input_id: ident, query: `${gene} ${mut}` });
      return;
    }
    out.push({ input_id: ident, query: `UNSUPPORTED maf-row ${gene} ${hgvs || vtype}`.trim() });
  });
  return out;
}

export function parseBatchText(text: string): ParseItem[] {
  const raw = text.replace(/^\uFEFF/, "");
  const trimmed = raw.trim();
  if (!trimmed) return [];
  if (looksLikeVcf(raw)) return parseVcfText(raw);
  if (looksLikeMaf(raw)) return parseMafText(raw);
  if (trimmed.startsWith("{") || trimmed.startsWith("[")) {
    try {
      const payload = JSON.parse(trimmed) as unknown;
      if (Array.isArray(payload)) {
        const out: ParseItem[] = [];
        payload.forEach((item, i) => {
          if (typeof item === "string") {
            const query = item.trim();
            if (query) out.push({ input_id: `row-${i + 1}`, query });
            return;
          }
          if (item && typeof item === "object") {
            const rec = item as { query?: string; q?: string; input_id?: string; id?: string };
            const query = String(rec.query || rec.q || "").trim();
            if (query) out.push({ input_id: String(rec.input_id || rec.id || `row-${i + 1}`), query });
          }
        });
        return out;
      }
      if (payload && typeof payload === "object") {
        const obj = payload as { queries?: unknown; rows?: unknown };
        if (Array.isArray(obj.rows)) return parseBatchText(JSON.stringify(obj.rows));
        if (Array.isArray(obj.queries)) return parseBatchText(JSON.stringify(obj.queries));
      }
    } catch {
      /* fall through to line parse */
    }
  }
  const lines = raw.split(/\r?\n/).map((l) => l.trim()).filter((l) => l && !l.startsWith("#"));
  if (!lines.length) return [];
  const delim = delimiterOf(lines[0]);
  if (delim) {
    const header = splitCsvLine(lines[0], delim).map((h) => h.trim().toLowerCase());
    const hasQuery = header.includes("query");
    const geneIdx = header.indexOf("gene");
    const refIdx = header.indexOf("aa_ref") >= 0 ? header.indexOf("aa_ref") : header.indexOf("ref");
    const posIdx = header.indexOf("aa_pos") >= 0 ? header.indexOf("aa_pos") : header.indexOf("pos");
    const altIdx = header.indexOf("aa_alt") >= 0 ? header.indexOf("aa_alt") : header.indexOf("alt");
    const idIdx = header.indexOf("input_id") >= 0 ? header.indexOf("input_id") : header.indexOf("id");
    const queryIdx = header.indexOf("query");
    const looksHeader = hasQuery || (geneIdx >= 0 && refIdx >= 0 && posIdx >= 0 && altIdx >= 0);
    if (looksHeader) {
      const out: ParseItem[] = [];
      lines.slice(1).forEach((line, i) => {
        const cols = splitCsvLine(line, delim);
        const ident = idIdx >= 0 ? cols[idIdx] : "";
        let query = "";
        if (queryIdx >= 0) query = cols[queryIdx] || "";
        else if (geneIdx >= 0 && refIdx >= 0 && posIdx >= 0 && altIdx >= 0) {
          const gene = cols[geneIdx];
          const ref = cols[refIdx];
          const pos = cols[posIdx];
          const alt = cols[altIdx];
          if (gene && ref && pos && alt) query = `${gene} ${ref}${pos}${alt}`;
        }
        query = query.trim();
        if (query) out.push({ input_id: ident || `row-${i + 1}`, query });
      });
      return out;
    }
  }
  return lines.map((query, i) => ({ input_id: `row-${i + 1}`, query }));
}

function cell(value: number | null | undefined, available: boolean, model?: string | null, reason?: string | null): ScoreCell {
  return {
    value: available && value != null ? value : null,
    available,
    ...(model ? { model } : {}),
    ...(!available ? { reason: reason || "missing" } : {}),
  };
}

function clinvarSummary(q: QueryRecord): string | null {
  const rows = q.clinvar_at_site || [];
  if (!rows.length) return null;
  const label = rows[0]?.clnsig || rows[0]?.clinvar_id;
  if (!label) return `${rows.length} ClinVar`;
  return rows.length === 1 ? String(label) : `${label} (+${rows.length - 1})`;
}

function gnomadAf(q: QueryRecord): number | null {
  const block = q.gnomad_at_site;
  if (!block) return null;
  const chosen = block.chosen;
  const counts = chosen === "exome" || chosen === "genome" ? block[chosen] : null;
  const af = counts?.af;
  return typeof af === "number" ? af : null;
}

function packRow(partial: Omit<LabRow, "schema" | "disclaimer" | "l1_p" | "l1_missing" | "l1_model" | "l1_reason" | "am_p" | "am_missing" | "l2_p" | "l2_missing" | "l2_model" | "l2_reason" | "l3_available" | "l3_reason">): LabRow {
  const l1 = partial.scores.l1;
  const am = partial.scores.am;
  const l2 = partial.scores.l2;
  const l3 = partial.scores.l3;
  return {
    schema: ANNOTATION_SCHEMA,
    disclaimer: ANNOTATION_DISCLAIMER,
    l1_p: l1.value,
    l1_missing: l1.available ? false : true,
    l1_model: l1.model ?? null,
    l1_reason: l1.available ? null : l1.reason ?? null,
    am_p: am.value,
    am_missing: !am.available,
    l2_p: l2.value,
    l2_missing: l2.available ? false : true,
    l2_model: l2.model ?? null,
    l2_reason: l2.available ? null : l2.reason ?? null,
    l3_available: l3.available,
    l3_reason: l3.available ? null : l3.reason ?? null,
    ...partial,
  };
}

function unsupportedRow(item: ParseItem, index: number, reason: string): LabRow {
  const empty = cell(null, false, null, reason);
  return packRow({
    input_id: item.input_id || `row-${index}`,
    query: item.query,
    status: "unsupported",
    lookup_status: "not_in_demo",
    reason,
    gene: null,
    mutation: null,
    protein_pos: null,
    aa_ref: null,
    aa_alt: null,
    transcript: null,
    catalog_hit: false,
    detail_href: null,
    scores: { l1: empty, am: empty, l2: empty, l3: empty },
    clinvar_summary: null,
    gnomad_af: null,
    structure_summary: null,
    error: reason,
  });
}

async function scoreFiles(gene: string): Promise<{ l1: L1ScoreFile | null; l2: L2ScoreFile | null }> {
  const [l1, l2] = await Promise.all([
    loadJson<L1ScoreFile>(`demo-data/scores/l1_${gene}.json`).catch(() => null),
    loadJson<L2ScoreFile>(`demo-data/scores/l2_${gene}.json`).catch(() => null),
  ]);
  return { l1, l2 };
}

function fromCatalog(item: ParseItem, index: number, q: QueryRecord, l1File: L1ScoreFile | null, l2File: L2ScoreFile | null): LabRow {
  const mut = mutationOf(q);
  const pos = q.parsed.aa_pos;
  const ref = q.parsed.aa_ref;
  const alt = q.parsed.aa_alt;
  const l1Hit = l1File?.cells.find((c) => c.pos === pos && c.wt === ref && c.alt === alt);
  const l2Hit = pos != null ? l2File?.residues.find((r) => r.pos === pos) : undefined;
  const l2Missing = pos != null && (l2File?.missing || []).includes(pos);
  const amVal = q.alphamissense_at_site?.found ? q.alphamissense_at_site.am_pathogenicity ?? null : null;
  const l1 = l1Hit && l1Hit.p_gbdt != null
    ? cell(l1Hit.p_gbdt, true, l1File?.model_version)
    : cell(null, false, l1File?.model_version, l1File ? "this missense is not in the precomputed L1 table" : "no L1 score file for this gene");
  const l2 = !l2Missing && l2Hit && l2Hit.p_gbdt != null
    ? cell(l2Hit.p_gbdt, true, l2File?.model_version)
    : cell(null, false, l2File?.model_version, l2File ? "this residue is not in the precomputed L2 table" : "no L2 score file for this gene");
  const am = amVal != null
    ? cell(amVal, true)
    : cell(null, false, null, "AlphaMissense not recorded for this substitution");
  const l3 = cell(null, false, null, "open the variant page for ChEMBL pairs");
  const missing = [!l1.available && "l1", !am.available && "am", !l2.available && "l2"].filter(Boolean) as string[];
  const status: AnnStatus = missing.length ? "partial" : "ok";
  return packRow({
    input_id: item.input_id || `row-${index}`,
    query: item.query,
    status,
    lookup_status: "resolved",
    reason: missing.length ? `missing ${missing.join(", ")}` : null,
    gene: q.gene,
    mutation: mut || null,
    protein_pos: pos,
    aa_ref: ref,
    aa_alt: alt,
    transcript: q.active_transcript_id,
    catalog_hit: true,
    detail_href: mut ? `#/v/${q.gene}/${mut}` : null,
    scores: { l1, am, l2, l3 },
    clinvar_summary: clinvarSummary(q),
    gnomad_af: gnomadAf(q),
    structure_summary: q.coord_lock?.structure ?? null,
    error: null,
    model_domain: "demo",
  });
}

/** Why a row could not be placed, in words a reader can act on. */
export function placeReason(res: Extract<Resolution, { ok: false }>): string {
  const g = res.gene?.symbol ?? "this gene";
  if (res.reason === "wrong-wt") return `${g} has ${res.expectedWt} at position ${res.pos}; check the wild-type letter or isoform`;
  if (res.reason === "out-of-range") return `position ${res.pos} is outside ${g} (${res.gene?.length} aa)`;
  if (res.reason === "same-aa") return "no amino-acid change";
  if (res.reason === "no-sequence") return `no reference sequence recorded for ${g}`;
  if (res.reason === "no-gene") return "gene is not among the 18 on this site";
  return "not a missense substitution";
}

/** A row without a full record: read what the gene bundle and score tables hold. */
export function fromBundle(
  item: ParseItem,
  index: number,
  res: Extract<Resolution, { ok: true }>,
  gene: GeneBundle | null,
  l1File: L1ScoreFile | null,
  l2File: L2ScoreFile | null,
): LabRow {
  const rec = deriveRecord(gene, l1File, l2File, res);
  const l1 = rec?.l1 != null
    ? cell(rec.l1, true, l1File?.model_version)
    : cell(null, false, l1File?.model_version, l1File ? "this missense is not in the precomputed L1 table" : "no L1 score file for this gene");
  const l2 = rec?.l2 != null
    ? cell(rec.l2, true, l2File?.model_version)
    : cell(null, false, l2File?.model_version, l2File ? "this residue is not in the precomputed L2 table" : "no L2 score file for this gene");
  const am = rec?.am != null
    ? cell(rec.am, true)
    : cell(null, false, null, "AlphaMissense not recorded for this substitution");
  const l3 = cell(null, false, null, "ChEMBL pairs are recorded only for full records");
  const missing = [!l1.available && "l1", !am.available && "am", !l2.available && "l2"].filter(Boolean) as string[];
  const af = gene?.structure?.alphafold;
  return packRow({
    input_id: item.input_id || `row-${index}`,
    query: item.query,
    status: missing.length ? "partial" : "ok",
    lookup_status: "resolved",
    reason: missing.length ? `missing ${missing.join(", ")}` : null,
    gene: res.gene.symbol,
    mutation: res.mutation,
    protein_pos: res.pos,
    aa_ref: res.wt,
    aa_alt: res.alt,
    transcript: rec?.transcript ?? null,
    catalog_hit: false,
    detail_href: `#/v/${res.gene.symbol}/${res.mutation}`,
    scores: { l1, am, l2, l3 },
    clinvar_summary: rec?.clinvarExact?.clnsig ?? null,
    gnomad_af: null,
    structure_summary: af?.ok === true && rec?.uniprot ? `AF-${rec.uniprot}-F1 res ${res.pos}` : null,
    error: null,
    model_domain: "demo",
  });
}

function matchCatalog(query: string, queries: QueryRecord[]): QueryRecord[] {
  const text = query.trim();
  if (!text) return [];
  const exact = queries.filter((q) => q.query.toLowerCase() === text.toLowerCase());
  if (exact.length) return exact;
  const parsed = parseInput(text);
  if (parsed.gene && parsed.mut) {
    const hit = findQuery(queries, parsed.gene, parsed.mut);
    return hit ? [hit] : [];
  }
  const hits = searchQueries(text, queries).filter((h) => h.score >= 90);
  const best = hits[0]?.score ?? 0;
  return hits.filter((h) => h.score === best).map((h) => h.query);
}

export async function annotateStatic(
  items: ParseItem[],
  queries: QueryRecord[],
  lookup: LookupFile | null = null,
): Promise<AnnotatePayload> {
  const geneSet = new Set<string>();
  const bundleSet = new Set<string>();
  const placed = new Map<number, Resolution>();
  const matched: Array<{ item: ParseItem; index: number; hits: QueryRecord[] }> = items.map((item, i) => {
    const records = matchCatalog(item.query, queries);
    if (records.length === 1) geneSet.add(records[0].gene);
    const parsed = records.length || !lookup ? null : parseInput(item.query);
    if (parsed?.gene && parsed.mut) {
      const res = resolveMutation(lookup, parsed.gene, parsed.mut);
      placed.set(i + 1, res);
      if (res.ok) {
        geneSet.add(res.gene.symbol);
        bundleSet.add(res.gene.symbol);
      }
    }
    return { item, index: i + 1, hits: records };
  });
  const files = new Map<string, { l1: L1ScoreFile | null; l2: L2ScoreFile | null }>();
  const bundles = new Map<string, GeneBundle | null>();
  await Promise.all([
    ...[...geneSet].map(async (gene) => {
      files.set(gene, await scoreFiles(gene));
    }),
    ...[...bundleSet].map(async (gene) => {
      bundles.set(gene, await loadJson<GeneBundle>(`demo-data/genes/${gene}.json`).catch(() => null));
    }),
  ]);
  const rows = matched.map(({ item, index, hits }) => {
    if (hits.length > 1) {
      const empty = cell(null, false, null, "multiple demo records match");
      return packRow({
        input_id: item.input_id || `row-${index}`,
        query: item.query,
        status: "ambiguous",
        lookup_status: "ambiguous",
        reason: "multiple demo records match; pick one candidate",
        gene: hits[0]?.gene ?? null,
        mutation: null,
        protein_pos: null,
        aa_ref: null,
        aa_alt: null,
        transcript: null,
        catalog_hit: false,
        detail_href: null,
        scores: { l1: empty, am: empty, l2: empty, l3: empty },
        clinvar_summary: null,
        gnomad_af: null,
        structure_summary: null,
        candidates: hits.map((h) => ({ query: h.query, gene: h.gene })),
        error: null,
      });
    }
    if (hits.length === 1) {
      const q = hits[0];
      const pack = files.get(q.gene) || { l1: null, l2: null };
      return fromCatalog(item, index, q, pack.l1, pack.l2);
    }
    const res = placed.get(index);
    if (res?.ok) {
      const pack = files.get(res.gene.symbol) || { l1: null, l2: null };
      return fromBundle(item, index, res, bundles.get(res.gene.symbol) ?? null, pack.l1, pack.l2);
    }
    return unsupportedRow(
      item,
      index,
      res ? placeReason(res) : "write it as gene plus substitution, e.g. BRAF V600K; HGVS c., ClinVar ids and coordinates match only the 26 full records",
    );
  });
  return {
    schema: ANNOTATION_SCHEMA,
    release: ANNOTATION_RELEASE,
    disclaimer: ANNOTATION_DISCLAIMER,
    n: rows.length,
    rows,
  };
}

const CSV_FIELDS = [
  "input_id",
  "query",
  "status",
  "reason",
  "gene",
  "mutation",
  "l1_p",
  "am_p",
  "l2_p",
  "l3_available",
  "clinvar_summary",
  "gnomad_af",
  "structure_summary",
  "catalog_hit",
  "detail_href",
  "release",
  "disclaimer",
] as const;

function csvEscape(value: unknown): string {
  if (value === null || value === undefined) return "";
  const text = String(value);
  if (/[",\n]/.test(text)) return `"${text.replaceAll('"', '""')}"`;
  return text;
}

export function payloadCsv(payload: AnnotatePayload): string {
  const lines = [CSV_FIELDS.join(",")];
  for (const row of payload.rows) {
    const rec = row as unknown as Record<string, unknown>;
    lines.push(
      CSV_FIELDS.map((key) => {
        if (key === "release") return csvEscape(payload.release);
        if (key === "disclaimer") return csvEscape(payload.disclaimer);
        return csvEscape(rec[key]);
      }).join(","),
    );
  }
  return `${lines.join("\n")}\n`;
}

export function payloadJson(payload: AnnotatePayload): string {
  return `${JSON.stringify(payload, null, 2)}\n`;
}

export function scoreText(cell: ScoreCell): string {
  if (!cell.available || cell.value == null) return "—";
  return fmt(cell.value);
}
