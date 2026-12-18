import { aa3to1 } from "./format";
import type { DemoIndex, QueryRecord } from "./types";

export type SearchHit = { query: QueryRecord; score: number; reason: string };

export function mutationOf(q: QueryRecord): string {
  const c = activeConsequence(q);
  if (c?.aa_ref && c.aa_alt && c.protein_pos) return `${c.aa_ref}${c.protein_pos}${c.aa_alt}`;
  const p = q.parsed;
  if (p.aa_ref && p.aa_alt && p.aa_pos) return `${p.aa_ref}${p.aa_pos}${p.aa_alt}`;
  return "";
}

export function activeConsequence(q: QueryRecord, transcriptId?: string | null) {
  if (transcriptId) return q.consequences.find((c) => c.transcript_id === transcriptId) ?? null;
  return (
    q.consequences.find((c) => c.is_mane) ??
    q.consequences.find((c) => c.transcript_id === q.active_transcript_id) ??
    q.consequences[0] ??
    null
  );
}

export function findQuery(queries: QueryRecord[], gene: string, mut: string): QueryRecord | null {
  const g = gene.toUpperCase();
  const m = mut.toUpperCase();
  return (
    queries.find((q) => q.gene?.toUpperCase() === g && mutationOf(q).toUpperCase() === m) ??
    queries.find((q) => q.gene?.toUpperCase() === g && q.query.toUpperCase().endsWith(` ${m}`)) ??
    null
  );
}

type ParsedInput = {
  gene: string | null;
  mut: string | null;
  hgvsC: string | null;
  hgvsP: string | null;
  rsid: string | null;
  clinvar: string | null;
  chrom: string | null;
  pos: number | null;
  ref: string | null;
  alt: string | null;
};

export function parseInput(raw: string): ParsedInput {
  const out: ParsedInput = {
    gene: null, mut: null, hgvsC: null, hgvsP: null, rsid: null, clinvar: null,
    chrom: null, pos: null, ref: null, alt: null,
  };
  let text = raw.trim();
  if (!text) return out;

  const rs = text.match(/\brs\d+\b/i);
  if (rs) out.rsid = rs[0].toLowerCase();

  // HGVS c. (optionally prefixed by a transcript)
  const c = text.match(/(?:([A-Z]{2,}[A-Z0-9]*)\s*)?(?:[A-Z0-9.]*:)?c\.([0-9]+[+*-]?[0-9]*)\s*([ACGT])>([ACGT])/i);
  if (c) {
    out.hgvsC = `c.${c[2]}${c[3].toUpperCase()}>${c[4].toUpperCase()}`;
    if (c[1]) out.gene = c[1].toUpperCase();
  }

  // HGVS p.Val600Glu / p.V600E
  const p = text.match(/(?:([A-Z]{2,}[A-Z0-9]*)\s*)?(?:[A-Z0-9.]*:)?p\.\(?([A-Za-z]{3}|[A-Z*])([0-9]+)([A-Za-z]{3}|[A-Z*])\)?/);
  if (p) {
    const ref = aa3to1(p[2]);
    const alt = aa3to1(p[4]);
    if (ref && alt) {
      out.mut = `${ref}${p[3]}${alt}`;
      if (p[1]) out.gene = p[1].toUpperCase();
    }
  }

  // gnomAD variant_id: 7-140753336-A-T
  const gnomadId = text.match(/^(?:chr)?(\d{1,2}|X|Y|M|MT)-(\d+)-([ACGT]+)-([ACGT]+)$/i);
  if (gnomadId) {
    out.chrom = gnomadId[1].toUpperCase() === "MT" ? "M" : gnomadId[1].toUpperCase();
    out.pos = Number(gnomadId[2]);
    out.ref = gnomadId[3].toUpperCase();
    out.alt = gnomadId[4].toUpperCase();
  }

  // Coordinate: 7:140753336 A>T / chr7:140753336-140753337
  const coord = text.match(/(?:chr)?([0-9XYM]{1,2})\s*:\s*([0-9,]+)(?:\s*[-–]\s*[0-9,]+)?(?:\s+([ACGT]+)\s*>\s*([ACGT]+))?/i);
  if (coord && out.pos === null) {
    out.chrom = coord[1].toUpperCase();
    out.pos = Number(coord[2].replaceAll(",", ""));
    out.ref = coord[3]?.toUpperCase() ?? null;
    out.alt = coord[4]?.toUpperCase() ?? null;
  }

  const vcv = text.match(/\bVCV0*([0-9]{4,9})\b/i);
  const clinvarWord = text.match(/\bclinvar[:\s#]*0*([0-9]{4,9})\b/i);
  const bareCv = text.match(/^(?:VCV)?0*([0-9]{4,7})$/i);
  if (vcv) out.clinvar = vcv[1];
  else if (clinvarWord) out.clinvar = clinvarWord[1];
  else if (bareCv && !out.pos) out.clinvar = bareCv[1];

  // Gene + one-letter mutation, e.g. BRAF V600E / BRAF:V600E
  const ga = text.match(/\b([A-Z][A-Z0-9-]{1,9})\s*[:\s]\s*(?:p\.)?([A-Z*])([0-9]{1,5})([A-Z*])\b/i);
  if (ga) {
    out.gene = ga[1].toUpperCase();
    out.mut = `${ga[2].toUpperCase()}${ga[3]}${ga[4].toUpperCase()}`;
  } else if (!out.gene) {
    // Gene alone (but not a coordinate like 7:...)
    const g = text.match(/^([A-Z][A-Z0-9-]{1,9})$/i);
    if (g) out.gene = g[1].toUpperCase();
  }

  if (!out.mut) {
    // Bare V600E
    const m = text.match(/\b([A-Z*])([0-9]{1,5})([A-Z*])\b/);
    if (m) out.mut = `${m[1]}${m[2]}${m[3]}`;
  }
  return out;
}

export function searchQueries(raw: string, queries: QueryRecord[]): SearchHit[] {
  const parsed = parseInput(raw);
  const text = raw.trim().toUpperCase();
  if (!text) return [];
  const hits = new Map<string, SearchHit>();
  const add = (q: QueryRecord, score: number, reason: string) => {
    const key = q.query;
    const prev = hits.get(key);
    if (!prev || prev.score < score) hits.set(key, { query: q, score, reason });
  };

  for (const q of queries) {
    const gene = q.gene?.toUpperCase() ?? "";
    const mut = mutationOf(q).toUpperCase();
    let score = 0;
    let reason = "";

    if (q.query.toUpperCase() === text) {
      score = 100;
      reason = "exact";
    }
    if (parsed.gene && gene === parsed.gene && !parsed.mut) {
      score = Math.max(score, 60);
      reason = reason || "gene";
    }
    if (parsed.mut && mut === parsed.mut) {
      score += 35;
      reason = "mutation";
    }
    if (parsed.hgvsC) {
      for (const c of q.consequences) {
        if (c.hgvs_c && c.hgvs_c.toUpperCase().includes(parsed.hgvsC.toUpperCase())) {
          score = Math.max(score, 90);
          reason = "hgvs_c";
        }
      }
    }
    if (parsed.hgvsP) {
      for (const c of q.consequences) {
        if (c.hgvs_p && c.hgvs_p.toUpperCase() === parsed.hgvsP.toUpperCase()) {
          score = Math.max(score, 85);
          reason = "hgvs_p";
        }
      }
    }
    if (parsed.clinvar) {
      const want = parsed.clinvar.replace(/^0+/, "");
      for (const cv of q.clinvar_at_site ?? []) {
        const got = String(cv.clinvar_id ?? "").replace(/^0+/, "");
        if (got && got === want) {
          score = Math.max(score, 95);
          reason = "clinvar";
        }
      }
    }
    const gnomadId = (q.gnomad_at_site?.variant_id ?? "").toUpperCase();
    if (parsed.rsid) {
      if (q.parsed.rsid?.toLowerCase() === parsed.rsid) {
        score = Math.max(score, 95);
        reason = "rsid";
      }
      if (gnomadId && gnomadId.toLowerCase() === parsed.rsid) {
        score = Math.max(score, 95);
        reason = "gnomad_rsid";
      }
    }
    if (gnomadId && (gnomadId === text || `CHR${gnomadId}` === text)) {
      score = Math.max(score, 94);
      reason = reason || "gnomad_id";
    }
    if (parsed.chrom && parsed.pos) {
      for (const c of q.consequences) {
        const sameChrom = c.chrom?.replace(/^chr/i, "").toUpperCase() === parsed.chrom;
        if (sameChrom && c.pos === parsed.pos) {
          if (!parsed.ref || (c.ref === parsed.ref && c.alt === parsed.alt)) {
            score = Math.max(score, 92);
            reason = "coordinate";
          }
        }
        if (parsed.ref && parsed.alt) {
          const built = `${parsed.chrom}-${parsed.pos}-${parsed.ref}-${parsed.alt}`;
          if (gnomadId === built) {
            score = Math.max(score, 94);
            reason = "gnomad_id";
          }
        }
      }
      for (const cv of q.clinvar_at_site ?? []) {
        if (cv.pos === parsed.pos && (!parsed.ref || cv.ref === parsed.ref)) {
          score = Math.max(score, 90);
          reason = "clinvar_coordinate";
        }
      }
    }
    if (score > 0) add(q, score, reason);
  }

  return [...hits.values()].sort((a, b) => b.score - a.score || a.query.gene.localeCompare(b.query.gene));
}

export function queryHref(q: QueryRecord, transcriptId?: string | null): string {
  const t = transcriptId ? `?t=${encodeURIComponent(transcriptId)}` : "";
  return `#/v/${encodeURIComponent(q.gene)}/${encodeURIComponent(mutationOf(q))}${t}`;
}

export function geneQueries(queries: QueryRecord[], symbol: string): QueryRecord[] {
  return queries.filter((q) => q.gene?.toUpperCase() === symbol.toUpperCase());
}

export function isGeneOnlyQuery(raw: string): boolean {
  const p = parseInput(raw);
  return !!(p.gene && !p.mut && !p.rsid && !p.clinvar && !p.hgvsC && !p.hgvsP && p.pos == null);
}

/** Path for navigate(); gene-only goes to the gene page, not a random single variant. */
export function searchDestination(raw: string, queries: QueryRecord[], genes: string[]): string {
  const q = raw.trim();
  if (!q) return "/search";
  const parsed = parseInput(q);
  if (isGeneOnlyQuery(q) && parsed.gene) {
    if (genes.some((g) => g.toUpperCase() === parsed.gene)) return `/gene/${parsed.gene}`;
  }
  const hits = searchQueries(q, queries);
  if (hits.length === 1) {
    const href = queryHref(hits[0].query);
    return href.startsWith("#") ? href.slice(1) : href;
  }
  return `/search?q=${encodeURIComponent(q)}`;
}

export function comparePartner(gene: string, mut: string, queries: QueryRecord[] = []): { gene: string; mut: string } {
  const selfGene = gene.toUpperCase();
  const selfMut = mut.toUpperCase();
  const same = queries.filter((q) => q.gene?.toUpperCase() === selfGene && mutationOf(q).toUpperCase() !== selfMut);
  if (same[0]) return { gene: same[0].gene, mut: mutationOf(same[0]) };
  if (`${selfGene}:${selfMut}` === "BRAF:V600E") return { gene: "EGFR", mut: "T790M" };
  return { gene: "BRAF", mut: "V600E" };
}

export function humanStructureLock(value: string | null | undefined, missing: string, lang: "zh" | "en" = "zh"): string {
  if (!value) return missing;
  if (/pending/i.test(value)) return missing;
  const m = value.match(
    /^(AF-[A-Z0-9-]+)\s+res\s+(\d+)(?:\s+·\s+([0-9a-z]+)\s+([A-Z])(?:\s+auth\s+(\d+))?(?:\s+label\s+(\d+))?)?/i,
  );
  if (!m) return value;
  const [, af, res, pdb, chain, auth] = m;
  const pdbBit = pdb
    ? lang === "zh"
      ? ` · PDB ${pdb.toUpperCase()} 链 ${chain}${auth && auth !== res ? `（实验编号 ${auth}）` : ""}`
      : ` · PDB ${pdb.toUpperCase()} chain ${chain}${auth && auth !== res ? ` (auth ${auth})` : ""}`
    : "";
  return lang === "zh" ? `AlphaFold ${af} 残基 ${res}${pdbBit}` : `${af} residue ${res}${pdbBit}`;
}

/** Format examples taken from a real query record — never invented IDs. */
export function searchFormatHints(queries: QueryRecord[], gene?: string | null): string[] {
  const q =
    (gene ? queries.find((x) => x.gene === gene.toUpperCase()) : null) ??
    queries.find((x) => x.gene === "BRAF") ??
    queries[0];
  if (!q) return [];
  const c = activeConsequence(q);
  const out: string[] = [];
  if (q.gene && mutationOf(q)) out.push(`${q.gene} ${mutationOf(q)}`);
  if (c?.hgvs_c) out.push(c.hgvs_c);
  if (q.clinvar_at_site?.[0]?.clinvar_id) out.push(`ClinVar ${q.clinvar_at_site[0].clinvar_id}`);
  if (q.gnomad_at_site?.variant_id) out.push(q.gnomad_at_site.variant_id);
  if (c?.chrom && c.pos && c.ref && c.alt && c.pos > 0) out.push(`${c.chrom}:${c.pos} ${c.ref}>${c.alt}`);
  return out;
}

export function goldCases(index: DemoIndex | null): Array<{ gene: string; mut: string }> {
  if (!index) return [];
  return [
    { gene: "BRAF", mut: "V600E" },
    { gene: "EGFR", mut: "T790M" },
    { gene: "ABL1", mut: "T315I" },
  ];
}
