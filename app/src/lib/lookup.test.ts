import { describe, expect, it } from "vitest";
import fs from "node:fs";
import path from "node:path";
import { altsAt, countRanges, deriveRecord, geneOf, inRanges, resolveMutation, suggestAlts, type LookupFile } from "./lookup";
import type { GeneBundle, L1ScoreFile, L2ScoreFile } from "./types";

const demo = path.resolve(__dirname, "../../public/demo-data");
const lookup = JSON.parse(fs.readFileSync(path.join(demo, "lookup.json"), "utf8")) as LookupFile;

describe("lookup ranges", () => {
  it("covers positions inside a range and rejects the gap", () => {
    expect(inRanges([[1, 3], [7, 8]], 2)).toBe(true);
    expect(inRanges([[1, 3], [7, 8]], 5)).toBe(false);
    expect(inRanges([[4]], 4)).toBe(true);
    expect(countRanges([[1, 3], [7, 8]])).toBe(5);
  });
});

describe("resolveMutation", () => {
  it("accepts a real substitution on the bundled sequence", () => {
    const r = resolveMutation(lookup, "BRAF", "V600E");
    expect(r.ok).toBe(true);
    if (r.ok) {
      expect(r.pos).toBe(600);
      expect(r.wt).toBe("V");
      expect(r.alt).toBe("E");
    }
  });

  it("accepts a substitution that has no full demo record", () => {
    const r = resolveMutation(lookup, "BRAF", "V600K");
    expect(r.ok).toBe(true);
  });

  it("rejects a wrong wild-type letter instead of correcting it", () => {
    const r = resolveMutation(lookup, "BRAF", "A600E");
    expect(r.ok).toBe(false);
    if (!r.ok) {
      expect(r.reason).toBe("wrong-wt");
      expect(r.expectedWt).toBe("V");
    }
  });

  it("rejects a position past the end of the protein", () => {
    const r = resolveMutation(lookup, "BRAF", "V5000E");
    expect(r.ok).toBe(false);
    if (!r.ok) expect(r.reason).toBe("out-of-range");
  });

  it("rejects a synonymous change and an unknown gene", () => {
    expect(resolveMutation(lookup, "BRAF", "V600V").ok).toBe(false);
    expect(resolveMutation(lookup, "NOTAGENE", "V600E").ok).toBe(false);
  });

  it("tolerates the p. prefix and lower case", () => {
    expect(resolveMutation(lookup, "braf", "p.v600e").ok).toBe(true);
  });
});

describe("suggestAlts", () => {
  it("lists other substitutions at a residue and puts full records first", () => {
    const out = suggestAlts(lookup, "BRAF", 600, "V", new Set(["BRAF V600E"]));
    expect(out.length).toBeGreaterThan(1);
    expect(out[0].mutation).toBe("V600E");
    expect(out[0].full).toBe(true);
    expect(out.every((s) => s.wt === "V")).toBe(true);
    expect(out.some((s) => s.alt === "V")).toBe(false);
  });

  it("returns nothing when the stated wild type is wrong", () => {
    expect(suggestAlts(lookup, "BRAF", 600, "A", new Set())).toEqual([]);
  });
});

describe("deriveRecord", () => {
  const AA = "ACDEFGHIKLMNPQRSTVWY";
  const satRow = (value: number | null, klass: string | null) => {
    const scores = new Array(20).fill(null) as Array<number | null>;
    const classes = new Array(20).fill(null) as Array<string | null>;
    scores[AA.indexOf("E")] = value;
    classes[AA.indexOf("E")] = klass;
    return { scores, classes };
  };
  const blank = new Array(20).fill(null);
  const rows = new Array(766).fill(null).map(() => blank);
  const klasses = new Array(766).fill(null).map(() => blank);
  const hit = satRow(0.9927, "likely_pathogenic");
  rows[599] = hit.scores;
  klasses[599] = hit.classes;

  const gene = {
    symbol: "BRAF",
    uniprot: { accession: "P15056", length: 766, features: [{ type: "Domain", begin: 457, end: 717, description: "Protein kinase" }] },
    alphamissense: { saturation: { amino_acids: AA, scores: rows, classes: klasses } },
    clinvar: {
      lollipops: [
        { protein_pos: 600, aa_ref: "V", aa_alt: "E", clinvar_id: "13961", clnsig: "Conflicting", stars: 1 },
        { protein_pos: 600, aa_ref: "V", aa_alt: "K", clinvar_id: "99", clnsig: "Pathogenic", stars: 2 },
      ],
    },
    structure: {
      alphafold: { ok: true },
      experimental: { pdb_id: "1uwh", pockets: { pockets: [{ comp_id: "P16", residues: [{ uniprot_pos: 600 }] }] } },
    },
    active_transcript_id: "ENST00000646891",
  } as unknown as GeneBundle;

  const l1 = { model_version: "l1-evo-0.1", cells: [{ pos: 600, wt: "V", alt: "E", p_gbdt: 0.992106 }] } as unknown as L1ScoreFile;
  const l2 = { model_version: "l2-evo-0.3", residues: [{ pos: 600, p_gbdt: 0.597 }] } as unknown as L2ScoreFile;

  it("reads the scores the bundle holds", () => {
    const res = resolveMutation(lookup, "BRAF", "V600E");
    expect(res.ok).toBe(true);
    if (!res.ok) return;
    const d = deriveRecord(gene, l1, l2, res);
    expect(d?.l1).toBe(0.992106);
    expect(d?.l2).toBe(0.597);
    expect(d?.am).toBe(0.9927);
    expect(d?.amClass).toBe("likely_pathogenic");
  });

  it("leaves an unscored substitution null rather than zero", () => {
    const res = resolveMutation(lookup, "BRAF", "V600K");
    expect(res.ok).toBe(true);
    if (!res.ok) return;
    const d = deriveRecord(gene, l1, l2, res);
    expect(d?.l1).toBeNull();
    expect(d?.am).toBeNull();
    expect(d?.l2).toBe(0.597);
  });

  it("keeps every ClinVar row at the residue and marks the exact one", () => {
    const res = resolveMutation(lookup, "BRAF", "V600E");
    if (!res.ok) return;
    const d = deriveRecord(gene, l1, l2, res);
    expect(d?.clinvarAtResidue).toHaveLength(2);
    expect(d?.clinvarExact?.clinvar_id).toBe("13961");
    expect(d?.inExperimentalPocket).toBe(true);
    expect(d?.pocketLigands).toEqual(["P16"]);
    expect(d?.domain?.description).toBe("Protein kinase");
  });
});

describe("altsAt", () => {
  it("skips the wild type and reports missing scores as null", () => {
    const l1 = { cells: [{ pos: 600, alt: "E", p_gbdt: 0.99 }] } as unknown as L1ScoreFile;
    const out = altsAt(l1, 600, "V");
    expect(out).toHaveLength(19);
    expect(out.find((o) => o.alt === "E")?.l1).toBe(0.99);
    expect(out.find((o) => o.alt === "K")?.l1).toBeNull();
  });
});

describe("lookup file", () => {
  it("ships one entry per demo gene with a reference sequence", () => {
    expect(lookup.genes).toHaveLength(18);
    for (const g of lookup.genes) {
      expect(g.wt, g.symbol).toBeTruthy();
      expect(g.wt!.length, g.symbol).toBeGreaterThan(0);
    }
    expect(geneOf(lookup, "gba")?.symbol).toBe("GBA");
  });

  it("does not claim L1 coverage past what the score file holds", () => {
    const brca2 = geneOf(lookup, "BRCA2")!;
    expect(countRanges(brca2.l1_positions)).toBeLessThan(brca2.length);
  });
});
