import fs from "node:fs";
import path from "node:path";
import { describe, expect, test } from "vitest";
import { clinvarAt, clinvarRows } from "./clinvar";
import type { GeneBundle } from "./types";

const dir = path.resolve(__dirname, "../../public/demo-data/genes");
const load = (f: string) => JSON.parse(fs.readFileSync(path.join(dir, f), "utf8")) as GeneBundle;
type Lolli = { clinvar_id: string; protein_pos: number; aa_ref: string; aa_alt: string | null };

describe("clinvarRows", () => {
  test("agrees with every row the bundles already annotate, and drops none", () => {
    let checked = 0;
    for (const f of fs.readdirSync(dir).filter((x) => x.endsWith(".json"))) {
      const gene = load(f);
      const rows = clinvarRows(gene);
      expect(rows.length, f).toBe(gene.clinvar.n_snv_mapped_to_active_isoform);
      const have = new Set(rows.map((r) => `${r.clinvar_id}|${r.aa_ref}${r.protein_pos}${r.aa_alt}`));
      for (const l of gene.clinvar.lollipops as unknown as Lolli[]) {
        checked += 1;
        const key = `${l.clinvar_id}|${l.aa_ref}${l.protein_pos}${l.aa_alt}`;
        if (!have.has(key)) throw new Error(`${f} ${key}`);
      }
    }
    expect(checked).toBeGreaterThan(6000);
  });

  test("TP53 R175 is not a false zero", () => {
    const rows = clinvarAt(load("TP53.json"), 175);
    expect(rows.map((r) => r.aa_alt)).toContain("H");
    expect(rows.every((r) => r.aa_ref === "R")).toBe(true);
  });
});
