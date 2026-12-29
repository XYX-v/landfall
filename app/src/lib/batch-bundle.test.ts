import { describe, expect, it } from "vitest";
import fs from "node:fs";
import path from "node:path";
import { fromBundle, honestyReport, placeReason } from "./batch";
import { resolveMutation, type LookupFile } from "./lookup";
import type { GeneBundle, L1ScoreFile, L2ScoreFile } from "./types";

const demo = path.resolve(__dirname, "../../public/demo-data");
const read = <T,>(p: string) => JSON.parse(fs.readFileSync(path.join(demo, p), "utf8")) as T;
const lookup = read<LookupFile>("lookup.json");

function row(symbol: string, mut: string) {
  const res = resolveMutation(lookup, symbol, mut);
  if (!res.ok) throw new Error(res.reason);
  return fromBundle(
    { input_id: "a", query: `${symbol} ${mut}` }, 1, res,
    read<GeneBundle>(`genes/${symbol}.json`),
    read<L1ScoreFile>(`scores/l1_${symbol}.json`),
    read<L2ScoreFile>(`scores/l2_${symbol}.json`),
  );
}

describe("batch rows read from gene bundles", () => {
  it("copies the L1 table value and links to a page", () => {
    const r = row("BRAF", "V600K");
    const cell = read<L1ScoreFile>("scores/l1_BRAF.json").cells.find((c) => c.pos === 600 && c.alt === "K");
    expect(r.l1_p).toBe(cell?.p_gbdt ?? null);
    expect(r.catalog_hit).toBe(false);
    expect(r.detail_href).toBe("#/v/BRAF/V600K");
    expect(honestyReport([r]).noAtlas).toEqual([]);
  });

  it("keeps absent values null, never zero", () => {
    const r = row("TP53", "R175G");
    expect(r.gnomad_af).toBeNull();
    for (const c of [r.scores.l1, r.scores.am, r.scores.l2, r.scores.l3]) {
      if (!c.available) expect(c.value).toBeNull();
    }
    expect(r.clinvar_summary).toMatch(/pathogenic/i);
  });

  it("does not claim an AlphaFold residue when the model is absent", () => {
    const wt = lookup.genes.find((g) => g.symbol === "BRCA2")?.wt ?? "";
    expect(row("BRCA2", `${wt[99]}100${wt[99] === "A" ? "G" : "A"}`).structure_summary).toBeNull();
  });

  it("says what is wrong with a row it cannot place", () => {
    const bad = resolveMutation(lookup, "TP53", "K175G");
    expect(bad.ok).toBe(false);
    if (!bad.ok) expect(placeReason(bad)).toContain("TP53 has R at position 175");
  });
});
