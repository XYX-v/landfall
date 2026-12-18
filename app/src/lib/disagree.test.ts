import { describe, expect, test } from "vitest";
import { disagreeRow, missingCounts } from "./disagree";
import type { GraphRow } from "./graph";
import type { GeneBundle } from "./types";

const brafGraph: GraphRow = {
  query: "BRAF V600E",
  gene: "BRAF",
  mutation: "V600E",
  href: "#/v/BRAF/V600E",
  l1: 0.992106,
  am: 0.9927,
  in_pocket: false,
  ligand_dist: 8.477,
};

const t790Graph: GraphRow = {
  query: "EGFR T790M",
  gene: "EGFR",
  mutation: "T790M",
  href: "#/v/EGFR/T790M",
  l1: 0.949,
  am: null,
  in_pocket: null,
  ligand_dist: null,
};

describe("disagreeRow", () => {
  test("BRAF records GNN only when at_query matches, and does not treat 0.992 as same-generation as 0.848", () => {
    const gene = {
      symbol: "BRAF",
      models: {
        l1: {
          model_version: "l1-evo-0.1",
          at_query: { protein_pos: 600, aa_alt: "E", p_gnn: 0.8483893871307373, p_gbdt: 0.992106, origin: "unlabelled" },
        },
      },
    } as unknown as GeneBundle;
    const row = disagreeRow(brafGraph, gene);
    expect(row.l1).toBeCloseTo(0.992106);
    expect(row.gnn).toBeCloseTo(0.8483893871307373);
    expect(row.gnnOrigin).toBe("unlabelled");
    expect(row.l1).not.toBe(row.gnn);
  });

  test("T790M does not inherit L858R GNN; AM and pocket stay missing", () => {
    const gene = {
      symbol: "EGFR",
      models: { l1: { at_query: { protein_pos: 858, aa_alt: "R", p_gnn: 0.9915487766265869, origin: "unlabelled" } } },
    } as unknown as GeneBundle;
    const row = disagreeRow(t790Graph, gene);
    expect(row.gnn).toBeNull();
    expect(row.am).toBeNull();
    expect(row.missing.gnn).toBe(true);
    expect(row.missing.am).toBe(true);
    expect(row.missing.pocket).toBe(true);
  });

  test("missing counts do not fill GNN holes with zero", () => {
    const gene = {
      symbol: "BRAF",
      models: { l1: { at_query: { protein_pos: 600, aa_alt: "E", p_gnn: 0.848, origin: "unlabelled" } } },
    } as unknown as GeneBundle;
    const rows = [disagreeRow(brafGraph, gene), disagreeRow(t790Graph, null)];
    const c = missingCounts(rows);
    expect(c.n).toBe(2);
    expect(c.gnnPresent).toBe(1);
    expect(c.gnn).toBe(1);
    expect(c.am).toBe(1);
  });
});
