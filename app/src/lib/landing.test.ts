import { describe, expect, test } from "vitest";
import { atQueryMatches, fiveWay, neighborResidues } from "./landing";

describe("fiveWay", () => {
  test("BRAF V600E keeps GBDT, GNN, AM, out-of-pocket distance, and ChEMBL counts", () => {
    const row = fiveWay({
      gbdt: 0.992106,
      gnn: 0.8483893871307373,
      am: 0.9927,
      inPocket: false,
      ligandDist: 8.48,
      chemblDrop: 2,
      chemblN: 12,
    });
    expect(row.gbdt).toBeCloseTo(0.992106);
    expect(row.gnn).toBeCloseTo(0.8483893871307373);
    expect(row.am).toBeCloseTo(0.9927);
    expect(row.pocket).toEqual({ inPocket: false, dist: 8.48 });
    expect(row.chembl).toEqual({ drop: 2, n: 12 });
  });

  test("missing AM and pocket stay null, not zero", () => {
    const row = fiveWay({
      gbdt: 0.949,
      gnn: null,
      am: null,
      inPocket: null,
      ligandDist: null,
      chemblDrop: null,
      chemblN: null,
    });
    expect(row.am).toBeNull();
    expect(row.gnn).toBeNull();
    expect(row.pocket).toBeNull();
    expect(row.chembl).toBeNull();
  });
});

describe("atQueryMatches", () => {
  test("EGFR bundle at_query is L858R, not T790M", () => {
    const at = { protein_pos: 858, aa_alt: "R" };
    expect(atQueryMatches(at, 858, "R")).toBe(true);
    expect(atQueryMatches(at, 790, "M")).toBe(false);
  });
});

describe("neighborResidues", () => {
  test("does not draw the mutation pin as a neighbor", () => {
    expect(neighborResidues([596, 600, 605], 600)).toEqual([596, 605]);
  });
});
