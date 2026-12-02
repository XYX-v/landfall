import { describe, expect, it } from "vitest";
import { fixture } from "../test/fixture";
import { parseOmnibox, reportPath } from "./parseQuery";

describe("omnibox parse", () => {
  const qs = fixture.queries;

  it("matches exact HGVS-style gene+aa", () => {
    const r = parseOmnibox("BRAF V600E", qs);
    expect(r.kind).toBe("exact");
    if (r.kind === "exact") expect(r.hit.status).toBe("resolved");
  });

  it("matches c. HGVS", () => {
    const r = parseOmnibox("c.1799T>A", qs);
    expect(r.kind).toBe("exact");
    if (r.kind === "exact") expect(r.hit.query).toBe("BRAF V600E");
  });

  it("lists candidates when G12 is ambiguous", () => {
    const r = parseOmnibox("G12", qs);
    expect(r.kind).toBe("candidates");
    if (r.kind === "candidates") {
      expect(r.hits.map((h) => h.query)).toEqual(expect.arrayContaining(["KRAS G12C", "KRAS G12D", "KRAS G12V", "HRAS G12V"]));
    }
  });

  it("lists EGFR family when gene only", () => {
    const r = parseOmnibox("EGFR", qs);
    expect(r.kind).toBe("exact");
    if (r.kind === "exact") expect(r.hit.query).toBe("EGFR T790M");
  });

  it("returns none with a reason", () => {
    const r = parseOmnibox("NOTAVARIANT", qs);
    expect(r.kind).toBe("none");
    if (r.kind === "none") expect(r.reason).toMatch(/no match/i);
  });

  it("empty stays empty", () => {
    expect(parseOmnibox("  ", qs).kind).toBe("empty");
  });

  it("builds report paths", () => {
    expect(reportPath("BRAF V600E")).toBe("/m/BRAF/V600E");
    expect(reportPath("EGFR T790M")).toBe("/m/EGFR/T790M");
    expect(reportPath("ABL1 T315I")).toBe("/m/ABL1/T315I");
  });
});
