import { describe, expect, test } from "vitest";
import { parseVariantSection, VARIANT_SECTIONS } from "./section";

describe("variant section param", () => {
  test("known ids stay", () => {
    expect(parseVariantSection("pockets")).toBe("pockets");
    expect(parseVariantSection("export")).toBe("export");
  });
  test("hash-style ids must not be treated as sections", () => {
    expect(parseVariantSection("sec-pockets")).toBe("overview");
    expect(parseVariantSection("#sec-pockets")).toBe("overview");
  });
  test("eight panels", () => {
    expect(VARIANT_SECTIONS).toHaveLength(8);
  });
});
