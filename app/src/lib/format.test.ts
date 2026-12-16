import { describe, expect, test } from "vitest";
import { fmt, fmtStars } from "./format";

describe("honesty formatters", () => {
  test("fmtStars null is an em dash, real zero is 0 star", () => {
    expect(fmtStars(null)).toBe("—");
    expect(fmtStars(undefined)).toBe("—");
    expect(fmtStars(0)).toBe("0★");
    expect(fmtStars(1)).toBe("1★");
  });
  test("fmt never turns missing into 0", () => {
    expect(fmt(null)).toBe("—");
    expect(fmt(undefined)).toBe("—");
    expect(fmt(0)).toBe("0.000");
  });
});
