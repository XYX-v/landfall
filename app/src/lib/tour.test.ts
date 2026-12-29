import { describe, expect, test } from "vitest";
import { TOUR_GAP, placeTourCard, tourSteps } from "./tour";

const vp = { width: 1400, height: 900, nav: 60 };
const card = { width: 360, height: 220 };

function noOverlap(
  t: { top: number; left: number; width: number; height: number },
  p: { top: number; left: number },
) {
  const a = { left: p.left, top: p.top, right: p.left + card.width, bottom: p.top + card.height };
  const b = { left: t.left, top: t.top, right: t.left + t.width, bottom: t.top + t.height };
  return a.right <= b.left || a.left >= b.right || a.bottom <= b.top || a.top >= b.bottom;
}

describe("placeTourCard", () => {
  test("docks below a right-column block without covering it", () => {
    const five = { top: 180, left: 720, width: 640, height: 160 };
    const p = placeTourCard(five, card, vp);
    expect(p.side).toBe("bottom");
    expect(p.top).toBe(five.top + five.height + TOUR_GAP);
    expect(p.left).toBe(five.left);
    expect(noOverlap(five, p)).toBe(true);
  });

  test("docks above when the block sits near the bottom", () => {
    const coord = { top: 700, left: 720, width: 640, height: 120 };
    const p = placeTourCard(coord, card, vp);
    expect(p.side).toBe("top");
    expect(p.top + card.height).toBeLessThanOrEqual(coord.top);
    expect(noOverlap(coord, p)).toBe(true);
  });

  test("moves left of a tall block instead of covering it", () => {
    const track = { top: 80, left: 720, width: 640, height: 800 };
    const p = placeTourCard(track, card, vp);
    expect(p.side).toBe("left");
    expect(p.left + card.width).toBeLessThanOrEqual(track.left);
    expect(noOverlap(track, p)).toBe(true);
  });

  test("narrow viewports pin the card to the bottom", () => {
    const five = { top: 320, left: 16, width: 360, height: 180 };
    const p = placeTourCard(five, card, { width: 390, height: 800, nav: 60 });
    expect(p.side).toBe("top");
    expect(p.top).toBeGreaterThan(400);
    expect(p.left).toBe(12);
  });

  test("missing target stays under the nav, not the old bottom-right corner", () => {
    const p = placeTourCard(null, card, vp);
    expect(p.top).toBe(72);
    expect(p.left).toBe(12);
  });
});

describe("tourSteps", () => {
  test("follows on-page order: five-way before coordinates", () => {
    const steps = tourSteps((k) => k, "full");
    expect(steps.map((s) => s.key)).toEqual([
      "chrome",
      "five",
      "scores",
      "coord",
      "axis",
      "viewer",
      "viewmode",
      "color",
      "layers",
      "structure",
      "pocketctl",
      "pockets",
      "compounds",
      "evidence",
      "models",
    ]);
  });

  test("the overlay walks six steps, in page order", () => {
    expect(tourSteps((k) => k).map((x) => x.key)).toEqual(["five", "coord", "axis", "viewer", "pockets", "models"]);
  });
});
