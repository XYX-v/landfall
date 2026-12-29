import type { VariantSection } from "./section";

export const TOUR_SEEN_KEY = "lf.tour.seen";
export const TOUR_GAP = 14;
export const TOUR_PAD = 12;
export const TOUR_MOBILE = 760;

export type TourStepDef = {
  id: VariantSection;
  key: string;
  title: string;
  body: string;
  anchor: string;
};

export type TourSide = "top" | "bottom" | "left" | "right";

export type TourBox = {
  top: number;
  left: number;
  width: number;
  height: number;
};

export type TourViewport = {
  width: number;
  height: number;
  nav: number;
};

const DEFS: Array<{ id: VariantSection; key: string; anchor: string }> = [
  { id: "overview", key: "chrome", anchor: "[data-tour=chrome]" },
  { id: "overview", key: "five", anchor: "[data-tour=five]" },
  { id: "overview", key: "scores", anchor: "[data-tour=scores]" },
  { id: "overview", key: "coord", anchor: "[data-tour=coord]" },
  { id: "position", key: "axis", anchor: "[data-tour=axis]" },
  { id: "structure", key: "viewer", anchor: "[data-tour=viewer]" },
  { id: "structure", key: "viewmode", anchor: "[data-tour=viewmode]" },
  { id: "structure", key: "color", anchor: "[data-tour=color]" },
  { id: "structure", key: "layers", anchor: "[data-tour=layers]" },
  { id: "structure", key: "structure", anchor: "[data-tour=structure]" },
  { id: "pockets", key: "pocketctl", anchor: "[data-tour=pocketctl]" },
  { id: "pockets", key: "pockets", anchor: "[data-tour=pockets]" },
  { id: "compounds", key: "compounds", anchor: "[data-tour=compounds]" },
  { id: "evidence", key: "evidence", anchor: "[data-tour=evidence]" },
  { id: "models", key: "models", anchor: "[data-tour=models]" },
];

/**
 * The overlay walks six steps. The guide page prints all fifteen, so the long
 * text is still available without holding a first-time reader in a slideshow.
 */
export const TOUR_CORE = ["five", "coord", "axis", "viewer", "pockets", "models"] as const;

export function tourSteps(t: (key: string) => string, mode: "core" | "full" = "core"): TourStepDef[] {
  const defs = mode === "full" ? DEFS : DEFS.filter((d) => (TOUR_CORE as readonly string[]).includes(d.key));
  return defs.map((d) => ({
    ...d,
    title: t(`tour.${d.key}.t`),
    body: t(`tour.${d.key}.b`),
  }));
}

export function tourSeen(): boolean {
  try {
    return localStorage.getItem(TOUR_SEEN_KEY) === "1";
  } catch {
    return true;
  }
}

export function markTourSeen(): void {
  try {
    localStorage.setItem(TOUR_SEEN_KEY, "1");
  } catch {
    /* ignore quota / private mode */
  }
}

function box(left: number, top: number, w: number, h: number) {
  return { left, top, right: left + w, bottom: top + h };
}

function overlaps(
  a: { left: number; top: number; right: number; bottom: number },
  b: { left: number; top: number; right: number; bottom: number },
  extra = 0,
) {
  return a.left < b.right + extra && a.right > b.left - extra && a.top < b.bottom + extra && a.bottom > b.top - extra;
}

export function placeTourCard(
  target: TourBox | null,
  card: { width: number; height: number },
  vp: TourViewport,
): { top: number; left: number; side: TourSide } {
  const w = Math.min(card.width, vp.width - TOUR_PAD * 2);
  const h = Math.min(card.height, vp.height - vp.nav - TOUR_PAD * 2);
  const minLeft = TOUR_PAD;
  const maxLeft = Math.max(TOUR_PAD, vp.width - w - TOUR_PAD);
  const minTop = vp.nav + TOUR_PAD;
  const maxTop = Math.max(minTop, vp.height - h - TOUR_PAD);
  const clamp = (left: number, top: number) => ({
    left: Math.min(Math.max(minLeft, left), maxLeft),
    top: Math.min(Math.max(minTop, top), maxTop),
  });

  if (vp.width < TOUR_MOBILE) {
    return { left: TOUR_PAD, top: maxTop, side: "top" };
  }

  if (!target || target.width <= 0 || target.height <= 0) {
    return { ...clamp(TOUR_PAD, minTop), side: "bottom" };
  }

  const t = {
    left: target.left,
    top: target.top,
    right: target.left + target.width,
    bottom: target.top + target.height,
  };

  const candidates: { side: TourSide; left: number; top: number }[] = [
    { side: "bottom", left: t.left, top: t.bottom + TOUR_GAP },
    { side: "bottom", left: t.right - w, top: t.bottom + TOUR_GAP },
    { side: "top", left: t.left, top: t.top - TOUR_GAP - h },
    { side: "top", left: t.right - w, top: t.top - TOUR_GAP - h },
    { side: "left", left: t.left - TOUR_GAP - w, top: t.top },
    { side: "left", left: t.left - TOUR_GAP - w, top: t.top + target.height / 2 - h / 2 },
    { side: "right", left: t.right + TOUR_GAP, top: t.top },
    { side: "right", left: t.right + TOUR_GAP, top: t.top + target.height / 2 - h / 2 },
  ];

  const fits = (c: { left: number; top: number }) => {
    if (c.left < minLeft - 0.5 || c.left > maxLeft + 0.5) return false;
    if (c.top < minTop - 0.5 || c.top > maxTop + 0.5) return false;
    return !overlaps(box(c.left, c.top, w, h), t, 8);
  };

  for (const c of candidates) {
    if (fits(c)) return c;
    const p = { ...c, ...clamp(c.left, c.top) };
    if (fits(p)) return p;
  }

  if (t.left - TOUR_GAP - w >= minLeft) {
    return { ...clamp(t.left - TOUR_GAP - w, t.top), side: "left" };
  }
  return { ...clamp(t.left, t.bottom + TOUR_GAP), side: "bottom" };
}
