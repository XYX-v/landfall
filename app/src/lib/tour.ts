import type { VariantSection } from "./section";

export const TOUR_SEEN_KEY = "lf.tour.seen";

export type TourStepDef = {
  id: VariantSection;
  key: string;
  title: string;
  body: string;
  anchor: string;
};

const DEFS: Array<{ id: VariantSection; key: string; anchor: string }> = [
  { id: "overview", key: "coord", anchor: "[data-tour=coord]" },
  { id: "overview", key: "five", anchor: "[data-tour=five]" },
  { id: "position", key: "axis", anchor: "#panel-position" },
  { id: "structure", key: "structure", anchor: "#panel-structure" },
  { id: "pockets", key: "pockets", anchor: "#panel-pockets" },
  { id: "compounds", key: "compounds", anchor: "[data-tour=compounds]" },
  { id: "evidence", key: "evidence", anchor: "#panel-evidence" },
  { id: "models", key: "models", anchor: "#panel-models" },
];

export function tourSteps(t: (key: string) => string): TourStepDef[] {
  return DEFS.map((d) => ({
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
