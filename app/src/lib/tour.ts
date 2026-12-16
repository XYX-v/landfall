export const TOUR_IDS = ["overview", "position", "structure", "pockets", "compounds", "evidence", "models"] as const;

export type TourStepDef = { id: string; title: string; body: string };

export function tourSteps(t: (key: string) => string): TourStepDef[] {
  return TOUR_IDS.map((id, i) => ({
    id,
    title: t(`tour.${i + 1}.t`),
    body: t(`tour.${i + 1}.b`),
  }));
}
