export const VARIANT_SECTIONS = [
  "overview",
  "position",
  "structure",
  "pockets",
  "compounds",
  "evidence",
  "models",
  "export",
] as const;

export type VariantSection = (typeof VARIANT_SECTIONS)[number];

export function isVariantSection(value: string | null | undefined): value is VariantSection {
  return !!value && (VARIANT_SECTIONS as readonly string[]).includes(value);
}

export function parseVariantSection(value: string | null | undefined): VariantSection {
  return isVariantSection(value) ? value : "overview";
}
