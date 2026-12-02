import type { Consequence, DemoQuery, GeneBundle } from "./types";
import { coordFromHit, primaryHit, structureLock } from "./select";

export function domainAt(bundle: GeneBundle | undefined, pos: number | null | undefined): string | null {
  if (!bundle || pos == null) return null;
  const hit = bundle.uniprot.features.find(
    (f) => (f.type === "Domain" || f.type === "Region") && pos >= f.begin && pos <= f.end && f.description,
  );
  return hit?.description ?? hit?.type ?? null;
}

export function humanLine(
  query: DemoQuery | undefined,
  bundle: GeneBundle | undefined,
  hit: Consequence | undefined,
  lang: "zh" | "en",
): string {
  if (!query) return lang === "zh" ? "还没有选突变。" : "No variant selected.";
  const gene = query.gene ?? query.query;
  const hgvs = hit?.hgvs_p ?? query.query;
  const domain = domainAt(bundle, hit?.protein_pos);
  const so = hit?.so_term?.replaceAll("_", " ") ?? query.status;
  const bits = [gene, hgvs];
  if (domain) bits.push(domain);
  bits.push(so);
  return bits.join(" · ");
}

export function coordsFor(
  query: DemoQuery | undefined,
  bundle: GeneBundle | undefined,
  transcriptId: string | undefined,
) {
  const hit = primaryHit(query, transcriptId);
  const lock = query?.coord_lock;
  const fromHit = coordFromHit(hit, bundle?.uniprot.accession, structureLock(bundle, hit?.protein_pos));
  return lock ?? fromHit ?? { genome: "—", cdna: "—", uniprot: "—", structure: "—" };
}
