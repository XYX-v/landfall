import type {
  ChemblActivity,
  ChemblImpact,
  ChemblPair,
  Consequence,
  DemoQuery,
  ExperimentalPocket,
  GeneBundle,
  GnomadCounts,
  GnomadPop,
  GnomadStripSite,
  GtexIsoform,
  GtexTissue,
  TranscriptJson,
} from "./types";

export function findQuery(queries: DemoQuery[], text: string): DemoQuery | undefined {
  const want = text.trim().toUpperCase();
  return queries.find((q) => q.query.trim().toUpperCase() === want);
}

export function transcriptOf(bundle: GeneBundle | undefined, id: string | null | undefined): TranscriptJson | undefined {
  if (!bundle) return undefined;
  return bundle.transcripts.find((t) => t.transcript_id === id) ?? bundle.transcripts[0];
}

export function hitsOnTranscript(query: DemoQuery | undefined, transcriptId: string | undefined): Consequence[] {
  if (!query?.consequences || !transcriptId) return [];
  return query.consequences.filter((c) => c.transcript_id === transcriptId);
}

export function primaryHit(query: DemoQuery | undefined, transcriptId: string | undefined): Consequence | undefined {
  const hits = hitsOnTranscript(query, transcriptId);
  return hits.find((c) => c.in_cds) ?? hits[0];
}

export function coordFromHit(
  hit: Consequence | undefined,
  uniprot: string | undefined,
  structure?: string | null,
): { genome: string; cdna: string; uniprot: string; structure: string } | null {
  if (!hit || !hit.in_cds || hit.pos <= 0 || hit.ref === "N") return null;
  return {
    genome: `chr${hit.chrom}:${hit.pos} ${hit.ref}>${hit.alt}`,
    cdna: hit.hgvs_c ?? "—",
    uniprot: uniprot && hit.aa_ref && hit.protein_pos && hit.aa_alt
      ? `${uniprot} p.${hit.aa_ref}${hit.protein_pos}${hit.aa_alt}`
      : (uniprot ?? "—"),
    structure: structure || "pending SIFTS",
  };
}

export function structureLock(bundle: GeneBundle | undefined, proteinPos: number | null | undefined): string | undefined {
  if (!bundle || proteinPos == null) return undefined;
  return bundle.structure?.locks?.[String(proteinPos)];
}

export function experimentalPockets(bundle: GeneBundle | undefined): ExperimentalPocket[] {
  return bundle?.structure?.experimental?.pockets?.pockets ?? [];
}

export function predictedPockets(
  bundle: GeneBundle | undefined,
  source: "fpocket" | "p2rank" | "landfall",
): ExperimentalPocket[] {
  return bundle?.structure?.predicted?.[source]?.pockets ?? [];
}

export function formatAuroc(value: number | null | undefined, none: string): string {
  if (value == null || Number.isNaN(value)) return none;
  return value.toFixed(3);
}

export function formatL1Query(
  gene: GeneBundle | undefined,
  none: string,
): string {
  const at = gene?.models?.l1?.at_query;
  const gnn = at?.p_gnn;
  const gbdt = at?.p_gbdt;
  if ((gnn == null || Number.isNaN(gnn)) && (gbdt == null || Number.isNaN(gbdt))) return none;
  const bits: string[] = [];
  if (gbdt != null && !Number.isNaN(gbdt)) bits.push(`GBDT ${gbdt.toFixed(3)}`);
  if (gnn != null && !Number.isNaN(gnn)) bits.push(`GNN ${gnn.toFixed(3)}`);
  if (at?.origin) bits.push(at.origin);
  const version = gene?.models?.l1?.model_version;
  if (version) bits.push(version);
  return bits.join(" · ");
}

export function queryBindingKind(gene: GeneBundle | undefined): "experimental" | "predicted" | "none" {
  const at = gene?.models?.l1?.at_query;
  if (at?.experimental_binding) return "experimental";
  if (at?.predicted_binding) return "predicted";
  return "none";
}

export function formatCi(ci: number[] | null | undefined, none: string): string {
  if (!ci || ci.length < 2 || ci[0] == null || ci[1] == null) return none;
  return `${ci[0].toFixed(3)}–${ci[1].toFixed(3)}`;
}

export function pocketsForSource(
  bundle: GeneBundle | undefined,
  source: "experimental" | "fpocket" | "p2rank" | "landfall",
): ExperimentalPocket[] {
  if (source === "experimental") return experimentalPockets(bundle);
  return predictedPockets(bundle, source);
}

export function chemblActivities(bundle: GeneBundle | undefined): ChemblActivity[] {
  return bundle?.chembl?.activities ?? [];
}

export function chemblPairs(bundle: GeneBundle | undefined): ChemblPair[] {
  return bundle?.chembl?.pairs ?? [];
}

export function queryMutation(text: string | null | undefined): string | null {
  const raw = (text || "").trim().toUpperCase();
  const hit = raw.match(/([A-Z]\d+[A-Z])(?:\s|$)/);
  return hit ? hit[1] : null;
}

export function chemblImpacts(bundle: GeneBundle | undefined, mutation?: string | null): ChemblImpact[] {
  const rows = bundle?.chembl?.impacts ?? [];
  if (!mutation) return rows;
  const want = mutation.toUpperCase();
  const hit = rows.filter((row) => (row.mutation || "").toUpperCase() === want);
  return hit.length ? hit : rows;
}

export function formatChemblImpact(row: ChemblImpact, labels: { experiment: string; prediction: string; drop: string; hold: string }): string[] {
  const wt = row.wt_pchembl == null ? "—" : String(row.wt_pchembl);
  const mut = row.mut_pchembl == null ? "—" : String(row.mut_pchembl);
  const delta = row.delta_pchembl == null ? "—" : String(row.delta_pchembl);
  const pred =
    row.p_gbdt != null
      ? `GBDT ${row.p_gbdt.toFixed(2)}`
      : row.abs_delta_volume != null
        ? `|ΔV| ${row.abs_delta_volume}`
        : "—";
  const source = row.source === "experiment" ? labels.experiment : labels.prediction;
  const lab = row.y === 1 ? labels.drop : row.y === 0 ? labels.hold : pred;
  return [
    row.pref_name || row.chembl_id || "—",
    row.chembl_id ?? "—",
    row.standard_type ?? "—",
    `${wt} / ${mut}`,
    delta,
    `${lab} · ${source}`,
  ];
}

export function formatChemblActivity(row: ChemblActivity): string[] {
  return [
    row.pref_name || row.chembl_id,
    row.chembl_id,
    row.standard_type ?? "—",
    row.pchembl == null ? "—" : String(row.pchembl),
    row.assay_chembl_id ?? "—",
    row.mutation ? row.mutation : "WT",
  ];
}

export function gnomadChosen(query: DemoQuery | undefined): GnomadCounts | null {
  const site = query?.gnomad_at_site;
  if (!site?.found || !site.chosen) return null;
  return (site.chosen === "genome" ? site.genome : site.exome) ?? null;
}

export function amAtSite(query: DemoQuery | undefined, bundle?: GeneBundle): {
  found?: boolean;
  am_pathogenicity?: number | null;
  am_class?: string | null;
} | null {
  const site = query?.alphamissense_at_site ?? bundle?.alphamissense?.at_query;
  if (!site) return null;
  return site;
}

export function formatAmScore(score: number | null | undefined): string | null {
  if (score == null || Number.isNaN(score)) return null;
  return score.toPrecision(3);
}

export function formatAf(af: number | null | undefined): string | null {
  if (af == null || Number.isNaN(af)) return null;
  if (af === 0) return "0";
  if (af >= 0.001) return af.toPrecision(3);
  return af.toExponential(2);
}

export function formatChemblPair(row: ChemblPair): string[] {
  const wt = row.wt_pchembl == null ? "—" : String(row.wt_pchembl);
  const mut = row.mut_pchembl == null ? "—" : String(row.mut_pchembl);
  return [
    row.pref_name || row.chembl_id,
    row.chembl_id,
    row.standard_type ?? "—",
    `${wt} / ${mut}`,
    "—",
    row.delta_pchembl == null ? (row.mutation ?? "—") : `Δ ${row.delta_pchembl}`,
  ];
}

export function stripVersion(id: string | null | undefined): string {
  return (id ?? "").split(".")[0];
}

export function topTissues(bundle: GeneBundle | undefined, n = 3): GtexTissue[] {
  const tissues = bundle?.gtex?.tissues ?? [];
  return [...tissues].sort((a, b) => b.median_tpm - a.median_tpm).slice(0, n);
}

export function isoformRow(bundle: GeneBundle | undefined, transcriptId: string | null | undefined): GtexIsoform | undefined {
  const want = stripVersion(transcriptId);
  if (!want) return undefined;
  return bundle?.gtex?.isoforms?.transcripts?.find((row) => stripVersion(row.transcript_id) === want);
}

export function formatIsoformMetric(row: GtexIsoform | undefined, none: string, absent: string): string {
  if (!row) return none;
  if (!row.found) return absent;
  const top = [...(row.tissues ?? [])].sort((a, b) => b.median_tpm - a.median_tpm)[0];
  if (!top) return none;
  return `${top.tissue}: ${top.median_tpm}`;
}

export function formatVepConcordance(
  vep: { n_compared?: number | null; n_concordant?: number | null; concordance?: number | null } | undefined,
  none: string,
): string {
  if (vep?.concordance == null || vep.n_compared == null || vep.n_concordant == null) return none;
  return `${(vep.concordance * 100).toFixed(2)}% · ${vep.n_concordant}/${vep.n_compared}`;
}

export function formatSiftsConcordance(
  sifts: { n_compared?: number | null; n_concordant?: number | null; concordance?: number | null } | undefined,
  none: string,
): string {
  return formatVepConcordance(sifts, none);
}

export function formatVepCodingConcordance(
  vep: { vep_coding?: { n_compared?: number | null; n_concordant?: number | null; concordance?: number | null } | null } | undefined,
  none: string,
): string {
  return formatVepConcordance(vep?.vep_coding ?? undefined, none);
}

export function isoformUsage(bundle: GeneBundle | undefined, tissue: string | undefined): Array<{ transcript_id: string; median_tpm: number }> {
  if (!tissue) return [];
  const rows: Array<{ transcript_id: string; median_tpm: number }> = [];
  for (const row of bundle?.gtex?.isoforms?.transcripts ?? []) {
    if (!row.found) continue;
    const hit = row.tissues?.find((item) => item.tissue === tissue);
    rows.push({ transcript_id: row.transcript_id, median_tpm: hit?.median_tpm ?? 0 });
  }
  return rows.sort((a, b) => b.median_tpm - a.median_tpm);
}

export function gnomadStripSite(bundle: GeneBundle | undefined, variantId: string | undefined): GnomadStripSite | null {
  if (!bundle || !variantId) return null;
  return bundle.gnomad?.strip?.sites?.find((row) => row.variant_id === variantId) ?? null;
}

export function formatGnomadFilter(counts: GnomadCounts | null, found: boolean | undefined): string | null {
  if (!found) return null;
  const filters = (counts?.filters ?? []).filter(Boolean);
  return filters.length ? filters.join(",") : "PASS";
}

export function tissueSystem(tissue: string): string {
  const cut = tissue.indexOf(" - ");
  return cut === -1 ? tissue : tissue.slice(0, cut);
}

export function groupTissueRows(tissues: GtexTissue[]): Array<{ system: string; tissues: GtexTissue[] }> {
  const groups = new Map<string, GtexTissue[]>();
  for (const row of tissues) {
    const system = tissueSystem(row.tissue);
    const list = groups.get(system) ?? [];
    list.push(row);
    groups.set(system, list);
  }
  const out = [...groups.entries()].map(([system, items]) => ({
    system,
    tissues: [...items].sort((a, b) => b.median_tpm - a.median_tpm),
  }));
  out.sort((a, b) => (b.tissues[0]?.median_tpm ?? 0) - (a.tissues[0]?.median_tpm ?? 0));
  return out;
}

export function groupedTissues(bundle: GeneBundle | undefined): Array<{ system: string; tissues: GtexTissue[] }> {
  return groupTissueRows(bundle?.gtex?.tissues ?? []);
}

export function groupedIsoformTissues(
  bundle: GeneBundle | undefined,
  transcriptId: string | null | undefined,
): Array<{ system: string; tissues: GtexTissue[] }> {
  const row = isoformRow(bundle, transcriptId);
  if (!row?.found) return [];
  return groupTissueRows(row.tissues ?? []);
}

export function ancestryPops(counts: GnomadCounts | null): GnomadPop[] {
  return counts?.populations ?? [];
}
