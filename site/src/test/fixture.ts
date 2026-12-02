import type { DemoBundle } from "../lib/types";

function tx(id: string, mane: boolean, length: number, pos: number, hgvsP: string, hgvsC: string, so = "missense_variant") {
  return {
    transcript: {
      transcript_id: id,
      protein_id: null,
      is_mane_select: mane,
      matches_uniprot_sequence: true,
      chrom: "7",
      strand: -1,
      cds_length: length * 3,
      protein_length: length,
      exons: [{ chrom: "7", start: 140000000, end: 140800000, strand: -1, cds_start: 140100000, cds_end: 140700000 }],
      cds: "ATG",
      protein: "M".repeat(length),
    },
    consequence: {
      transcript_id: id,
      is_mane: mane,
      hgvs_c: hgvsC,
      hgvs_p: hgvsP,
      so_term: so,
      codon_ref: "GTG",
      codon_alt: "GAG",
      aa_ref: hgvsP[2] ?? "V",
      aa_alt: hgvsP.slice(-1),
      protein_pos: pos,
      in_cds: so === "missense_variant",
      chrom: "7",
      pos: 140753336,
      ref: "A",
      alt: "T",
    },
  };
}

const brafMane = tx("ENST00000646891", true, 766, 600, "p.Val600Glu", "ENST00000646891:c.1799T>A");
const brafAlt = tx("ENST00000496384", false, 766, 600, "p.Val600Glu", "ENST00000496384:c.1799T>A");
const egfr = tx("ENST00000275493", true, 1210, 790, "p.Thr790Met", "ENST00000275493:c.2369C>T");
const abl = tx("ENST00000318560", true, 1130, 315, "p.Thr315Ile", "ENST00000318560:c.944C>T");

function gene(symbol: string, acc: string, length: number, mane: ReturnType<typeof tx>, extra: ReturnType<typeof tx>[] = []) {
  return {
    symbol,
    assembly: "GRCh38",
    retrieved_at: "2026-11-17T17:00:13+00:00",
    gene: { id: symbol, chrom: "7", start: 140000000, end: 140800000, strand: -1 },
    uniprot: {
      accession: acc,
      length,
      features: [{ type: "Domain", begin: 457, end: 717, description: "Protein kinase" }],
    },
    transcripts: [mane.transcript, ...extra.map((e) => e.transcript)],
    clinvar: { n_records_in_geneinfo: 1, n_snv_mapped_to_active_isoform: 1, lollipops: [{ protein_pos: mane.consequence.protein_pos }] },
    alphamissense: {
      saturation: { amino_acids: "ACDEFGHIKLMNPQRSTVWY", length, n_cells: 20 * length, wt: "M".repeat(length), scores: Array.from({ length }, () => Array(20).fill(0.1)) },
      at_query: { found: true, protein_pos: mane.consequence.protein_pos, am_pathogenicity: 0.9, am_class: "likely_pathogenic" },
    },
    gtex: { name: symbol, description: "", tissues: [{ tissue: "Brain", median_tpm: 12 }] },
    structure: {
      alphafold: { model_id: `AF-${acc}-F1`, public_cif: `/demo-data/structures/AF-${acc}-F1-model_v6.cif` },
      experimental: { pdb_id: "1uwh", chain_id: "A", public_cif: null, pockets: { pockets: [] } },
      predicted: { fpocket: { pockets: [] }, p2rank: { pockets: [] }, landfall: { pockets: [] } },
    },
    models: {
      l1: { model_version: "l1-evo-0.1", at_query: { protein_pos: mane.consequence.protein_pos, p_gbdt: 0.91 } },
      l2: { model_version: "l2-evo-0.3" },
    },
    chembl: { activities: [], pairs: [], impacts: [] },
    active_transcript_id: mane.transcript.transcript_id,
  };
}

export const fixture: DemoBundle = {
  index: {
    assembly: "GRCh38",
    built_at: "2026-11-17T17:00:13+00:00",
    genes: ["BRAF", "EGFR", "ABL1", "KRAS", "HRAS"],
    queries: ["BRAF V600E", "EGFR T790M", "ABL1 T315I", "KRAS G12C", "KRAS G12D", "KRAS G12V", "HRAS G12V"],
    vep_compare: { n_compared: 10, n_concordant: 10, concordance: 1, pass: true },
    sifts_check: { n_compared: 10, n_concordant: 10, concordance: 1, pass: true },
    gold_standard: { n_mapped: 3, n_queries: 3 },
    l2_evo: { model_version: "l2-evo-0.3", auroc: 0.844, auprc: 0.448 },
    public_reproductions: [{ id: "alphamissense_clinvar", summary: "local AUROC 0.961 n=3317" }],
  },
  queries: [
    {
      query: "BRAF V600E",
      status: "resolved",
      gene: "BRAF",
      active_transcript_id: "ENST00000646891",
      consequences: [brafMane.consequence, brafAlt.consequence],
      coord_lock: { genome: "chr7:140753336 A>T", cdna: "ENST00000646891:c.1799T>A", uniprot: "P15056 p.V600E", structure: "AF p.600" },
      clinvar_at_site: [{ clinvar_id: "13961", clnsig: "Pathogenic", stars: 2, pos: 140753336, ref: "A", alt: "T" }],
      alphamissense_at_site: { found: true, am_pathogenicity: 0.95, am_class: "likely_pathogenic", protein_pos: 600 },
      gnomad_at_site: { found: true, chosen: "exome", exome: { af: 0.00001, populations: [{ id: "nfe", af: 0.00002 }, { id: "afr", af: 0 }] } },
    },
    {
      query: "EGFR T790M",
      status: "resolved",
      gene: "EGFR",
      active_transcript_id: "ENST00000275493",
      consequences: [egfr.consequence],
      coord_lock: { genome: "chr7:55181378 C>T", cdna: "ENST00000275493:c.2369C>T", uniprot: "P00533 p.T790M", structure: "AF p.790" },
    },
    {
      query: "ABL1 T315I",
      status: "resolved",
      gene: "ABL1",
      active_transcript_id: "ENST00000318560",
      consequences: [abl.consequence],
      coord_lock: { genome: "chr9:130872896 C>T", cdna: "c.944C>T", uniprot: "P00519 p.T315I", structure: "AF p.315" },
    },
    { query: "KRAS G12C", status: "resolved", gene: "KRAS", consequences: [] },
    { query: "KRAS G12D", status: "resolved", gene: "KRAS", consequences: [] },
    { query: "KRAS G12V", status: "resolved", gene: "KRAS", consequences: [] },
    { query: "HRAS G12V", status: "resolved", gene: "HRAS", consequences: [] },
  ],
  genes: {
    BRAF: gene("BRAF", "P15056", 766, brafMane, [brafAlt]),
    EGFR: gene("EGFR", "P00533", 1210, egfr),
    ABL1: gene("ABL1", "P00519", 1130, abl),
  },
};
