import { describe, expect, test } from "vitest";
import { codonArrow, lengthSplit, lockCase, lockHref, resolveLockAlias } from "./lock";
import type { GeneBundle, QueryRecord } from "./types";

function braf(): QueryRecord {
  return {
    query: "BRAF V600E",
    parsed: { kind: "gene_aa", raw: "BRAF V600E", gene: "BRAF", aa_pos: 600, aa_ref: "V", aa_alt: "E", chrom: null, pos: null, ref: null, alt: null, transcript: null, rsid: null, clinvar_id: null },
    status: "resolved",
    gene: "BRAF",
    active_transcript_id: "ENST00000646891",
    consequences: [
      {
        transcript_id: "ENST00000646891",
        is_mane: true,
        hgvs_c: "ENST00000646891:c.1799T>A",
        hgvs_p: "p.Val600Glu",
        so_term: "missense_variant",
        codon_ref: "GTG",
        codon_alt: "GAG",
        aa_ref: "V",
        aa_alt: "E",
        protein_pos: 600,
        in_cds: true,
        chrom: "7",
        pos: 140753336,
        ref: "A",
        alt: "T",
      },
    ],
    coord_lock: {
      genome: "chr7:140753336 A>T",
      cdna: "ENST00000646891:c.1799T>A",
      uniprot: "P15056 p.V600E",
      structure: "AF-P15056-F1 res 600 · 1uwh A auth 599 label 153",
    },
    residue_hit: {
      uniprot_pos: 600,
      alphafold_resnum: 600,
      alphafold_id: "AF-P15056-F1",
      pdb_id: "1uwh",
      chain_id: "A",
      auth_seq_id: 599,
      label_seq_id: 153,
      note: null,
    },
    mapping_note: "ensembl_map_codon_contains_snv",
    ensembl_map_check: {
      payload: { mappings: [{ seq_region_name: "7", start: 140753335, end: 140753337 }] },
      meta: { url: "https://rest.ensembl.org/map/translation/ENSP00000493543/600..600", status: 200 },
    },
  };
}

function t790m(): QueryRecord {
  return {
    query: "EGFR T790M",
    parsed: { kind: "gene_aa", raw: "EGFR T790M", gene: "EGFR", aa_pos: 790, aa_ref: "T", aa_alt: "M", chrom: null, pos: null, ref: null, alt: null, transcript: null, rsid: null, clinvar_id: null },
    status: "resolved",
    gene: "EGFR",
    active_transcript_id: "ENST00000275493",
    consequences: [
      {
        transcript_id: "ENST00000275493",
        is_mane: true,
        hgvs_c: "ENST00000275493:c.2369C>T",
        hgvs_p: "p.Thr790Met",
        so_term: "missense_variant",
        codon_ref: "ACG",
        codon_alt: "ATG",
        aa_ref: "T",
        aa_alt: "M",
        protein_pos: 790,
        in_cds: true,
        chrom: "7",
        pos: 55181378,
        ref: "C",
        alt: "T",
      },
    ],
    coord_lock: {
      genome: "chr7:55181378 C>T",
      cdna: "ENST00000275493:c.2369C>T",
      uniprot: "P00533 p.T790M",
      structure: "pending SIFTS",
    },
    residue_hit: null,
    mapping_note: "ensembl_map_codon_contains_snv",
    ensembl_map_check: {
      payload: { mappings: [{ seq_region_name: "7" }] },
      meta: { status: 200, url: "https://rest.ensembl.org/map/translation/ENSP00000275493/790..790" },
    },
  };
}

describe("lockCase", () => {
  test("BRAF keeps UniProt 600, PDB auth 599, label 153", () => {
    const row = lockCase(braf());
    expect(row.uniprotPos).toBe(600);
    expect(row.afRes).toBe(600);
    expect(row.pdbId).toBe("1uwh");
    expect(row.authSeq).toBe(599);
    expect(row.labelSeq).toBe(153);
    expect(codonArrow(row.codonRef, row.codonAlt)).toBe("GTG → GAG");
    expect(row.ensemblStatus).toBe(200);
  });

  test("T790M structure numbers stay missing when residue_hit is null", () => {
    const row = lockCase(t790m());
    expect(row.residueHitRecorded).toBe(false);
    expect(row.afId).toBeNull();
    expect(row.afRes).toBeNull();
    expect(row.pdbId).toBeNull();
    expect(row.authSeq).toBeNull();
    expect(row.labelSeq).toBeNull();
    expect(row.uniprot).toBe("P00533 p.T790M");
    expect(row.structureLock).toBe("pending SIFTS");
  });
});

describe("lengthSplit", () => {
  test("KRAS MANE 188 vs UniProt 189", () => {
    const gene = {
      symbol: "KRAS",
      uniprot: { accession: "P01116", length: 189, features: [] },
      transcripts: [
        {
          transcript_id: "ENST00000311936",
          protein_id: "ENSP00000308495",
          is_mane_select: true,
          matches_uniprot_sequence: false,
          chrom: "12",
          strand: -1,
          cds_length: 567,
          protein_length: 188,
          exons: [],
          cds: "",
          protein: "",
        },
      ],
    } as unknown as GeneBundle;
    const q = {
      query: "KRAS G12C",
      gene: "KRAS",
      active_transcript_id: "ENST00000311936",
      parsed: { kind: "gene_aa", raw: "KRAS G12C", gene: "KRAS", aa_pos: 12, aa_ref: "G", aa_alt: "C", chrom: null, pos: null, ref: null, alt: null, transcript: null, rsid: null, clinvar_id: null },
      status: "resolved",
      consequences: [],
      coord_lock: { genome: "chr12:25245351 C>A", cdna: "ENST00000311936:c.34G>T", uniprot: "P01116 p.G12C", structure: "AF-P01116-F1 res 12" },
    } as QueryRecord;
    const split = lengthSplit(gene, q);
    expect(split).toEqual({
      transcriptId: "ENST00000311936",
      maneLength: 188,
      uniprotLength: 189,
      uniprotAcc: "P01116",
    });
  });
});

describe("lock routes", () => {
  test("href and alias", () => {
    expect(lockHref("BRAF", "V600E")).toBe("#/lock/BRAF/V600E");
    expect(resolveLockAlias("BRAF V600E", [braf()])).toEqual({ gene: "BRAF", mut: "V600E" });
  });
});
