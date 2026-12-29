export type Transcript = {
  transcript_id: string;
  protein_id: string | null;
  is_mane_select: boolean;
  matches_uniprot_sequence: boolean;
  chrom: string;
  strand: number;
  cds_length: number;
  protein_length: number;
  exons: Array<{ chrom: string; start: number; end: number; strand: number; cds_start: number | null; cds_end: number | null }>;
  cds: string;
  protein: string;
};

export type Consequence = {
  transcript_id: string;
  is_mane: boolean;
  hgvs_c: string | null;
  hgvs_p: string | null;
  so_term: string;
  codon_ref: string | null;
  codon_alt: string | null;
  aa_ref: string | null;
  aa_alt: string | null;
  protein_pos: number | null;
  in_cds: boolean;
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  note?: string | null;
};

export type CoordLock = { genome: string; cdna: string; uniprot: string; structure: string };

export type QueryRecord = {
  query: string;
  parsed: {
    kind: string;
    raw: string;
    gene: string | null;
    aa_pos: number | null;
    aa_ref: string | null;
    aa_alt: string | null;
    chrom: string | null;
    pos: number | null;
    ref: string | null;
    alt: string | null;
    transcript: string | null;
    rsid: string | null;
    clinvar_id: string | null;
  };
  status: string;
  gene: string;
  active_transcript_id: string | null;
  consequences: Consequence[];
  coord_lock: CoordLock | null;
  residue_hit?: {
    uniprot_pos: number;
    alphafold_resnum: number | null;
    alphafold_id: string | null;
    pdb_id: string | null;
    chain_id: string | null;
    auth_seq_id: number | null;
    label_seq_id: number | null;
    note?: string | null;
  } | null;
  mapping_note?: string | null;
  ensembl_map_check?: {
    payload?: unknown;
    meta?: {
      url?: string | null;
      status?: number | null;
      content_type?: string | null;
      retrieved_at?: string | null;
      bytes?: number | null;
    } | null;
  } | null;
  clinvar_at_site?: Array<{ clinvar_id: string; clnsig?: string | null; stars?: number | null; pos: number; ref: string; alt: string }>;
  gnomad_at_site?: {
    variant_id?: string;
    dataset?: string;
    found?: boolean;
    error?: string | null;
    chosen?: "exome" | "genome" | null;
    exome?: { ac?: number | null; an?: number | null; af?: number | null; filters?: string[]; populations?: Array<{ id: string; ac?: number | null; an?: number | null; af?: number | null }> } | null;
    genome?: { ac?: number | null; an?: number | null; af?: number | null; filters?: string[]; populations?: Array<{ id: string; ac?: number | null; an?: number | null; af?: number | null }> } | null;
  } | null;
  alphamissense_at_site?: {
    found?: boolean;
    protein_variant?: string | null;
    protein_pos?: number | null;
    am_pathogenicity?: number | null;
    am_class?: string | null;
    transcript_id?: string | null;
  } | null;
};

export type Pocket = {
  source?: string;
  comp_id?: string;
  asym_id?: string;
  kind?: string;
  name?: string | null;
  n_ligand_atoms?: number;
  radius_angstrom?: number;
  n_residues?: number;
  residues?: Array<{ chain?: string; auth_seq_id?: number | null; label_seq_id?: number | null; comp?: string; uniprot_acc?: string | null; uniprot_pos?: number | null; min_dist?: number }>;
  mutation?: { uniprot_pos: number; in_pocket: boolean; min_dist_to_ligand?: number | null; min_dist_to_center?: number | null } | null;
  id?: string;
  score?: number | null;
  probability?: number | null;
  volume?: number | null;
  center?: { x: number; y: number; z: number } | null;
};

export type ChemblImpact = {
  chembl_id?: string | null;
  pref_name?: string | null;
  mutation?: string | null;
  standard_type?: string | null;
  wt_pchembl?: number | null;
  mut_pchembl?: number | null;
  delta_pchembl?: number | null;
  y?: number | null;
  abs_delta_volume?: number | null;
  p_gbdt?: number | null;
  source?: string;
  split?: string | null;
  predictor?: string | null;
};

export type GeneBundle = {
  symbol: string;
  assembly: string;
  retrieved_at: string;
  gene: { id: string; chrom: string; start: number; end: number; strand: number };
  uniprot: { accession: string; id?: string; length?: number; features: Array<{ type: string; begin: number; end: number; description?: string | null }> };
  transcripts: Transcript[];
  clinvar: { n_records_in_geneinfo: number; n_snv_mapped_to_active_isoform: number; lollipops: Array<{ protein_pos: number; clnsig?: string | null; stars?: number | null }>; sites?: Record<string, { clinvar_id?: string; clnsig?: string | null; stars?: number | null; pos: number; ref: string; alt: string }> };
  gnomad?: {
    dataset?: string;
    vcf?: string;
    constraint?: { found?: boolean; gene_id?: string | null; oe_lof?: number | null; oe_lof_upper?: number | null; pLI?: number | null; mis_z?: number | null; error?: string | null };
    strip?: { release?: string; contig?: string; start?: number; end?: number; transcript_id?: string | null; n_in_window?: number; n_on_strip?: number; sites?: Array<{ protein_pos: number; variant_id?: string; pos?: number; ref?: string; alt?: string; ac?: number | null; an?: number | null; af?: number | null; nhomalt?: number | null; filter?: string | null; consequence?: string | null }> };
  };
  alphamissense?: {
    source?: string;
    uniprot?: string;
    n_snv?: number;
    n_positions?: number;
    transcript_id?: string | null;
    strip?: Array<{ protein_pos: number; am_pathogenicity?: number | null; am_class?: string | null; protein_variant?: string | null; n_snv?: number }>;
    at_query?: { found?: boolean; protein_variant?: string | null; protein_pos?: number | null; am_pathogenicity?: number | null; am_class?: string | null };
    saturation?: { source?: string; amino_acids?: string; length?: number; n_cells?: number; wt?: string; scores?: Array<Array<number | null>>; classes?: Array<Array<string | null>> };
  };
  gtex?: {
    name: string;
    description: string;
    tissues: Array<{ tissue: string; median_tpm: number; n_samples?: number }>;
    isoforms?: { source?: string; release?: string; transcripts?: Array<{ transcript_id: string; gtex_id?: string | null; gene_id?: string | null; found: boolean; n_samples?: number; n_tissues?: number; tissues?: Array<{ tissue: string; median_tpm: number; n_samples?: number }> }> };
  } | null;
  structure?: {
    locks?: Record<string, string>;
    alphafold?: { model_id?: string; cif_url?: string | null; public_cif?: string | null; ok?: boolean };
    experimental?: {
      pdb_id?: string | null;
      chain_id?: string | null;
      auth_seq_id?: number | null;
      label_seq_id?: number | null;
      public_cif?: string | null;
      pockets?: { cif_name?: string; method?: string; n_polymer_atoms?: number; n_ligand_groups?: number; note?: string | null; pockets?: Pocket[] };
    } | null;
    residues?: Array<{ uniprot_pos: number; alphafold_resnum?: number | null; pdb_id?: string | null; chain_id?: string | null; auth_seq_id?: number | null; label_seq_id?: number | null }>;
    predicted?: {
      model?: string;
      mutation_uniprot?: number | null;
      fpocket?: { status?: string; n_pockets?: number; pockets?: Pocket[]; overlap_top3?: { recall?: number | null } };
      p2rank?: { status?: string; n_pockets?: number; pockets?: Pocket[]; overlap_top3?: { recall?: number | null } };
      landfall?: { status?: string; note?: string; model_version?: string | null; n_pockets?: number; threshold?: number; pockets?: Pocket[]; overlap_top3?: { recall?: number | null; n_overlap?: number | null } };
    };
  };
  models?: {
    l1?: {
      status?: string;
      model_version?: string | null;
      note?: string;
      at_query?: {
        protein_pos?: number | null;
        aa_ref?: string | null;
        aa_alt?: string | null;
        y?: number | null;
        p_gbdt?: number | null;
        p_gnn?: number | null;
        am_pathogenicity?: number | null;
        origin?: string | null;
        neighbors_10A?: number[];
        uniprot_domain?: { type?: string; begin?: number; end?: number; description?: string | null } | null;
        predicted_binding?: boolean;
        experimental_binding?: boolean;
        interval_note?: string | null;
      } | null;
    };
    l2?: { status?: string; model_version?: string | null };
    l3?: {
      status?: string;
      model_version?: string | null;
      split?: string | null;
      predictor?: string | null;
      n_impacts?: number | null;
      n_experiment?: number | null;
      n_drop10?: number | null;
      mutations?: string[];
      note?: string;
    };
  };
  active_transcript_id?: string | null;
  chembl?: {
    uniprot?: string;
    release?: string | null;
    license?: string;
    primary?: { tid?: number; chembl_id?: string; pref_name?: string; target_type?: string; organism?: string } | null;
    n_other_targets?: number;
    other_targets?: Array<{ chembl_id?: string; pref_name?: string; target_type?: string }>;
    mutation?: string | null;
    activities?: Array<{ chembl_id: string; pref_name?: string | null; max_phase?: number | null; pchembl?: number | null; standard_type?: string | null; standard_units?: string | null; assay_chembl_id?: string | null; mutation?: string | null }>;
    pairs?: Array<{ chembl_id: string; pref_name?: string | null; max_phase?: number | null; standard_type?: string | null; standard_units?: string | null; wt_pchembl?: number | null; mut_pchembl?: number | null; delta_pchembl?: number | null; mutation?: string | null; method?: string | null }>;
    impacts?: ChemblImpact[];
    method?: string;
    note?: string;
  };
};

export type DemoIndex = {
  assembly: string;
  built_at: string;
  genes: string[];
  queries: string[];
  chembl_release?: string | null;
  l1?: {
    model_version?: string;
    n_test?: number;
    gbdt_auroc?: number;
    gbdt_auprc?: number;
    am_auroc?: number;
    roc?: Array<{ x: number; y: number }>;
    pr?: Array<{ x: number; y: number }>;
    calibration_gbdt?: Array<{ bin_left: number; bin_right: number; mean_pred: number; frac_pos: number; n: number }>;
  };
  l1_evo?: {
    model_version?: string;
    n?: number;
    source?: string;
    official_test_used?: boolean;
    roc?: Array<{ x: number; y: number }>;
    pr?: Array<{ x: number; y: number }>;
    calibration_gbdt?: Array<{ bin_left: number; bin_right: number; mean_pred: number; frac_pos: number; n: number }>;
    eval_coverage?: number;
    oof_brier?: number;
  };
  l2_evo?: { model_version?: string; n?: number; n_pos?: number; n_neg?: number; source?: string; official_test_used?: boolean; frozen_test_use_count?: number; auroc?: number; auprc?: number };
  l2_external?: { model_version?: string; n_proteins?: number; n?: number; n_pos?: number; auroc?: number; auprc?: number; p2rank_auprc?: number; fpocket_unavailable?: boolean; delta_vs_frozen32_auprc?: number };
  failed_gates?: Array<{ task?: string; status?: string; summary?: string }>;
  adopted_variants?: Array<{ task?: string; status?: string; summary?: string; model_version?: string | null }>;
  external_checks?: Array<{ id?: string; summary?: string }>;
  superposition?: {
    experimental_rmsd_mean?: number;
    n_af?: number;
    alphafold?: Array<{ accession?: string; pdb_id?: string; rmsd_ca?: number; n_pairs?: number; confidence?: string | null; n_centers_within_2A_of_af_ca?: number }>;
    abl1_kinase_domain?: { full_rmsd_ca?: number; domain_rmsd_ca?: number; domain_range?: number[]; reading?: string | null; core_reading?: string | null } | null;
  };
  pocket_recall_drugs?: Array<{ label?: string; symbol?: string; pdb_id?: string; n_experimental?: number; landfall_recall?: number; fpocket_recall?: number; p2rank_recall?: number }>;
  l3_examples?: Array<{ symbol?: string; accession?: string; mutation?: string; split?: string; n_pairs_all?: number; n_pos_all?: number; impacts?: ChemblImpact[] }>;
  gold_standard?: { n_mapped?: number; n_queries?: number };
};

export type L1ScoreFile = {
  symbol: string;
  uniprot: string;
  model_version: string;
  predictor: string;
  n: number;
  note?: string;
  cells: Array<{ pos: number; wt?: string; alt: string; p_gbdt?: number | null }>;
};

export type L2ScoreFile = {
  symbol: string;
  uniprot: string;
  model_version: string;
  predictor: string;
  n: number;
  n_missing?: number | null;
  missing?: number[] | null;
  note?: string;
  residues: Array<{ pos: number; p_gbdt?: number | null }>;
};

export type StructurePayload = {
  symbol: string;
  uniprot: string;
  length: number;
  af: {
    model_id: string;
    source_url: string | null;
    source_file: string;
    numbering: string;
    color_field: string;
    n_ca: number;
    coverage: number;
    mean_plddt: number | null;
    ca: Array<[number, number, number, number, number | null]>;
  } | null;
  xp: {
    pdb_id: string;
    source_file: string;
    numbering: string;
    n_ca: number;
    coverage: number;
    chain: string;
    ligands_method: string;
    ligands: Array<{ comp: string; asym: string; name: string | null; atoms: Array<[number, number, number]> }>;
    ca: Array<[number, number | null, string, number, number, number]>;
  } | null;
};

export type CoverageFile = {
  source: string;
  derived: string;
  n_queries: number;
  n_genes: number;
  genes_without_query: string[];
  fields: Record<string, { present: number; missing: number }>;
  note?: string;
};

export type Meta = any;
