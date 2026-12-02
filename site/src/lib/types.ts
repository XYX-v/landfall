export type PocketSource = "experimental" | "fpocket" | "p2rank" | "landfall";

export type ExperimentalPocket = {
  source?: string;
  comp_id: string;
  asym_id?: string;
  kind?: string;
  name?: string | null;
  n_ligand_atoms?: number;
  radius_angstrom?: number;
  n_residues?: number;
  residues?: Array<{
    chain?: string;
    auth_seq_id?: number | null;
    label_seq_id?: number | null;
    comp?: string;
    uniprot_acc?: string | null;
    uniprot_pos?: number | null;
    min_dist?: number;
  }>;
  mutation?: {
    uniprot_pos: number;
    in_pocket: boolean;
    min_dist_to_ligand?: number | null;
    min_dist_to_center?: number | null;
  } | null;
  id?: string;
  score?: number | null;
  probability?: number | null;
  volume?: number | null;
  center?: { x: number; y: number; z: number } | null;
};

export type ChemblActivity = {
  chembl_id: string;
  pref_name?: string | null;
  max_phase?: number | null;
  pchembl?: number | null;
  standard_type?: string | null;
  standard_units?: string | null;
  assay_chembl_id?: string | null;
  mutation?: string | null;
};

export type ChemblPair = {
  chembl_id: string;
  pref_name?: string | null;
  max_phase?: number | null;
  standard_type?: string | null;
  wt_pchembl?: number | null;
  mut_pchembl?: number | null;
  delta_pchembl?: number | null;
  mutation?: string | null;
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
  source?: "experiment" | "prediction" | string;
  split?: string | null;
  predictor?: string | null;
};

export type GnomadPop = {
  id: string;
  ac?: number | null;
  an?: number | null;
  af?: number | null;
};

export type GnomadCounts = {
  ac?: number | null;
  an?: number | null;
  af?: number | null;
  filters?: string[];
  populations?: GnomadPop[];
};

export type GnomadStripSite = {
  protein_pos: number;
  variant_id?: string;
  pos?: number;
  ref?: string;
  alt?: string;
  ac?: number | null;
  an?: number | null;
  af?: number | null;
  nhomalt?: number | null;
  filter?: string | null;
  consequence?: string | null;
};

export type GtexTissue = {
  tissue: string;
  median_tpm: number;
  n_samples?: number;
};

export type GtexIsoform = {
  transcript_id: string;
  gtex_id?: string | null;
  gene_id?: string | null;
  found: boolean;
  n_samples?: number;
  n_tissues?: number;
  tissues?: GtexTissue[];
};

export type AmStripSite = {
  protein_pos: number;
  am_pathogenicity?: number | null;
  am_class?: string | null;
  protein_variant?: string | null;
  n_snv?: number;
};

export type CoordLock = {
  genome: string;
  cdna: string;
  uniprot: string;
  structure: string;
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

export type DemoQuery = {
  query: string;
  status: string;
  parsed?: {
    kind?: string;
    raw?: string;
    gene?: string | null;
    aa_pos?: number | null;
    aa_ref?: string | null;
    aa_alt?: string | null;
    rsid?: string | null;
    transcript?: string | null;
  };
  gene?: string;
  active_transcript_id?: string | null;
  consequences?: Consequence[];
  coord_lock?: CoordLock | null;
  mapping_note?: string | null;
  clinvar_at_site?: Array<{
    clinvar_id: string;
    clnsig?: string | null;
    stars?: number | null;
    pos: number;
    ref: string;
    alt: string;
  }>;
  alphamissense_at_site?: {
    found?: boolean;
    protein_variant?: string | null;
    protein_pos?: number | null;
    am_pathogenicity?: number | null;
    am_class?: string | null;
    transcript_id?: string | null;
  } | null;
  gnomad_at_site?: {
    variant_id?: string;
    dataset?: string;
    found?: boolean;
    error?: string | null;
    chosen?: "exome" | "genome" | null;
    exome?: GnomadCounts | null;
    genome?: GnomadCounts | null;
  } | null;
};

export type ExonSpan = {
  chrom: string;
  start: number;
  end: number;
  strand: number;
  cds_start: number | null;
  cds_end: number | null;
};

export type TranscriptJson = {
  transcript_id: string;
  protein_id: string | null;
  is_mane_select: boolean;
  matches_uniprot_sequence: boolean;
  chrom: string;
  strand: number;
  cds_length: number;
  protein_length: number;
  exons: ExonSpan[];
  cds: string;
  protein: string;
};

export type GeneBundle = {
  symbol: string;
  assembly: string;
  retrieved_at: string;
  gene: {
    id: string;
    chrom: string;
    start: number;
    end: number;
    strand: number;
  };
  uniprot: {
    accession: string;
    id?: string;
    length?: number;
    features: Array<{ type: string; begin: number; end: number; description?: string | null }>;
  };
  transcripts: TranscriptJson[];
  clinvar: {
    n_records_in_geneinfo: number;
    n_snv_mapped_to_active_isoform: number;
    lollipops: Array<{
      protein_pos: number;
      clnsig?: string | null;
      stars?: number | null;
    }>;
  };
  gnomad?: {
    dataset?: string;
    vcf?: string;
    constraint?: {
      found?: boolean;
      gene_id?: string | null;
      oe_lof?: number | null;
      oe_lof_upper?: number | null;
      pLI?: number | null;
      mis_z?: number | null;
      error?: string | null;
    };
    strip?: {
      release?: string;
      contig?: string;
      start?: number;
      end?: number;
      transcript_id?: string | null;
      n_in_window?: number;
      n_on_strip?: number;
      bytes_fetched?: number;
      sites?: GnomadStripSite[];
    };
  };
  alphamissense?: {
    source?: string;
    uniprot?: string;
    n_snv?: number;
    n_positions?: number;
    transcript_id?: string | null;
    strip?: AmStripSite[];
    at_query?: {
      found?: boolean;
      protein_variant?: string | null;
      protein_pos?: number | null;
      am_pathogenicity?: number | null;
      am_class?: string | null;
    };
    saturation?: {
      source?: string;
      amino_acids?: string;
      length?: number;
      n_cells?: number;
      wt?: string;
      scores?: Array<Array<number | null>>;
      classes?: Array<Array<string | null>>;
    };
  };
  gtex?: {
    name: string;
    description: string;
    tissues: GtexTissue[];
    isoforms?: {
      source?: string;
      release?: string;
      transcripts?: GtexIsoform[];
    };
  } | null;
  structure?: {
    locks?: Record<string, string>;
    alphafold?: { model_id?: string; cif_url?: string | null; public_cif?: string | null };
    experimental?: {
      pdb_id?: string | null;
      chain_id?: string | null;
      auth_seq_id?: number | null;
      label_seq_id?: number | null;
      public_cif?: string | null;
      pockets?: {
        cif_name?: string;
        method?: string;
        n_polymer_atoms?: number;
        n_ligand_groups?: number;
        note?: string | null;
        pockets?: ExperimentalPocket[];
      };
    } | null;
    residues?: Array<{
      uniprot_pos: number;
      alphafold_resnum?: number | null;
      pdb_id?: string | null;
      chain_id?: string | null;
      auth_seq_id?: number | null;
      label_seq_id?: number | null;
    }>;
    predicted?: {
      model?: string;
      mutation_uniprot?: number | null;
      fpocket?: { status?: string; n_pockets?: number; pockets?: ExperimentalPocket[]; overlap_top3?: { recall?: number | null } };
      p2rank?: { status?: string; n_pockets?: number; pockets?: ExperimentalPocket[]; overlap_top3?: { recall?: number | null } };
      landfall?: {
        status?: string;
        note?: string;
        model_version?: string | null;
        data_version?: string | null;
        git_commit?: string | null;
        n_pockets?: number;
        threshold?: number;
        pockets?: ExperimentalPocket[];
        overlap_top3?: { recall?: number | null; n_overlap?: number | null };
      };
    };
  };
  models?: {
    l1?: {
      status?: string;
      model_version?: string | null;
      data_version?: string | null;
      git_commit?: string | null;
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
    l2?: {
      status?: string;
      model_version?: string | null;
      data_version?: string | null;
      git_commit?: string | null;
    };
    l3?: {
      status?: string;
      model_version?: string | null;
      data_version?: string | null;
      git_commit?: string | null;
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
    primary?: {
      tid?: number;
      chembl_id?: string;
      pref_name?: string;
      target_type?: string;
      organism?: string;
    } | null;
    n_other_targets?: number;
    other_targets?: Array<{ chembl_id?: string; pref_name?: string; target_type?: string }>;
    mutation?: string | null;
    activities?: ChemblActivity[];
    pairs?: ChemblPair[];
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
  l3_gate?: {
    n_triplets?: number | null;
    result?: string | null;
    rule?: string | null;
  };
  vep_compare?: {
    n_compared?: number | null;
    n_concordant?: number | null;
    concordance?: number | null;
    target?: number | null;
    pass?: boolean | null;
    vep_coding?: {
      n_compared?: number | null;
      n_concordant?: number | null;
      concordance?: number | null;
      target?: number | null;
      pass?: boolean | null;
      definition?: string | null;
    };
  };
  sifts_check?: {
    n_compared?: number | null;
    n_concordant?: number | null;
    concordance?: number | null;
    target?: number | null;
    pass?: boolean | null;
  };
  l1?: {
    model_version?: string | null;
    n_test?: number | null;
    gbdt_auroc?: number | null;
    gbdt_auprc?: number | null;
    gnn_auroc?: number | null;
    gnn_auprc?: number | null;
    gbdt_auroc_ci?: number[] | null;
    gnn_auroc_ci?: number[] | null;
    gbdt_brier?: number | null;
    gnn_brier?: number | null;
    am_auroc?: number | null;
    loeuf_auroc?: number | null;
    clinvar_af_auroc?: number | null;
    ablation?: Record<string, { auroc?: number | null; auprc?: number | null }>;
    calibration_gbdt?: Array<{
      bin_left?: number;
      bin_right?: number;
      mean_pred?: number;
      frac_pos?: number;
      n?: number;
    }>;
    roc?: Array<{ x: number; y: number }>;
    pr?: Array<{ x: number; y: number }>;
    set_sizes?: Array<{ size: number; n: number }>;
    fail_cases?: Array<{
      symbol?: string | null;
      protein_pos?: number | null;
      aa_ref?: string | null;
      aa_alt?: string | null;
      y?: number | null;
      p?: number | null;
      kind?: string | null;
    }>;
  };
  l1_evo?: {
    model_version?: string | null;
    n?: number | null;
    source?: string | null;
    official_test_used?: boolean | null;
    roc?: Array<{ x: number; y: number }>;
    pr?: Array<{ x: number; y: number }>;
    set_sizes?: Array<{ size: number; n: number }>;
    calibration_gbdt?: Array<{
      bin_left?: number;
      bin_right?: number;
      mean_pred?: number;
      frac_pos?: number;
      n?: number;
    }>;
    eval_coverage?: number | null;
    mean_set_size?: number | null;
    oof_brier?: number | null;
    status?: string | null;
  };
  l2?: {
    model_version?: string | null;
    n_test?: number | null;
    gbdt_auroc?: number | null;
    gbdt_auprc?: number | null;
    gnn_auroc?: number | null;
    gnn_auprc?: number | null;
    fpocket_auroc?: number | null;
    p2rank_auroc?: number | null;
    n_test_genes?: number | null;
    mean_pocket_recall?: number | null;
    b0_conservation_auroc?: number | null;
    metal_n_residues?: number | null;
    metal_n_genes?: number | null;
    frozen_test_use_count?: number | null;
    gbdt_auroc_ci?: number[] | null;
    gbdt_auprc_ci?: number[] | null;
    fpocket_auprc?: number | null;
    p2rank_auprc?: number | null;
    external_auroc?: number | null;
    external_auprc?: number | null;
    external_n_proteins?: number | null;
    external_n?: number | null;
    pocket_center_hit?: string | null;
    parent_model?: string | null;
    note?: string | null;
  };
  l3?: {
    model_version?: string | null;
    n_labelled?: number | null;
    n_targets?: number | null;
    n_scaffolds?: number | null;
    n_test_targets?: number | null;
    n_train_targets?: number | null;
    per_target_test?: Array<{ accession?: string; split?: string; n?: number; n_pos?: number }>;
    target_rule_auroc?: number | null;
    target_rule_auprc?: number | null;
    target_gbdt_auroc?: number | null;
    target_gbdt_auprc?: number | null;
    scaffold_gbdt_auroc?: number | null;
    scaffold_gbdt_auprc?: number | null;
    note?: string | null;
  };
  gold_standard?: { n_mapped?: number | null; n_queries?: number | null };
  superposition?: {
    experimental_rmsd_mean?: number | null;
    n_af?: number | null;
    experimental?: Array<{ accession?: string; rmsd_ca?: number | null; n_pairs?: number | null; status?: string }>;
    alphafold?: Array<{
      accession?: string;
      pdb_id?: string;
      rmsd_ca?: number | null;
      n_pairs?: number | null;
      confidence?: string | null;
      n_centers_within_2A_of_af_ca?: number | null;
      status?: string;
    }>;
    abl1_kinase_domain?: {
      full_rmsd_ca?: number | null;
      domain_rmsd_ca?: number | null;
      domain_range?: number[] | null;
      n_pairs?: number | null;
      reading?: string | null;
      core_reading?: string | null;
    };
  };
  public_reproductions?: Array<{ id?: string; summary?: string }>;
  failed_gates?: Array<{ task?: string; status?: string; summary?: string }>;
  adopted_variants?: Array<{ task?: string; status?: string; summary?: string; model_version?: string | null }>;
  external_checks?: Array<{ id?: string; summary?: string }>;
  pocket_recall_drugs?: Array<{
    label?: string | null;
    symbol?: string | null;
    uniprot?: string | null;
    pdb_id?: string | null;
    n_experimental?: number | null;
    n_experimental_residues?: number | null;
    landfall_recall?: number | null;
    p2rank_recall?: number | null;
    fpocket_recall?: number | null;
    p2rank_recall_top3?: number | null;
    fpocket_recall_top3?: number | null;
    status?: string | null;
  }>;
  l2_evo?: {
    model_version?: string | null;
    n?: number | null;
    n_pos?: number | null;
    n_neg?: number | null;
    source?: string | null;
    official_test_used?: boolean | null;
    frozen_test_use_count?: number | null;
    auroc?: number | null;
    auprc?: number | null;
    auroc_ci?: number[] | null;
    auprc_ci?: number[] | null;
    train_fold_auprc?: number | null;
    train_fold_id?: string | null;
    roc?: Array<{ x: number; y: number }>;
    pr?: Array<{ x: number; y: number }>;
    status?: string | null;
    note?: string | null;
  };
  l2_external?: {
    model_version?: string | null;
    source?: string | null;
    official_test_used?: boolean | null;
    frozen_32_scored?: boolean | null;
    n_proteins?: number | null;
    n?: number | null;
    n_pos?: number | null;
    auroc?: number | null;
    auprc?: number | null;
    auroc_ci?: number[] | null;
    auprc_ci?: number[] | null;
    mean_per_protein_auprc?: number | null;
    p2rank_auroc?: number | null;
    p2rank_auprc?: number | null;
    fpocket_auroc?: number | null;
    fpocket_auprc?: number | null;
    fpocket_unavailable?: boolean | null;
    delta_vs_frozen32_auprc?: number | null;
    note?: string | null;
  };
  l3_examples?: Array<{
    symbol?: string;
    accession?: string;
    mutation?: string;
    split?: string;
    n_pairs_all?: number;
    n_pos_all?: number;
    impacts?: ChemblImpact[];
  }>;
};

export type DemoBundle = {
  index: DemoIndex;
  queries: DemoQuery[];
  genes: Record<string, GeneBundle>;
};
