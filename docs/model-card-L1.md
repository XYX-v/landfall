# Model card L1 — structure-aware missense pathogenicity

- model_version: `l1-small-0.3`
- data_version: `d51dffccecae594b`
- git_commit: `None`
- config: `configs/l1_small.yaml`
- trained_at: 2026-11-18T18:55:20+00:00

## Task
Predict ClinVar P/LP vs B/LB for ≥2-star missense SNVs. Split unit is a 4-mer min-containment sequence cluster (threshold 0.12), not a random variant split.

## Labels
- source: ClinVar GRCh38 VCF; mapped on GENCODE v47 MANE Select + Ensembl CDS FASTA; kept only if AlphaFold sequence matches the wild-type amino acid.
- n_labelled: 12545; n_train: 9227; n_test: 3318
- mapping stats: `{"n_input": 16262, "n_mapped": 12545, "n_unmapped": 619, "n_aa_mismatch": 3098}`

## Leakage
- Features in C and GNN do **not** include ClinVar labels or AlphaMissense scores.
- AlphaMissense is baseline B (external) and optional C+AM ensemble, labelled as 集成.
- Per-variant gnomAD v4 AF is not a training feature. `results/l1_af_rule.json` is a separate GraphQL rule: orientation inverted on 901 train variants with an allele number (train AUROC 0.878). The query then hit HTTP 429. Test AUROC/AUPRC 0.905/0.819 is only the 474 test variants that returned a frequency (176 positive / 298 negative). 426 queried test variants were not found and were left missing, not AF=0. 2418 test variants were not queried. This does not replace the frozen test.
- Split-conformal check on an inner train fold (`results/l1_conformal.json`): 90% residual quantile q=0.783, inner-eval coverage 0.942 on 2057 rows. Coverage is high only because the interval is wider than 0.5, so the product shows 区间未校准 and does not print a per-variant interval. Official test clusters were not used.

## Test (once)
- A1 LOEUF rule AUROC/AUPRC: 0.7600525832227855 / 0.8435706866309991 (CI AUROC 0.739–0.782). Gene-level prior; not per-variant gnomAD AF (genome VCF not downloaded).
- A2 ClinVar-embedded pop AF AUROC/AUPRC: 0.19129561078794288 / 0.17526071093989445 (n=1225). Spec AF-threshold approximation; low AUROC means raw AF is not oriented as a pathogenicity score on this incomplete subset.
- B AlphaMissense AUROC/AUPRC: 0.9607080298472014 / 0.9787522216283748 (n=3317, CI AUROC 0.954–0.967) — external baseline, not a C/GNN feature
- C GBDT AUROC/AUPRC: 0.9000035429131231 / 0.9431095614414695 (CI AUROC 0.888–0.910). Brier 0.11782309017931468
- D GNN AUROC/AUPRC: 0.9112994622599417 / 0.9503486839774538 (CI AUROC 0.900–0.920). Brier 0.11349224773214615
- Calibration bins: `results/models/l1/metrics.json` → `test.calibration_C_gbdt` / `test.calibration_D_gnn`
- UniProt domain is shown in the product for the query residue and is **not** a training feature.

## Fail cases (GBDT, 20 highest |y−p|)
From `results/models/l1/metrics.json` `fail_cases` (first 20): NSD1 R2219H fn; TSC2 S1095N fn; MSH2 L376S fp; IDUA V322E fp; MYOC V329M fp; IDUA G116R fp; DMD L1677V fp; and the remainder in that JSON array. Product eval tab links only when the gene is in the demo set.

## Limits
- Test genes: ["ABL1", "ALK", "ATP7B", "CAPN3", "CLCN1", "DMD", "DNAH5", "DYNC1H1", "DYSF", "EHMT1", "ENG", "FANCA", "FLNA", "GAA", "GCK", "GJB2", "GRIN2A", "GRIN2B", "HNF1A", "IDUA", "KCNQ1", "KCNT1", "MLH1", "MSH2", "MSH6", "MYOC", "NSD1", "PTEN", "SETBP1", "SOD1", "SPAST", "TSC2", "VWF"]
- LOEUF is a gene-level prior; within-gene AUROC is undefined. Orientation was chosen on train clusters only.
- With few test genes, do not conclude that the structure GNN is stably better than GBDT.
- Demo BRAF/EGFR/KRAS have a GBDT 20×L missense table under `demo-data/scores/`; that is not a 250-gene panel.

## Ablation (GBDT, same test split)
{
  "no_structure": {
    "n": 3318,
    "n_pos": 2229,
    "n_neg": 1089,
    "auroc": 0.7388823592176094,
    "auprc": 0.8483568803430358,
    "params": {
      "max_depth": 3,
      "learning_rate": 0.08,
      "max_iter": 120,
      "seed": 20261119
    }
  },
  "no_pocket": {
    "n": 3318,
    "n_pos": 2229,
    "n_neg": 1089,
    "auroc": 0.8980876920433999,
    "auprc": 0.9411390605413561,
    "params": {
      "max_depth": 3,
      "learning_rate": 0.05,
      "max_iter": 160,
      "seed": 20261119
    }
  },
  "no_plddt": {
    "n": 3318,
    "n_pos": 2229,
    "n_neg": 1089,
    "auroc": 0.9021449455194714,
    "auprc": 0.9454983913053394,
    "params": {
      "max_depth": 3,
      "learning_rate": 0.08,
      "max_iter": 120,
      "seed": 20261119
    }
  },
  "no_evo": {
    "n": 3318,
    "n_pos": 2229,
    "n_neg": 1089,
    "auroc": 0.8946257303653609,
    "auprc": 0.9388025627645307,
    "params": {
      "max_depth": 3,
      "learning_rate": 0.08,
      "max_iter": 120,
      "seed": 20261119
    }
  }
}

## Per-gene test (GBDT)
[
  {
    "n": 60,
    "n_pos": 11,
    "n_neg": 49,
    "auroc": 0.9888682745825603,
    "auprc": 0.9606060606060607,
    "group": "ABL1",
    "n_labelled": 60
  },
  {
    "n": 28,
    "n_pos": 1,
    "n_neg": 27,
    "auroc": 0.9259259259259259,
    "auprc": 0.3333333333333333,
    "group": "ALK",
    "n_labelled": 28
  },
  {
    "n": 143,
    "n_pos": 132,
    "n_neg": 11,
    "auroc": 0.8746556473829201,
    "auprc": 0.9861980187628399,
    "group": "ATP7B",
    "n_labelled": 143
  },
  {
    "n": 87,
    "n_pos": 78,
    "n_neg": 9,
    "auroc": 0.7663817663817664,
    "auprc": 0.9674723226947243,
    "group": "CAPN3",
    "n_labelled": 87
  },
  {
    "n": 70,
    "n_pos": 63,
    "n_neg": 7,
    "auroc": 0.8956916099773242,
    "auprc": 0.9864945925268053,
    "group": "CLCN1",
    "n_labelled": 70
  },
  {
    "n": 74,
    "n_pos": 5,
    "n_neg": 69,
    "auroc": 0.6115942028985507,
    "auprc": 0.2027267871017871,
    "group": "DMD",
    "n_labelled": 74
  },
  {
    "n": 29,
    "n_pos": 1,
    "n_neg": 28,
    "auroc": 0.7142857142857143,
    "auprc": 0.1111111111111111,
    "group": "DNAH5",
    "n_labelled": 29
  },
  {
    "n": 32,
    "n_pos": 15,
    "n_neg": 17,
    "auroc": 0.8137254901960784,
    "auprc": 0.745096385096385,
    "group": "DYNC1H1",
    "n_labelled": 32
  },
  {
    "n": 13,
    "n_pos": 10,
    "n_neg": 3,
    "auroc": 0.7666666666666667,
    "auprc": 0.9063455988455987,
    "group": "DYSF",
    "n_labelled": 13
  },
  {
    "n": 102,
    "n_pos": 7,
    "n_neg": 95,
    "auroc": 0.9879699248120302,
    "auprc": 0.7968253968253969,
    "group": "EHMT1",
    "n_labelled": 102
  },
  {
    "n": 84,
    "n_pos": 39,
    "n_neg": 45,
    "auroc": 0.8541310541310541,
    "auprc": 0.8608653882624054,
    "group": "ENG",
    "n_labelled": 84
  },
  {
    "n": 59,
    "n_pos": 27,
    "n_neg": 32,
    "auroc": 0.7638888888888888,
    "auprc": 0.7623654964346609,
    "group": "FANCA",
    "n_labelled": 59
  },
  {
    "n": 88,
    "n_pos": 9,
    "n_neg": 79,
    "auroc": 0.8888888888888888,
    "auprc": 0.48589214972916167,
    "group": "FLNA",
    "n_labelled": 88
  },
  {
    "n": 183,
    "n_pos": 163,
    "n_neg": 20,
    "auroc": 0.93420245398773,
    "auprc": 0.990899305872743,
    "group": "GAA",
    "n_labelled": 183
  },
  {
    "n": 339,
    "n_pos": 330,
    "n_neg": 9,
    "auroc": 0.9582491582491582,
    "auprc": 0.9988042821312008,
    "group": "GCK",
    "n_labelled": 339
  },
  {
    "n": 80,
    "n_pos": 72,
    "n_neg": 8,
    "auroc": 0.7569444444444444,
    "auprc": 0.9626795598333884,
    "group": "GJB2",
    "n_labelled": 80
  },
  {
    "n": 76,
    "n_pos": 42,
    "n_neg": 34,
    "auroc": 0.9698879551820728,
    "auprc": 0.9782816440757753,
    "group": "GRIN2A",
    "n_labelled": 76
  },
  {
    "n": 79,
    "n_pos": 51,
    "n_neg": 28,
    "auroc": 0.969187675070028,
    "auprc": 0.9854255074834231,
    "group": "GRIN2B",
    "n_labelled": 79
  },
  {
    "n": 153,
    "n_pos": 120,
    "n_neg": 33,
    "auroc": 0.943939393939394,
    "auprc": 0.9844361174537295,
    "group": "HNF1A",
    "n_labelled": 153
  },
  {
    "n": 85,
    "n_pos": 70,
    "n_neg": 15,
    "auroc": 0.8947619047619049,
    "auprc": 0.9765105618516867,
    "group": "IDUA",
    "n_labelled": 85
  },
  {
    "n": 146,
    "n_pos": 137,
    "n_neg": 9,
    "auroc": 0.9643146796431469,
    "auprc": 0.9975314419596979,
    "group": "KCNQ1",
    "n_labelled": 146
  },
  {
    "n": 7,
    "n_pos": 3,
    "n_neg": 4,
    "auroc": 1.0,
    "auprc": 1.0,
    "group": "KCNT1",
    "n_labelled": 7
  },
  {
    "n": 170,
    "n_pos": 138,
    "n_neg": 32,
    "auroc": 0.856544384057971,
    "auprc": 0.9649479650394609,
    "group": "MLH1",
    "n_labelled": 170
  },
  {
    "n": 180,
    "n_pos": 121,
    "n_neg": 59,
    "auroc": 0.9142036699817901,
    "auprc": 0.9435779894334336,
    "group": "MSH2",
    "n_labelled": 180
  },
  {
    "n": 76,
    "n_pos": 45,
    "n_neg": 31,
    "auroc": 0.8939068100358423,
    "auprc": 0.9341842801252496,
    "group": "MSH6",
    "n_labelled": 76
  },
  {
    "n": 71,
    "n_pos": 46,
    "n_neg": 25,
    "auroc": 0.9704347826086956,
    "auprc": 0.9854765917128465,
    "group": "MYOC",
    "n_labelled": 71
  },
  {
    "n": 133,
    "n_pos": 37,
    "n_neg": 96,
    "auroc": 0.9763513513513514,
    "auprc": 0.9765290358169614,
    "group": "NSD1",
    "n_labelled": 133
  },
  {
    "n": 200,
    "n_pos": 194,
    "n_neg": 6,
    "auroc": 0.9922680412371134,
    "auprc": 0.9997620783025598,
    "group": "PTEN",
    "n_labelled": 200
  },
  {
    "n": 91,
    "n_pos": 8,
    "n_neg": 83,
    "auroc": 0.8825301204819278,
    "auprc": 0.3621240601503759,
    "group": "SETBP1",
    "n_labelled": 91
  },
  {
    "n": 56,
    "n_pos": 56,
    "n_neg": 0,
    "auroc": null,
    "auprc": null,
    "group": "SOD1",
    "n_labelled": 56
  },
  {
    "n": 73,
    "n_pos": 64,
    "n_neg": 9,
    "auroc": 0.9288194444444444,
    "auprc": 0.9898343375994754,
    "group": "SPAST",
    "n_labelled": 73
  },
  {
    "n": 171,
    "n_pos": 72,
    "n_neg": 99,
    "auroc": 0.9372895622895624,
    "auprc": 0.9210562063185513,
    "group": "TSC2",
    "n_labelled": 171
  },
  {
    "n": 80,
    "n_pos": 62,
    "n_neg": 18,
    "auroc": 0.7876344086021505,
    "auprc": 0.9352457836754062,
    "group": "VWF",
    "n_labelled": 80
  }
]

## Conservation
{
  "tool": "panel_cluster_nw",
  "available": true,
  "note": "MMseqs2/HMMER not on PATH. Conservation is Shannon occupancy from Needleman–Wunsch alignments of 4-mer cluster homologs in the training panel only.",
  "n_genes_with_homologs": 22,
  "n_genes": 120
}

## Repeated cluster splits (GBDT only; not the official test number)
{
  "auroc": {
    "mean": 0.9148097307220209,
    "std": 0.018296161192404316,
    "n": 5
  },
  "auprc": {
    "mean": 0.9643696708641615,
    "std": 0.01014639817614829,
    "n": 5
  },
  "repeats": [
    {
      "n": 4286,
      "n_pos": 3070,
      "n_neg": 1216,
      "auroc": 0.9385901069346819,
      "auprc": 0.9709120219515881,
      "seed": 20261136,
      "n_train": 8259,
      "n_test": 4286,
      "test_symbols": [
        "ABL1",
        "ANKRD11",
        "BRCA1",
        "BRCA2",
        "CACNA1A",
        "CACNA1E",
        "CFTR",
        "CLCN1",
        "CRB1",
        "DICER1",
        "DNAH5",
        "F8",
        "FBN1",
        "GLB1",
        "HNF1A",
        "HRAS",
        "IDS",
        "IDUA",
        "KCNH2",
        "KCNQ1",
        "KRAS",
        "LDLR",
        "MSH6",
        "NEB",
        "NF1",
        "NPC1",
        "PTCH1",
        "PTEN",
        "RPGR",
        "SETBP1",
        "SMPD1",
        "TP53",
        "USH2A"
      ]
    },
    {
      "n": 3981,
      "n_pos": 2946,
      "n_neg": 1035,
      "auroc": 0.8907641902063225,
      "auprc": 0.952175806798662,
      "seed": 20261153,
      "n_train": 8564,
      "n_test": 3981,
      "test_symbols": [
        "ABCA4",
        "ABL1",
        "ALPL",
        "BRAF",
        "CAPN3",
        "CDH1",
        "DICER1",
        "DMD",
        "DNAH5",
        "ENG",
        "FLNA",
        "FOXG1",
        "GAA",
        "GJB2",
        "HRAS",
        "KMT2D",
        "KRAS",
        "LDLR",
        "LMNA",
        "MECP2",
        "MET",
        "MLH1",
        "MSH2",
        "NOTCH3",
        "NPC1",
        "NSD1",
        "PIK3CA",
        "PKHD1",
        "RPGR",
        "RYR1",
        "RYR2",
        "SCN1A",
        "SCN2A",
        "SCN5A",
        "SCN8A",
        "TTN",
        "USH2A"
      ]
    },
    {
      "n": 3672,
      "n_pos": 2975,
      "n_neg": 697,
      "auroc": 0.920455252402252,
      "auprc": 0.9780717246778727,
      "seed": 20261170,
      "n_train": 8873,
      "n_test": 3672,
      "test_symbols": [
        "ABCA4",
        "ACADVL",
        "ACVRL1",
        "ALK",
        "ALPL",
        "ARSA",
        "CASR",
        "CFTR",
        "CHD7",
        "CLCN1",
        "COL7A1",
        "DNAH11",
        "DNAH5",
        "FLNA",
        "GCK",
        "GRIN2A",
        "GRIN2B",
        "KCNH2",
        "KMT2D",
        "LDLR",
        "LMNA",
        "MEN1",
        "MYO7A",
        "MYOC",
        "NF1",
        "PIK3CA",
        "PKHD1",
        "POLG",
        "PTEN",
        "TSC2",
        "TTN",
        "USH2A"
      ]
    },
    {
      "n": 4030,
      "n_pos": 2846,
      "n_neg": 1184,
      "auroc": 0.9207496652485233,
      "auprc": 0.9600677936769307,
      "seed": 20261187,
      "n_train": 8515,
      "n_test": 4030,
      "test_symbols": [
        "ACADVL",
        "ALK",
        "ALPL",
        "ATP7B",
        "BRCA1",
        "BRCA2",
        "CHD7",
        "CREBBP",
        "DYNC1H1",
        "EP300",
        "F9",
        "FLNA",
        "GAA",
        "HNF1A",
        "KCNH2",
        "KCNQ2",
        "KCNT1",
        "LMNA",
        "MET",
        "MYOC",
        "NF1",
        "NOTCH3",
        "NPC1",
        "PTCH1",
        "PTEN",
        "RPE65",
        "SCN1A",
        "SCN2A",
        "SCN5A",
        "SCN8A",
        "SETBP1",
        "SLC26A4",
        "SMPD1",
        "TSC2"
      ]
    },
    {
      "n": 2849,
      "n_pos": 2146,
      "n_neg": 703,
      "auroc": 0.903489438818325,
      "auprc": 0.9606210072157537,
      "seed": 20261204,
      "n_train": 9696,
      "n_test": 2849,
      "test_symbols": [
        "ABCA4",
        "ACADVL",
        "ALK",
        "ALPL",
        "BRAF",
        "BRCA2",
        "DICER1",
        "DNAH5",
        "EGFR",
        "F9",
        "FLNA",
        "GCK",
        "GJB2",
        "IDH1",
        "KCNH2",
        "KCNQ2",
        "KCNT1",
        "LMNA",
        "MED13L",
        "MEN1",
        "MET",
        "MSH6",
        "MYOC",
        "NEB",
        "NPC1",
        "NSD1",
        "PTEN",
        "RYR1",
        "RYR2",
        "SMPD1",
        "SOD1",
        "TTN"
      ]
    }
  ]
}

## Hyperparameters
Grid search used GroupKFold on train clusters only. Test clusters were scored once with the chosen setting.
{
  "gbdt": {
    "params": {
      "max_depth": 3,
      "learning_rate": 0.08,
      "max_iter": 120,
      "seed": 20261119
    },
    "inner_auprc": 0.9469029276761011,
    "search": [
      {
        "params": {
          "max_depth": 2,
          "learning_rate": 0.08,
          "max_iter": 80
        },
        "inner_auprc_mean": 0.9407077136560903,
        "n_folds_used": 3
      },
      {
        "params": {
          "max_depth": 3,
          "learning_rate": 0.08,
          "max_iter": 120
        },
        "inner_auprc_mean": 0.9469029276761011,
        "n_folds_used": 3
      },
      {
        "params": {
          "max_depth": 3,
          "learning_rate": 0.05,
          "max_iter": 160
        },
        "inner_auprc_mean": 0.946312873258428,
        "n_folds_used": 3
      }
    ]
  }
}

## Clusters
{
  "c01": [
    "COL1A1",
    "COL1A2",
    "COL2A1",
    "COL3A1",
    "COL4A1",
    "COL4A3",
    "COL4A4",
    "COL4A5"
  ],
  "c02": [
    "SCN1A",
    "SCN2A",
    "SCN5A",
    "SCN8A"
  ],
  "c03": [
    "CACNA1A",
    "CACNA1E"
  ],
  "c04": [
    "CREBBP",
    "EP300"
  ],
  "c05": [
    "GRIN2A",
    "GRIN2B"
  ],
  "c06": [
    "HRAS",
    "KRAS"
  ],
  "c07": [
    "RYR1",
    "RYR2"
  ],
  "c08": [
    "ABCA4"
  ],
  "c09": [
    "ABCD1"
  ],
  "c10": [
    "ABL1"
  ],
  "c11": [
    "ACADVL"
  ],
  "c12": [
    "ACVRL1"
  ],
  "c13": [
    "ALK"
  ],
  "c14": [
    "ALPL"
  ],
  "c15": [
    "ANKRD11"
  ],
  "c16": [
    "ARID1A"
  ],
  "c17": [
    "ARSA"
  ],
  "c18": [
    "ATM"
  ],
  "c19": [
    "ATP7B"
  ],
  "c20": [
    "ATRX"
  ],
  "c21": [
    "BEST1"
  ],
  "c22": [
    "BRAF"
  ],
  "c23": [
    "BRCA1"
  ],
  "c24": [
    "BRCA2"
  ],
  "c25": [
    "CAPN3"
  ],
  "c26": [
    "CASR"
  ],
  "c27": [
    "CDH1"
  ],
  "c28": [
    "CDH23"
  ],
  "c29": [
    "CDKL5"
  ],
  "c30": [
    "CFTR"
  ],
  "c31": [
    "CHD7"
  ],
  "c32": [
    "CLCN1"
  ],
  "c33": [
    "COL7A1"
  ],
  "c34": [
    "CRB1"
  ],
  "c35": [
    "DICER1"
  ],
  "c36": [
    "DMD"
  ],
  "c37": [
    "DNAH11"
  ],
  "c38": [
    "DNAH5"
  ],
  "c39": [
    "DYNC1H1"
  ],
  "c40": [
    "DYSF"
  ],
  "c41": [
    "EGFR"
  ],
  "c42": [
    "EHMT1"
  ],
  "c43": [
    "ENG"
  ],
  "c44": [
    "F8"
  ],
  "c45": [
    "F9"
  ],
  "c46": [
    "FANCA"
  ],
  "c47": [
    "FBN1"
  ],
  "c48": [
    "FLNA"
  ],
  "c49": [
    "FOXG1"
  ],
  "c50": [
    "GAA"
  ],
  "c51": [
    "GBA"
  ],
  "c52": [
    "GCK"
  ],
  "c53": [
    "GJB2"
  ],
  "c54": [
    "GLB1"
  ],
  "c55": [
    "HNF1A"
  ],
  "c56": [
    "IDH1"
  ],
  "c57": [
    "IDS"
  ],
  "c58": [
    "IDUA"
  ],
  "c59": [
    "INF2"
  ],
  "c60": [
    "ITGA2B"
  ],
  "c61": [
    "KCNH2"
  ],
  "c62": [
    "KCNQ1"
  ],
  "c63": [
    "KCNQ2"
  ],
  "c64": [
    "KCNT1"
  ],
  "c65": [
    "KMT2A"
  ],
  "c66": [
    "KMT2B"
  ],
  "c67": [
    "KMT2D"
  ],
  "c68": [
    "LDLR"
  ],
  "c69": [
    "LMNA"
  ],
  "c70": [
    "MECP2"
  ],
  "c71": [
    "MED13L"
  ],
  "c72": [
    "MEN1"
  ],
  "c73": [
    "MET"
  ],
  "c74": [
    "MLH1"
  ],
  "c75": [
    "MSH2"
  ],
  "c76": [
    "MSH6"
  ],
  "c77": [
    "MYH7"
  ],
  "c78": [
    "MYO7A"
  ],
  "c79": [
    "MYOC"
  ],
  "c80": [
    "NEB"
  ],
  "c81": [
    "NF1"
  ],
  "c82": [
    "NOTCH3"
  ],
  "c83": [
    "NPC1"
  ],
  "c84": [
    "NSD1"
  ],
  "c85": [
    "PIK3CA"
  ],
  "c86": [
    "PKD1"
  ],
  "c87": [
    "PKHD1"
  ],
  "c88": [
    "POLG"
  ],
  "c89": [
    "PTCH1"
  ],
  "c90": [
    "PTEN"
  ],
  "c91": [
    "PTPN11"
  ],
  "c92": [
    "RPE65"
  ],
  "c93": [
    "RPGR"
  ],
  "c94": [
    "RUNX1"
  ],
  "c95": [
    "SETBP1"
  ],
  "c96": [
    "SLC12A3"
  ],
  "c97": [
    "SLC26A4"
  ],
  "c98": [
    "SMPD1"
  ],
  "c99": [
    "SOD1"
  ],
  "c100": [
    "SPAST"
  ],
  "c101": [
    "TP53"
  ],
  "c102": [
    "TSC2"
  ],
  "c103": [
    "TTN"
  ],
  "c104": [
    "USH2A"
  ],
  "c105": [
    "VWF"
  ]
}

Research/teaching only. Not a clinical test.
