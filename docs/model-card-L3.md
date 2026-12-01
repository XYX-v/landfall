# Model card L3 — mutant compound potency loss

- model_version: `l3-small-0.1`
- data_version: `473c7c6128495bac`
- git_commit: `None`
- config: `configs/l3_small.yaml`
- trained_at: 2026-11-20T12:26:01+00:00

## Task
Predict whether a compound loses ≥10-fold potency on a protein mutant versus the wild-type, using paired ChEMBL pChEMBL values. Official split is by UniProt accession (target hold-out). Scaffold hold-out (InChIKey connectivity prefix) is a second protocol, reported separately.

## Feasibility (spec gate)
`results/l3_feasibility.json` (counts from `results/l3_extract.json`; SQLite table dump kept as `results/l3_feasibility_sqlite.json`):
- Gate written as ≥500 paired triplets, ≥10 targets, ≥100 scaffolds.
- Actual: 10650 pairs, 182 UniProt targets, 6137 InChIKey-14 scaffolds → **pass**, paired classification.

## Per-target pair counts
`results/l3_per_target.json`: 127 train / 55 test UniProts. Largest test accessions include P15056 (BRAF) 338 pairs / 2 positives, P04629 235/66, P32245 155/95. Full table is in that JSON; the models page lists the first 20 test rows.

## Graph tower (探索, train folds only)

`results/l3_graph_tower_train.json`. RDKit atom/bond graph plus the mutation features, GroupKFold on the 127 train accessions. Not `l3-small-0.2`. The 55 target-holdout test accessions were not scored.

On the parsed train rows (8979; 38 SMILES did not parse): graph-tower OOF AUROC 0.563 / AUPRC 0.157. Volume rule on the same rows: AUROC 0.598 / AUPRC 0.191. The graph tower does not beat the volume rule inside the training proteins, and it is not a product model.

## Pocket-residue graph (探索, train folds only)

`results/l3_pocket_graph_train.json`. Nodes are the ligand-free site geometries already stored per accession. fpocket and P2Rank are not features. The preregistered gate was OOF AUPRC at least 0.03 above the volume rule on the same rows. Result: gate fail. Graph OOF AUROC 0.425 / AUPRC 0.137 on 9017 train rows. Volume rule on those rows: AUROC 0.600 / AUPRC 0.191. ΔAUPRC = −0.054. The 55 test accessions were not scored. No `l3-small-0.2`.

## Pocket-in rule (train only)
Spec baseline “mutation in pocket → drop” is the ligsite / pocketness rules on 127 train proteins (`results/l3_pocket_rule_train.json`, copied from `results/l3_geom_train.json`):
- volume rule OOF AUPRC 0.1905503277373727
- ligsite rule OOF AUPRC 0.13899585601000708
- Frozen test UniProts were **not** scored.

## Labels
- source: ChEMBL 37 SQLite; human `variant_sequences.tax_id=9606`; same `tid` + `molregno` + `standard_type` + `doc_id`.
- pChEMBL is averaged when several activities exist on one side of a pair.
- y=1 if `wt_pchembl - mutant_pchembl >= 1` (10-fold).
- extract: `{"counts": {"n_sql_same_doc": 10650, "n_unparseable_mutation": 0, "n_pairs": 10650, "n_pos": 1605, "n_targets": 182, "n_tids": 191, "n_mols": 6349, "n_scaffolds": 6137, "n_docs": 904, "standard_types": {"IC50": 7478, "Kd": 1292, "Ki": 1019, "EC50": 587, "AC50": 257, "Potency": 17}, "target_types": {"SINGLE PROTEIN": 10319, "UNCHECKED": 3, "CHIMERIC PROTEIN": 298, "PROTEIN COMPLEX": 22, "PROTEIN-PROTEIN INTERACTION": 8}}, "label": "y=1 if wt_pchembl - mutant_pchembl >= 1 (10-fold potency loss)", "pairing": "same tid + molregno + standard_type + doc_id; human variant_sequences.tax_id=9606; pchembl_value averaged within side", "pairs_path": "E:\\生物信息学\\landfall\\data\\slices\\l3\\pairs.json"}`
- n_labelled: 10650

## Leakage
- Features do **not** include pChEMBL, activity values, P2Rank, fpocket, or AlphaMissense.
- Compound side: ChEMBL `compound_properties` plus hashed SMILES 3-grams (no RDKit graph).
- Mutation side: BLOSUM62 / hydrophobicity / volume / charge of parsed substitutions.
- Same accession never crosses the target split. Same InChIKey-14 never crosses the scaffold split.
- Hyperparameters are chosen on train groups only.

## Test (once) — target hold-out
- n_train/n_test: 9017 / 1633; positives 1255 / 350
- groups train/test: 127 / 55; overlap `[]`
- rule (`volume`) AUROC/AUPRC: 0.7175158668299745 / 0.34219783678481774
- logreg AUROC/AUPRC: 0.5565794454960472 / 0.23842864645519324
- GBDT AUROC/AUPRC: 0.5039416546041644 / 0.21335207217009594
- two-tower MLP AUROC/AUPRC: 0.4229428794120922 / 0.20359166653209412
- GBDT no-mutation / no-compound: 0.388050328471217 / 0.17108391388070165 ; 0.6030709275136399 / 0.25396066933871914

## Test (once) — scaffold hold-out
- n_train/n_test: 7331 / 3319; positives 1116 / 489
- groups train/test: 4296 / 1841; overlap `[]`
- GBDT AUROC/AUPRC: 0.8062675684854792 / 0.4933855520220217
- two-tower MLP AUROC/AUPRC: 0.6079328260602513 / 0.22621002914509067

## Limits
- Official target hold-out: learned models do **not** beat the volume-change rule. GBDT AUROC 0.504 (CI includes 0.5); two-tower 0.423. Mutation-only GBDT 0.603 still below the rule 0.718. Compound features hurt transfer to new proteins.
- Scaffold hold-out GBDT AUROC 0.806 is a same-protein / similar-compound check, not target generalization.
- Rule scores are raw `|delta_volume|`, not probabilities; its Brier in the JSON is not comparable to GBDT/logreg.
- InChIKey first 14 characters is a connectivity hash, not a Murcko scaffold (RDKit is not in this environment).
- Dual tower is two MLPs, not a molecular graph.
- Pairs come from literature assays that happened to report both WT and mutant; they are not a random sample of mutations.
- Train-only AlphaFold geometry (127 proteins, `results/l3_geom_train.json`) did not beat the volume rule (OOF AUPRC 0.176 vs 0.191, Δ=−0.014). No `l3-small-0.2`. Frozen test accessions were not scored.
- Not for clinical use. The test set is not reused.

## Target-holdout test JSON
{
  "prevalence": 0.21432945499081446,
  "rule": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.7175158668299745,
    "auprc": 0.34219783678481774,
    "auroc_ci": [
      0.6932449246719778,
      0.7466167211190029
    ],
    "auprc_ci": [
      0.3035463324549985,
      0.383361231834864
    ],
    "n_boot": 200,
    "brier": 3255.7099738041784
  },
  "logreg": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.5565794454960472,
    "auprc": 0.23842864645519324,
    "auroc_ci": [
      0.5291639859273427,
      0.5860409008190469
    ],
    "auprc_ci": [
      0.21073842857846642,
      0.2728116637057311
    ],
    "n_boot": 200,
    "brier": 0.2655162237165977
  },
  "gbdt": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.5039416546041644,
    "auprc": 0.21335207217009594,
    "auroc_ci": [
      0.469019640276021,
      0.5392372293958834
    ],
    "auprc_ci": [
      0.18831275693394547,
      0.24459671872808078
    ],
    "n_boot": 200,
    "brier": 0.19484569298062188
  },
  "tower": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.4229428794120922,
    "auprc": 0.20359166653209412,
    "auroc_ci": [
      0.38517992612244584,
      0.4614561933887459
    ],
    "auprc_ci": [
      0.17822653318215428,
      0.23695196776515948
    ],
    "n_boot": 200,
    "brier": 0.2191804467193872
  },
  "gbdt_no_mutation": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.388050328471217,
    "auprc": 0.17108391388070165,
    "auroc_ci": [
      0.36019122243099794,
      0.4206445102059793
    ],
    "auprc_ci": [
      0.1533427047815118,
      0.19366090152535242
    ],
    "n_boot": 200,
    "brier": 0.1911568667009348
  },
  "gbdt_no_compound": {
    "n": 1633,
    "n_pos": 350,
    "n_neg": 1283,
    "auroc": 0.6030709275136399,
    "auprc": 0.25396066933871914,
    "auroc_ci": [
      0.5774037925855059,
      0.6370098694363697
    ],
    "auprc_ci": [
      0.23085758619693864,
      0.2898531308434077
    ],
    "n_boot": 200,
    "brier": 0.17940251222411616
  }
}

## Scaffold-holdout test JSON
{
  "prevalence": 0.1473335341970473,
  "rule": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.6230769508696626,
    "auprc": 0.21273248465468003,
    "auroc_ci": [
      0.59586425733147,
      0.6532431318236913
    ],
    "auprc_ci": [
      0.18728329191717727,
      0.24068906336176596
    ],
    "n_boot": 200,
    "brier": 2089.419372384588
  },
  "logreg": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.6202168556295028,
    "auprc": 0.26038818690483667,
    "auroc_ci": [
      0.5922869126926397,
      0.649276491558864
    ],
    "auprc_ci": [
      0.23308761012377555,
      0.29857962059140586
    ],
    "n_boot": 200,
    "brier": 0.233215099847659
  },
  "gbdt": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.8062675684854792,
    "auprc": 0.4933855520220217,
    "auroc_ci": [
      0.7841140824274533,
      0.8256986717349045
    ],
    "auprc_ci": [
      0.4532810051550459,
      0.5323670444215488
    ],
    "n_boot": 200,
    "brier": 0.1005176396659546
  },
  "tower": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.6079328260602513,
    "auprc": 0.22621002914509067,
    "auroc_ci": [
      0.5775492578683908,
      0.637705151562195
    ],
    "auprc_ci": [
      0.19461494346374306,
      0.2569679890491691
    ],
    "n_boot": 200,
    "brier": 0.6025844441406331
  },
  "gbdt_no_mutation": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.7580621734700513,
    "auprc": 0.4579632921402409,
    "auroc_ci": [
      0.7317572865879847,
      0.7790257503173179
    ],
    "auprc_ci": [
      0.41996863171344206,
      0.4949296528182764
    ],
    "n_boot": 200,
    "brier": 0.10618906178524337
  },
  "gbdt_no_compound": {
    "n": 3319,
    "n_pos": 489,
    "n_neg": 2830,
    "auroc": 0.7777153923417662,
    "auprc": 0.4034377336008684,
    "auroc_ci": [
      0.7567868288961562,
      0.7977651126911227
    ],
    "auprc_ci": [
      0.36455918614785726,
      0.44941609246459724
    ],
    "n_boot": 200,
    "brier": 0.10678549037200494
  }
}

