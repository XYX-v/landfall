# L1 v2 训练折升级计划

研究/教学用途，不做临床结论。本文件写于跑实验之前。数字只来自已有 `results/`，实验数字写入后再填，此处不编造。

基线：`l1-evo-0.1`（GBDT depth3 lr0.08 iter120 seed20261119，`FEATURE_BOTH`）。Swiss-Prot MSA 与 ESM-2 650M 只用已有缓存；缺的可补、已有的不覆盖。AlphaMissense 不是特征，不进 C+AM 之外的混合。冻结测试（`rows.json` 里 `split=='test'` 的基因）不打分、不选型、不调参，只统计特征覆盖率。超参只在训练簇内选。缺失不填 0。不做蛋白内 rank-normalize（会泄漏蛋白级先验）。

## 基线 OOF（对照，不编造新数字）

对 `l1-evo-0.1` **同一批训练折**、同一套 `GroupKFold(3)`（组=`cluster`）重算 OOF，再与各候选做配对 bootstrap。已记录的训练折 OOF AUROC 见 `results/l1_evo_gate.json` combo（0.954908…）；本轮以本次重算的 OOF 为准做 Δ，不沿用口头约数。

1 星外部集（确认用，不选型）：`results/l1_evo_star1_external.json`，n=3563，l1-evo-0.1 AUROC/AUPRC 0.932542… / 0.916226…。与 `pipeline/l1_evo_star1_external.py` 同一集合，不是冻结测试。

## 候选（无标签特征或模型改动）

新列写在 `src/landfall/evo_features.py`，不改 `src/landfall/evo.py` / `conservation.py` 已有函数签名。

| id | 内容 |
|---|---|
| msa_profile | 完整 20 氨基酸 MSA profile：将 `columns` 按 hit 顺序右侧补 gap 成查询中心矩形比对；Henikoff 1994 序列加权；列上加权频率 + Dirichlet 伪计数（α=5，均匀背景 1/20）后的 log-odds(wt)、log-odds(mut)、二者差、profile 熵、列 n_eff。列上非 gap 残基 <2 则为缺失。 |
| esm_extra | 该位置 ESM 分布熵；该变异 (wt,mut) 的 esm_llr 在 ±3 / ±7 窗口（含中心）均值与最小值；按**该蛋白自身**所有位点同一 (wt,mut) llr 分布计算的 z-score；ESM 对 mut 的 1–20 排名（1=logp 最高）。 |
| profile+esm | 上面两套特征同时加在 `FEATURE_BOTH` 上。 |
| gbdt_search | 特征=`FEATURE_BOTH`。外层仍 `GroupKFold(3)` OOF；每折训练集内再嵌套 `GroupKFold` 搜网格（mean AUROC）：`max_depth∈{2,3,4}`，`learning_rate∈{0.05,0.08}`，`max_iter∈{120,160}`，`min_samples_leaf∈{8,20}`，`l2_regularization∈{0.0,1.0}`。 |
| logreg | 特征=`FEATURE_BOTH`。L2 `LogisticRegression`：训练折内中位数填补 + 标准化 + 每列缺失指示。 |
| blend | 特征=`FEATURE_BOTH`。同一外层折上冻结超参 GBDT 与 logreg 的 `predict_proba` 算术平均。 |

组合（同一训练折 OOF 各一行）：

- `msa_profile` / `esm_extra` 各自再加 `logreg`、`blend`（冻结 GBDT 超参）。
- `profile+esm` 再加 `gbdt_search`、`logreg`、`blend`，以及嵌套 GBDT 与 logreg 的概率平均（`profile+esm+search_blend`）。

不用的：蛋白内对变异分数做 rank-normalize。

## 门槛

对同一批训练折、同一套 `l1-evo-0.1` OOF：

`paired_delta_ci(y, p_evo, p_cand, metric="auroc", seed=20261201, n_boot=200)`（`src/landfall/ml_metrics.py`）

通过：点估计 `ΔAUROC >= 0.01` 且 95% CI 下界 `> 0`。与 `docs/rule-revision-2026-12-01.md` 相同，本文件不改那份文档、不放宽。

多个通过时取训练折 Δ 最大的一个。通过者在全部训练行上拟合一次，只在 1 星外部集确认 AUROC/AUPRC，并与 `l1_evo_star1_external.json` 并列；1 星不参与选型。无人通过则写明「无候选通过」，不评冻结测试。

## 产出与禁止

- 写：`docs/l1-v2-plan.md`（本文件）、`src/landfall/evo_features.py`、`pipeline/l1_v2_gate.py`、`results/l1_v2_gate.json`、`results/l1_v2_star1_check.json`、`tests/test_l1_v2.py`
- 不覆盖 `results/models/*/`、不覆盖 `data/cache/swiss_msa` 与 `data/cache/esm` 已有文件、不改 `docs/rule-revision-2026-12-01.md`
- 不碰 `pipeline/evo_proteins.py`、`pipeline/build_*`、`pipeline/precompute_*`、`pipeline/l1_prediction_sets.py`、`web/`、`demo-data/`、`DATA_MANIFEST.json`、`pipeline/l2_*`、`results/l2_*`、PanLoom
- 不跑冻结测试
