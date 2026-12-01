# L2 v5 训练折升级计划

研究/教学用途，不做临床结论。本文件写于跑实验之前。数字只来自已有 `results/`，实验数字写入后再填，此处不编造。

Landfall 口袋 = 用本模型残基分数聚类。fpocket / P2Rank 只作外部基线，不进特征，也不叫「Landfall 预测口袋」。冻结 32 个蛋白（`results/models/l2/metrics.json` 的 `split.test_symbols`）不打分、不选型、不调参。不覆盖 `results/models/`。本轮**不得评分冻结集**。

## 动机（已有数字）

`l2-evo-0.2` 冻结 32 蛋白 AUPRC 0.330（`results/l2_v3_test.json`），仍低于外部基线 fpocket 0.360。冻结集已用 4 次。训练折上 v3 最佳 `spatial+rankz+embed32+pocket2s` AUPRC 0.328583（相对 v2 最佳 Δ +0.073585，`results/l2_v3_gate.json`）。假设：GBDT 把 ESM 压到 16/32 维损失信息；需要直接吃每残基嵌入、空间图、集成、蛋白内校准和软标签。

## 蛋白集合

与 v3 相同：`l2_labels.json` 中 `ok`、有 AF、残基数 ≥60、阳性 ≥8，且 `symbol` 或 `uniprot` **不在** `split.test_symbols`。对照：116 蛋白 / 31486 残基 / 3597 正例。

## 基线

L2 v3 最佳候选（全部组合）训练折 OOF：`spatial+rankz+embed32+pocket2s`。

- 特征 = `L2_EVO` + 序列窗口 + CA 邻域 + 蛋白内 z + spatial + rankz + 折内 PCA32 + 嵌套口袋二阶段
- 外层 `GroupKFold(n_splits=3)`，组 = 蛋白
- 缺失保持 NaN，不填 0
- 若 `results/l2_v4_oof_v3best.npz` 与当前训练行对齐则只读复用，否则重算并写入 `results/l2_v5_oof_v3best.npz`
- 不重算 ESM 隐藏向量（复用 `data/cache/esm_hidden/`）

本轮在同一批训练蛋白、同一套行上取该 OOF 做配对，不沿用 JSON 点估计。

## 候选

外层 `GroupKFold(n_splits=3)`，组 = 蛋白。超参只在外层训练蛋白内用嵌套分组 CV 选（mean AUPRC，硬标签）。缺失不填 0：GBDT 保持 NaN；MLP/GNN 用**训练折有限值列中位数**填入（中位数恰为 0 时除外，全缺失列丢弃不填 0），并保留缺失指示。fpocket / P2Rank 输出不作特征。配体坐标只用于 E 的训练软标签，评估一律原硬标签。

现有表格特征 = v3 最佳去掉 ESM PCA32（改由本候选的全维/64/128 维嵌入替代）+ 折内嵌套 pocket2s。

| id | 内容 |
|---|---|
| A | 小神经网络头：2 层 MLP（Linear–ReLU–Dropout ×2 → logit）。输入 = 现有表格特征 + ESM 每残基隐藏（不降到 16/32；折内在 **full / PCA64 / PCA128** 中选） |
| B | 一层 GNN：边 = 序列相邻 **或** Cα ≤8Å；节点特征同 A（折内选定的嵌入模式）；无邻居不把邻域填 0 |
| C | 集成：A 的折内结构 × 多种子（seed 20261201/02/03）等权平均，再与基线 GBDT OOF 等权平均 |
| D | 把 A 的 MLP OOF 再做蛋白内百分位排名 / z 分数（有限值 <2 → 缺失）；折内在 rank / z / 0.5(rank+z) 中选 |
| E | 标签平滑：训练时，硬正例=1；硬负例且 CA 距任一 `ligand_centers_af` ≤5Å → 软标签 `clip(1−d/5, 0.3, 1)`；无距离或更远保持 0。评估仍用原硬标签。模型 = A 的折内结构 |
| F | 预登记组合：B 的 GNN + E 的软标签训练，再与 A 多种子 MLP 及基线 GBDT OOF 等权平均（C），最后做 D 的蛋白内变换（折内选定） |

MLP/GNN 固定：Adam、`lr`∈{1e-3,3e-4}、`hidden`∈{64,128}、`dropout`∈{0.1,0.3}、`pos_weight`=训练折 n_neg/n_pos、早停看硬标签 AUPRC。网格只在训练分组内搜，外层测试蛋白不参与。

ESM 预训练库可能含训练蛋白同源。嵌入不算冻结测试。

## 门槛（见本文件之后才跑）

对同一批训练折、同一套 v3 最佳 OOF：

`paired_delta_ci(y, p_v3best, p_cand, metric='auprc', seed=20261201, n_boot=200)`

通过：点估计 `Δ >= 0.01` 且 95% CI 下界 `> 0`。超参只在训练蛋白内选。通过与否只看训练折；本轮不打冻结测试。结果弱如实写，不改门槛。

## 产出与禁止

- 写：`docs/l2-v5-plan.md`（本文件）、`src/landfall/l2_v5_features.py`、`pipeline/l2_v5_gate.py`、`results/l2_v5_gate.json`、`tests/test_l2_v5.py`；可选 `results/l2_v5_oof_v3best.npz`
- 不覆盖 `results/models/*/`、不改 `docs/rule-revision-2026-12-01.md`、不碰 PanLoom / L1 / v3 test / v4 文件 / `web/` / `demo-data/` / `DATA_MANIFEST.json`
- 不跑冻结 32 测试
- 新结果文件用 `l2_v5_` 前缀

## 训练折结果（跑完后填，来自 `results/l2_v5_gate.json`）

基线 AUPRC 0.328583。全部过门槛。最佳 C。未打冻结测试。

| id | ΔAUPRC | 95% CI | 通过 |
|---|---|---|---|
| A | +0.097354 | [0.085, 0.110] | 是 |
| B | +0.093500 | [0.080, 0.105] | 是 |
| C | +0.099235 | [0.091, 0.106] | 是 |
| D | +0.075404 | [0.060, 0.088] | 是 |
| E | +0.096046 | [0.083, 0.108] | 是 |
| F | +0.032478 | [0.020, 0.045] | 是 |
