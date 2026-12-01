# L2 v4 口袋中心定位计划

研究/教学用途，不做临床结论。本文件写于跑候选实验之前。诊断数字来自 `results/l2_v4_pocket_diagnosis.txt`；候选命中写入后再填，此处不编造。

Landfall 口袋仍由本模型残基分数聚类/取峰得到。fpocket / P2Rank 只作外部对照，不进特征。冻结 32 个蛋白（`results/models/l2/metrics.json` 的 `split.test_symbols`）不打分、不选型、不调参。不覆盖 `results/models/`。不改命中口径。

## 动机（诊断，仅 116 个训练蛋白）

来源：`results/l2_v3_pocket_train.json`、`results/l2_v4_pocket_diagnosis.txt`。

命中口径与 v2/v3 相同：`pockets_from_scores(top_frac=0.1, center_mode=mean)`，簇中心 = AF 上簇内残基 CA 均值，配体中心 = `ligand_centers_af`，`pocket_center_hit(radius=4.0, top_n=3)`。不是 DCA。

- v3 最佳残基分数 + 现有聚类：蛋白命中 **4/116**（top-1 0/116，top-5 5/116，任一簇 12/116）
- oracle（真实结合残基、同一套 6Å 连通 + CA 均值）：top-3 **18/116**，任一簇 25/116；全部阳性 CA 总均值 32/116
- 配体周围 8Å 阳性 CA 局部均值：70/116。oracle 簇中心到配体中位 5.63Å，真阳性 CA 中位 9.68Å
- 口径对「整簇 CA 均值」偏严（oracle top-3 <20%，中位距离 >4Å），**本轮不改 4Å**。局部均值 70/116 说明若把中心放到配体附近，4Å 仍可及
- 失败主因：簇中心偏移 93/112；选错簇 8；打分偏低 11。现有簇的命中上界仅 12/116，重排簇单独不够
- 外部对照（同口径，7 个有缓存）：fpocket 2/7，P2Rank 3/7，Landfall 同集 0/7

## 蛋白集合

与 v3 相同：`l2_labels.json` 中 `ok`、有 AF、残基数 ≥60、阳性 ≥8，且 `symbol` 或 `uniprot` **不在** `split.test_symbols`。116 蛋白 / 31486 残基 / 3597 正例。

## 基线

当前 L2 v3 最佳残基分数 `spatial+rankz+embed32+pocket2s` 的训练折 OOF + 现有 `pockets_from_scores` / `cluster_pockets`。命中率 = 蛋白级 top-3 center-hit。OOF 写入 `results/l2_v4_oof_v3best.npz`，不重算 ESM 隐藏向量（复用 `data/cache/esm_hidden/`）。

## 候选（超参只在外层训练折内选）

外层 `GroupKFold(n_splits=3)`，组 = 蛋白。GBDT 超参只读 `results/models/l2/gbdt.pkl`，不再套搜。缺失保持 NaN，不填 0。配体中心只作训练折标签，不把 fpocket/P2Rank 当特征。

| id | 内容 |
|---|---|
| A | 用 v3 最佳残基 OOF 做 3D 高斯核密度，峰 = 带宽内加权质心；带宽 6/8/10Å。固定带宽整集可评（无拟合）。官方 A = 外层训练蛋白上按 top-3 命中选带宽，应用到该折测试蛋白 |
| B | 现有簇重排：簇内分数总和 / 均值 / 形状（球形度、SASA、埋藏）。无拟合的 sum/shape 整集可评。学习排序器只在训练折簇上拟合（标签 = 该簇中心是否 4Å 命中），测试折只预测 |
| C | 残基级回归最近 `ligand_centers_af` 距离（训练折内；无配体距离的行丢掉，不填 0），特征 = 几何+进化+ESM PCA16（折内拟合）+ v3 OOF。测试折分数 = 1/(1+d̂)，再 `pockets_from_scores` |
| D | 口袋级标签：训练折内 CA 距任一配体中心 ≤8Å 为正，几何+进化+ESM PCA16 二阶段分类，测试折打分后聚类 |
| E | 预登记组合：C 的距离分数 → 8Å KDE 取峰 → 按簇分数总和重排 |

## 门槛（见本文件之后才跑）

同一批 116 个训练蛋白、同一套基线 top-3 蛋白命中向量：

`paired_hit_delta_ci(base_hits, cand_hits, seed=20261201, n_boot=200, delta_min=0.05)`

通过：点估计提升 **≥5 个百分点** 且配对 bootstrap 95% CI 下界 **> 0**。只看训练折；不打冻结测试。弱结果如实写，不改口径、不改门槛。

## 产出与禁止

- 写：`docs/l2-v4-plan.md`（本文件）、`results/l2_v4_pocket_diagnosis.txt`、`src/landfall/l2_v4_pockets.py`、`pipeline/l2_v4_*.py`、`results/l2_v4_gate.json`、`tests/test_l2_v4.py`
- 不覆盖 `results/models/*/`、不改 `l2_v3_test*`、不碰 PanLoom / `web/` / `demo-data/` / `DATA_MANIFEST.json`
- 不跑冻结 32；不用 fpocket/P2Rank 输出做特征

## 训练折结果（跑完后填，来自 `results/l2_v4_gate.json`）

基线 top-3 蛋白命中 4/116。均未过门槛（需 Δ≥0.05 且 CI 下界>0）。

| id | top-1 | top-3 | Δ top-3 | 95% CI | 通过 |
|---|---|---|---|---|---|
| A | 3/116 | 4/116 | 0.000 | [−0.043, 0.052] | 否 |
| B | 0/116 | 1/116 | −0.026 | [−0.060, 0.000] | 否 |
| C | 0/116 | 3/116 | −0.009 | [−0.034, 0.017] | 否 |
| D | 0/116 | 7/116 | +0.026 | [−0.017, 0.086] | 否 |
| E | 1/116 | 1/116 | −0.026 | [−0.069, 0.009] | 否 |
| A6 | 3/116 | 5/116 | +0.009 | [−0.043, 0.060] | 否 |
| A8 | 3/116 | 3/116 | −0.009 | [−0.060, 0.034] | 否 |
| A10 | 5/116 | 5/116 | +0.009 | [−0.043, 0.060] | 否 |
| B_sum | 1/116 | 2/116 | −0.017 | [−0.052, 0.017] | 否 |
| B_shape | 0/116 | 0/116 | −0.034 | [−0.069, −0.008] | 否 |

最佳点估计是 D（7/116），仍差门槛。未打冻结测试。弱结果如实保留。
