# L2 v6 口袋定位评估口径（预登记）

研究/教学用途，不做临床结论。本文件写于跑训练蛋白评估**之前**。此处不填写本次计算数字。

旧口径 `pocket_center_hit(radius=4.0 Å, top_n=3)`（簇 CA 均值 vs `ligand_centers_af` 几何中心）保持不动。v4 诊断已说明该口径过严（oracle top-3 仅 18/116，中位偏差 5.6Å）。**命中率低不等于预测差**；本轮只改评估指标，不改 4Å center-hit，不改 v4 门槛结论。

冻结 32 个蛋白（`results/models/l2/metrics.json` 的 `split.test_symbols`）不打分、不选型、不调参。不覆盖 `results/models/`。fpocket / P2Rank 只作外部对照，不进特征。不碰 PanLoom。

新指标是**事后修订的口径**。旧 center-hit 下的结论不变。产品不得据此宣称「预测口袋位置」，除非下方预登记的采纳规则通过。

## 蛋白集合

与 v3/v4 相同：`l2_labels.json` 中 `ok`、有 AF、残基数 ≥60、阳性 ≥8，且 `symbol` 或 `uniprot` **不在** `split.test_symbols`。仅这批训练蛋白。

## 比较对象

- **baseline**：L2 v3 最佳残基分数 `spatial+rankz+embed32+pocket2s` 训练折 OOF + 现有 `pockets_from_scores(top_frac=0.1, center_mode=mean)`。
- **A**：同一 OOF 上 3D 高斯核密度取峰（官方 A = 外层训练折上按旧 top-3 center-hit 选带宽；另报固定 6/8/10Å）。v4 点估计上核密度取峰最好，本轮用新指标重评，不因此改旧结论。
- **B–E**：`pipeline/l2_v4_gate.py` 的候选，用新指标重评。超参仍只读已冻结 GBDT，不再套搜。

OOF 复用 `results/l2_v4_oof_v3best.npz`。缺失保持 NaN，不填 0。

## 预登记指标（本文件之后才跑）

三个指标全部事先锁死。不在看到数字后再换阈值或主指标。

配体几何：优先用已缓存的 AF 映射配体重原子 `results/l2_ligand_heavies_train.json`（只读）。无重原子时该蛋白的空间子项记为缺失，不把缺失当 0，也不回退成「改口径后的 center-hit」充数。

真实结合残基 = `positive_positions`（实验结构中任一聚合物原子距配体 5Å 内，映射到 UniProt 位）。这不是 DCA，也不是配体质心。

随机基线种子 `20261201`。蛋白按 `symbol` 排序后，对 v3-best OOF 做**蛋白内分数置换**；同一套置换分数用于三个指标。bootstrap：`n_boot=200`，配对、按蛋白重采样。

### M1 残基级口袋覆盖（top-10%）

- 取每个蛋白有限分数残基的 **top 10%**（与现有聚类 `top_frac=0.1` 对齐；至少 12 个，不超过有限分数残基数）。
- **接触精确率** `prec_contact`：top 中落在真实结合残基集合的比例。
- **接触召回** `rec_contact`：真实结合残基落在 top 中的比例。
- **空间覆盖** `frac_ca5` / `frac_ca6`：top 中 CA 距**最近配体重原子** ≤5Å / ≤6Å 的比例（有重原子才算）。
- 蛋白级取均值（该项缺失的蛋白不进入该均值）。
- **M1 采纳用标量**：蛋白平均 `rec_contact`。

无全残基分数的外部工具：残基分 = 包含该残基的口袋最高分；无口袋的残基为缺失、不填 0；top-10% 只在「有限分数残基」与「k%×全长」的较小集合上取。

Oracle：真结合残基分 1、其余 0，再取 top-10%（与模型同一 k，不是「取出全部阳性」的 trivial 上限）。

随机：置换后的分数取 top-10%。

### M2 簇–真结合残基 Jaccard（非中心距离）

- 预测口袋残基 = **top-3 簇**残基并集（Landfall / KDE 评估时不截断到 80 个残基）。
- `jaccard = |pred ∩ positives| / |pred ∪ positives|`；并集为空则缺失。
- 同时报 precision / recall，不参与采纳。
- **M2 采纳用标量**：蛋白平均 Jaccard。

Oracle：真实结合残基按与 `cluster_pockets` 相同的 6Å CA 连通聚类，按簇大小取 top-3。

随机：置换分数后走与 baseline 相同的 `pockets_from_scores`。

### M3 簇中心到最近配体原子（非配体几何中心）

- 预测中心 = top-3 口袋中心（CA 均值或 KDE 加权质心，与各候选一致）。
- 蛋白命中：任一 top-3 中心到**任一映射配体重原子** ≤ **6.0Å**（在 4–6Å 预登记区间取上沿；不采用 4Å 质心口径）。
- 同时报中位最小距离，不参与采纳。
- **M3 采纳用标量**：蛋白命中率（仅有配体重原子的蛋白；无重原子不记 0）。

Oracle：与 M2 相同的 oracle 簇，同一 6Å 原子距离。

随机：与 M2 相同的随机簇。

fpocket / P2Rank：仅已有缓存的训练蛋白；同一 M1/M2/M3。对照表另给 Landfall 在**同一子集**上的值。不是特征。

## 采纳规则（写死；未通过则不得宣称预测口袋位置）

对 **baseline** 与 **A–E** 分别判定。通过当且仅当 **M1、M2、M3 全部**满足：

1. 模型相对随机：配对 bootstrap 95% CI 下界 **> 0**（M1/M2 为蛋白级标量均值差；M3 为蛋白命中 0/1 均值差）。
2. 模型达到 oracle 的 **≥ 50%**（`model >= 0.50 * oracle`；oracle 为 0 则该项失败）。

不要求旧的 Δ≥5 个百分点。不因结果弱而改阈值、改 6Å、或改主指标。

**即便新口径通过，旧 4Å center-hit 结论仍不变**（v4：baseline 4/116，A–E 均未过旧门槛）。新口径通过只允许说「在预登记的覆盖/重叠/原子距离指标上优于随机且达到 oracle 一半」；仍不得把 Landfall 口袋当成已验证的口袋发现产品。

## 产出与禁止

- 写：`docs/l2-v6-pocket-metric-plan.md`（本文件）、`src/landfall/l2_v6_metrics.py`、`pipeline/l2_v6_gate.py`、`results/l2_v6_pocket_metric.json`、`results/l2_v6_pocket_metric.txt`、`tests/test_l2_v6.py`
- 不覆盖 `results/models/*/`，不改 `l2_v3_test*` / `l2_v4_*` 数字文件，不碰 PanLoom / `web/` / `demo-data/` / `DATA_MANIFEST.json`
- 不跑冻结 32；不用 fpocket/P2Rank 做特征

## 训练折结果（跑完后填，来自 `results/l2_v6_pocket_metric.json`）

新指标是事后修订的口径，旧 center-hit 口径下的结论不变（v4：baseline top-3 4/116，A–E 均未过 4Å 质心门槛）。
产品不得据此宣称“预测口袋位置”。采纳规则未通过。

n=116，有配体重原子 116。fpocket 缓存 n=7，P2Rank n=7。

| 对照 | M1 rec | M2 Jaccard | M3 atom-hit@6Å |
|---|---|---|---|
| oracle | 0.8333 | 0.7582 | 0.7500 (87/116) |
| random | 0.1047 | 0.0136 | 0.2759 (32/116) |
| fpocket | 0.1538 | 0.1541 | 0.5714 |
| P2Rank | 0.2152 | 0.1410 | 0.8571 |

| id | M1 rec | M2 Jaccard | M3 atom-hit@6Å | 采纳 |
|---|---|---|---|---|
| baseline | 0.3525 | 0.1226 | 0.5862 (68/116) | 否 |
| A | 0.3525 | 0.1504 | 0.5172 (60/116) | 否 |
| B | 0.3525 | 0.0726 | 0.4397 (51/116) | 否 |
| C | 0.2985 | 0.0958 | 0.5431 (63/116) | 否 |
| D | 0.3415 | 0.1237 | 0.5948 (69/116) | 否 |
| E | 0.2985 | 0.1003 | 0.1983 (23/116) | 否 |
| A6 | 0.3525 | 0.1438 | 0.5948 (69/116) | 否 |
| A8 | 0.3525 | 0.1554 | 0.4483 (52/116) | 否 |
| A10 | 0.3525 | 0.1734 | 0.4138 (48/116) | 否 |

baseline 采纳=False；通过的 id=[]。
M1 额外：baseline prec_contact=0.3962 frac_ca5=0.1857 frac_ca6=0.2549。
未打冻结测试。弱结果如实保留。
