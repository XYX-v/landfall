# L2 口袋定位：停止说明

研究/教学用途，不做临床结论。数字只来自 `results/`，冻结测试集没有重跑。

Landfall L2 的产品模型仍是残基级接触预测 `l2-small-0.4`（`B2_gbdt`）。口袋发现不进入该模型，也不把 P2Rank/fpocket 当特征。

## 分工

| 任务 | 谁来做 | 依据 |
|---|---|---|
| 残基是否接触配体 | Landfall GBDT | 冻结 32 个测试蛋白上 AUROC 高于 P2Rank |
| 口袋在哪里 | 外部工具（P2Rank 作定位参照） | train OOF 上自研定位显著低于 P2Rank，按计划停止 |

没有训练 `l2-small-0.6`，没有加 ESM。

## 残基排序（冻结测试，只报一次）

来源：`results/models/l2/metrics.json`、`results/l2_external_baselines.json`、`results/l2_05_on_frozen32.json`。

同一套 32 个测试蛋白、8374 个残基、830 个阳性。

| 方法 | AUROC | AUPRC | 蛋白 center-hit（质心 4 Å, top-3） |
|---|---|---|---|
| Landfall `l2-small-0.4` GBDT | 0.700（CI 0.681–0.719） | 0.225（CI 0.200–0.253） | 0/32 |
| `l2-small-0.5` 在同一 32 个蛋白上（未重切测试） | 0.710（CI 0.692–0.731） | 0.229（CI 0.210–0.258） | 未写入该 JSON |
| P2Rank 2.5.1（31/32 有非空预测；P63000 为空表） | 0.638（CI 0.623–0.656） | 0.248（CI 0.226–0.282） | 9/31 |
| fpocket（32/32） | 0.747（CI 0.729–0.765） | 0.360（CI 0.333–0.400） | 3/32 |

`l2-small-0.4` 去掉 panel 保守性后 AUROC 0.717、AUPRC 0.248（`B2_gbdt_no_evo`），内层验证仍选了带保守性的 `B2_gbdt`。GNN 测试 AUROC 0.693，未采用。

残基排序已经好于 P2Rank；短板是口袋中心。

## 定位实验（仅 116 个 train 蛋白）

测试集未用于调参或选择。位点去重后 397 个配体位点（原 556 个质心）。DCA = 口袋中心到任一映射配体重原子 ≤ 4 Å。

### 点模型与口径

`results/l2_surface_train.json`、`results/l2_train_dca.json`

| 方法 | 质心 4 Å | DCA 4 Å |
|---|---|---|
| oracle（阳性点 NMS） | 81/116 | 116/116（蛋白级；位点 160/397） |
| 表面点 OOF GBDT top-3 | 24/116 | 50/116 |
| ligsite 格点 top-3 | 17/116 | 37/116 |
| 残基 pocketness 聚类 | 3/116 | 16/116 |
| P2Rank top-3（train，见下） | 32/116 | 63/116 |

点 CV：AUROC 0.759，AUPRC 0.346，蛋白中位 AUROC 0.801（`l2_surface_train.json`）。阳性点到配体中位 5.77 Å，模型 top-10% 为 14.95 Å。

### 覆盖与堆叠

`results/l2_surface_stack_train.json`

116 个蛋白都有 construct。表面点约 60.5% 落在已解析区域；阳性点全部在区域内；top-10% 高分点只有 6.4% 在区域外。区域内高分点距配体仍为 13.1 Å。残基 OOF 堆到点上后 DCA 为 47/116，PU 为 35/116，均未超过几何点模型的 50/116。

### 候选召回（配体无关）

`results/l2_candidate_diag.json`

随机 SAS 点距配体 22.5 Å，几何 top-10% 为 19.7 Å。ligsite@10 蛋白命中 73/116，几何 NMS@10 为 29/116（低于随机 33/116）。后续排序器只用 ligsite 前 10，不用几何 NMS。

### 口袋排序器（停止点）

`results/l2_pocket_ranker_train.json`

1160 个候选，125 个 DCA 阳性。深度 2 的 GBDT 口袋 AUROC 0.692。

| 方法 | DCA 蛋白命中 top-3 |
|---|---|
| ligsite 原排序 | 37/116 |
| 排序器（gbdt2） | 50/116 |
| 逻辑回归 | 47/116 |
| P2Rank | 63/116 |

排序器相对 P2Rank 的配对差 −0.112，bootstrap 95% CI [−0.198, −0.026]，不含 0。按计划停止口袋定位。

（`l2_train_dca.json` 里 P2Rank 曾记为 62/116，当时 CSV 未齐；配对检验以排序器这次 63/116 为准。）

## 不做什么

- 不把 P2Rank/fpocket 写入 Landfall 特征。
- 不训 `l2-small-0.6`，不加 ESM-2。
- 不重报冻结 32 的测试数字。
- 不把 train OOF 的 50/116 写成测试结果。

## 结果文件

- `results/models/l2/metrics.json` — 冻结 0.4
- `results/l2_05_on_frozen32.json` — 0.5 在同一测试蛋白上的残基分数
- `results/l2_external_baselines.json` — 测试集 P2Rank/fpocket
- `results/l2_surface_train.json`、`l2_train_dca.json`、`l2_surface_stack_train.json`、`l2_candidate_diag.json`、`l2_pocket_ranker_train.json` — train 定位诊断
