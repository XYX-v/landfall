# L3 v2 训练折升级计划

研究/教学用途，不做临床结论。本文件写于跑 v2 门槛实验之前。诊断数字写入 `results/l3_v2_diagnosis.txt`；门槛数字写入 `results/l3_v2_gate.json`。此处不编造实验结果。

Landfall L3 产品仍是体积规则（`l3-small-0.1`），直到本文件的训练折门槛通过。冻结 55 个测试蛋白不打分、不选型、不调参。fpocket / P2Rank 不是特征。缺失不填 0。不覆盖 `results/models/l3/metrics.json`。超参只在训练分组内调。seed `20261201`。

## 数据与分组

- 行：`data/slices/l3/pairs.json` 中 accession 属于 `results/l3_per_target.json` 的 train、且不在 test 的突变-化合物对。
- 标签：`y=1` 当 `wt_pchembl − mutant_pchembl ≥ 1`（≥10×）。
- **主协议（门槛）**：`GroupKFold(n_splits=3)`，组 = UniProt `accession`（与产品「新蛋白」一致）。
- 次协议（只报告、不决定是否采用）：组 = `scaffold`（InChIKey-14）。scaffold 上 GBDT 已强，不能当成新靶点泛化。

## 基线

当前 L3 产品：`|delta_volume|` 体积规则，在同一批训练折样本外行上打分。

已有训练折数字（不可当 v2 结论，只作对照）：`results/l3_evo_gate.json` 体积规则 AUPRC 0.190550…；evo GBDT AUPRC 0.156776…，Δ −0.033775，未通过。几何/口袋图/体积×burial 均未过其当时门槛。

若本次重算的体积规则 OOF 与 0.190550 在同一批行上不同，以本次重算为 Δ 的分母。另报训练折内 logreg / 浅树（若强于体积规则）作「更强训练折基线」，但采用门槛仍对产品体积规则。

## 候选（按优先级）

新列在 `src/landfall/l3_v2_features.py`。缺失保持 `None`/NaN，并带缺失指示列。

| id | 内容 |
|---|---|
| struct_dist | 突变位点到已有共晶配体原子最近距离；没有共晶则用已有 AlphaFold CA 到已有 L2 映射配体中心/接触残基的距离。`in_pocket`（≤5 Å 或接触残基）。缺失不得填 0。 |
| logreg_physchem | L2 正则逻辑回归：`blosum62` / `delta_hydro` / `|delta_volume|` / `delta_charge` / `n_subs` 及缺失指示。浅树（`DecisionTree` depth≤2 或 `HistGradientBoosting` depth=1、`min_samples_leaf≥20`、`l2_regularization≥1`）同一特征另报一行。 |
| interact | 化合物侧：RDKit 若可导入则用 MW / logP / HBD / HBA，否则用行内已有 ChEMBL `compound_properties`。与体积/疏水/电荷/BLOSUM 的乘积交互。只用训练内可见描述符，不用活性值。 |
| rank_norm | 同一蛋白内对 `delta_volume` / `blosum62` / `delta_hydro` / `delta_charge` 做 z-score。该蛋白有限值 <2 或原值缺失 → 缺失，不填 0。 |
| stack_volume | 体积规则与小模型堆叠：体积作为特征进入 logreg；以及折内选权的 `w·volume_norm + (1-w)·p_model`，`w∈{0.3,0.5,0.7,0.9}`，volume_norm 用训练折 min-max，测试行按训练折标尺裁剪。 |
| hotspot_prior | 仅用该外层折的训练蛋白：`(wt,mut)` 与 `pos_frac` 十分位的经验阳性率，最少 8 条才写入。测试蛋白标签与外部手工耐药名单一律不用。未见组合为缺失。 |

组合（均在蛋白 GroupKFold OOF 上各评一行）：

- `struct_dist+logreg`
- `logreg_physchem` / `tree_physchem`
- `interact+logreg`
- `rank+logreg`
- `stack_volume`
- `hotspot+logreg`
- `all_small`：struct + physchem + interact + rank + hotspot + 体积特征，模型为 logreg 或浅树（折内按 AUPRC 选）。

不用：fpocket / P2Rank、把缺失距离填 0、评分冻结测试、为大 GBDT 放开深度来过门槛、外部热点名单。

## 门槛

对同一批训练折、同一套体积规则分数：

`paired_delta_ci(y, p_volume, p_cand, metric="auprc", seed=20261201, n_boot=200)`（`src/landfall/ml_metrics.py`）

通过：点估计 `Δ AUPRC ≥ 0.01` 且 95% CI 下界 `> 0`。与 `docs/rule-revision-2026-12-01.md` 相同，本文件不改那份文档、不放宽。

多个通过时取训练折 Δ 最大者。无人通过则产品仍为体积规则，不评冻结测试。若诊断/学习曲线表明样本量或标签噪声已是上限，写入「样本量/噪声上限」和仅基于学习曲线外推的数据量估计（标注为估计）。

## 产出与禁止

- 写：`docs/l3-v2-plan.md`（本文件）、`src/landfall/l3_v2_features.py`、`pipeline/l3_v2_*.py`、`results/l3_v2_*`、`tests/test_l3_v2.py`
- 不覆盖 `results/models/*/`、不改 `docs/rule-revision-2026-12-01.md`、不碰 PanLoom / L1 / L2 流水线 / `web/` / `demo-data/`
- 不跑 L3 冻结测试
