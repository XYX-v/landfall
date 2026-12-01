# L3 v3 训练折计划（修标签，不堆特征）

研究/教学用途，不做临床结论。本文件写于跑 v3 门槛实验之前。诊断数字已写入 `results/l3_v3_diagnosis.txt`；门槛数字写入 `results/l3_v3_gate.json`。此处不编造门槛结果。

Landfall L3 产品仍是体积规则（`l3-small-0.1`），直到本文件的训练折门槛通过。冻结 55 个测试蛋白不打分、不选型、不调参。fpocket / P2Rank 不是特征。缺失不填 0。不覆盖 `results/models/l3/metrics.json`。超参只在训练分组内调。seed `20261201`。

v2 全部候选未过门槛。本轮不问新特征，只问：**标签冲突本身能否被修复**。

## 诊断结论（来自 `results/l3_v3_diagnosis.txt`，训练蛋白）

- v2 的 40.7%「冲突」是同一 `accession+mutation` 在不同化合物上 y 混杂（136/334）。其中 **125/136** 在每个 `(突变,化合物)` 内部一致：这是化合物特异 SAR，不是同一对测量打架。突变级模型无法拆开这些行。
- 真正的同一 `(突变,化合物)` y 混杂只有 **17** 组（pairs 里 217 组有 ≥2 行）。
- 5–20× 阈值边缘：**1032/9017** 行（11.4%）。二元切刀在 Δp=1 处，边缘记录是可降权/可回归的噪声，不是单位错误。
- 同一 assay 类型内几何均值（pChEMBL 均值 = IC50 几何均值）仍跨 10× 的很少：IC50 多文档组 224，其中 per-doc 跨 10× 的 12，均值仍落在 5–20× 的 22。**单位混用 0**。Ki 与 IC50 同对且 y 不一致 5 组。细胞系/BAO 异构有一些（81 / 325 行），不是 40.7% 的主因。盐型/parent 混杂量级很小。
- 去掉边缘、同对冲突、非 SINGLE PROTEIN、per-doc 跨阈、突变侧 replicate spread≥1 后，干净子集 **n=7505（阳性 687）**。体积规则在干净子集上的 AUPRC 只作引用，**不作为通过依据**。

## 数据与分组

- 行：与 v2 相同，`data/slices/l3/pairs.json` 中 accession 属于 `results/l3_per_target.json` 的 train、且不在 test。对照 n=9017。
- **主评估标签**：与 v2 相同的原始 `y`（`wt_pchembl − mutant_pchembl ≥ 1`）。训练可以清洗；评估不清洗。
- **主协议（门槛）**：`GroupKFold(n_splits=3)`，组 = UniProt `accession`。
- 次协议（只报告、不决定是否采用）：组 = `scaffold`（InChIKey-14）。
- 干净子集：诊断中的 keep 掩码，单独报告 AUPRC，标注为子集。

## 基线

当前 L3 产品：`|delta_volume|` 体积规则，在同一批训练折全部原始标签行上打分。v2 重算 AUPRC 0.190550…。若本次重算不同，以本次为 Δ 的分母。

特征只用已有突变理化：`blosum62` / `delta_hydro` / `delta_volume` / `delta_charge` / `n_subs` / `|delta_volume|`。不新增 fpocket/P2Rank/距离堆叠。缺失保持 NaN，logreg 只用训练折中位数+缺失指示，不把缺失当 0。

## 候选

| id | 内容 |
|---|---|
| A | 标签清洗：同一 `standard_type` 内按 (突变,化合物) 取中位 log fold-change；组内跨 10× 或跨类型标签冲突的记录**只从训练折丢掉**；评估仍是 9017 原始 y。 |
| B | 连续目标：回归行内 `ΔpChEMBL`（= log10 fold-change），OOF 预测值直接当分类分数（越大越像耐药）。 |
| C | 软权重：`|Δp−1|` 越小权重越低（5–20× 边缘 → 地板 0.15）；分类仍用原始 y。replicate spread≥1 再降权。 |
| D | 仅本地 ChEMBL：同一突变+化合物+类型按**文献**配对后取中位 Δp 作训练目标（回归）；不得联网、不用 BindingDB。评估仍原始 y。 |
| E | 突变级：每个 accession+mutation 的平均 y 作训练目标，特征只有突变侧，分数广播到该突变下所有化合物。 |
| F | A 的训练丢弃 + C 的样本权重 + D 的 per-doc 中位 Δp + B 的回归。 |

## 门槛

对同一批训练折、同一套体积规则分数、**原始 y 全集**：

`paired_delta_ci(y, p_volume, p_cand, metric="auprc", seed=20261201, n_boot=200)`（`src/landfall/ml_metrics.py`）

通过：点估计 `Δ AUPRC ≥ 0.01` 且 95% CI 下界 `> 0`。与 `docs/rule-revision-2026-12-01.md` 相同，本文件不改那份文档、不放宽。

多个通过时取训练折 Δ 最大者。无人通过则产品仍为体积规则，不评冻结测试。若仍是噪声上限，在 `results/l3_v3_gate.json` 写明，并给出干净子集上的体积规则与候选 AUPRC（标注 subset，不作通过依据）。

## 产出与禁止

- 写：`docs/l3-v3-plan.md`（本文件）、`src/landfall/l3_v3_labels.py`、`pipeline/l3_v3_*.py`、`results/l3_v3_*`、`tests/test_l3_v3.py`
- 不覆盖 `results/models/*/`、不改 `docs/rule-revision-2026-12-01.md`、不碰 PanLoom / L1 / L2 流水线 / `web/` / `demo-data/`
- 不跑 L3 冻结测试
- 不为通过改规则
