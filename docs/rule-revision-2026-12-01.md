# Landfall 规则修订（2026-12-01）

基线提交：`55bc9419ff75cb3498554d399f32f389b341ed83`（`l1-small-0.3` / `l2-small-0.4` / `l3-small-0.1`）。
本文件在看到本轮新实验结果之前写入。模型工作优先于公开站点、REST 和论文。

研究/教学用途，不做临床结论。数字只来自 `results/`。

## 仍不可改

- 不用测试集调参，不在看到测试结果后改门槛。
- 不把缺失的 gnomAD 频率填成 0。
- 不编造数字、网址、置信区间。
- 不覆盖 `results/models/{l1,l2,l3}/metrics.json`。
- 训练/测试仍按 4-mer 同源簇切分。
- 规格：AlphaMissense 不是自训练模型；与 C 合并只能标「集成」。fpocket / P2Rank 是外部基线，不是 Landfall 特征，也不是产品里的「Landfall 预测口袋」。
- PanLoom 独立。

## 本轮允许

| 项 | 版本名 | 产品标签 |
|---|---|---|
| 训练面板同源蛋白的完整比对（去掉 900 截断；Docker MMseqs/HMMER 若可用） | 过门槛才有新版本，否则仍 `l1-small-0.3` | L1 |
| 250 名单里、与冻结测试簇无同源的基因加入训练 | 过门槛才有新版本 | L1 |
| Swiss-Prot（全物种、无标签）同源列统计，替换簇内 NW 的 `cons` / `wt_freq` / `mut_logratio`，并加 `msa_depth` / `msa_gap_frac` | 过门槛才有新版本 | L1 |
| ESM 野生型边缘概率（`esm_llr` = logp(mut)−logp(wt)；须去掉 ESM 的消融；须写明预训练库可能含测试蛋白同源） | 过门槛则 `l1-evo-0.1` 可标 L1 | L1 |
| C + AlphaMissense 堆叠 | 已有集成 | 永远标「集成」 |
| 把上述 MSA / ESM 特征接到 L2 / L3 的训练折门槛（AUPRC）；本轮不评 L2/L3 冻结测试，除非该任务自己的训练折门槛通过且另外写入本文件 | 过门槛才有新版本 | L2 / L3 训练折 |
| L2 只保留类药/生理相关配体后重算标签 | 新任务版本，不与 0.700 直接比 | L2 变体 |
| L3 同一检测类型上对 ΔpChEMBL 回归 | 新任务版本 | L3 变体 |

本期限不做：L2 hybrid（工具输出当特征）、对接位姿、未核实的 BindingDB。

L1 本轮候选的训练折决定树（写在评分之前）：

1. 基线 = 冻结 `FEATURE_C`（现有 `conservation.json` / 簇内 NW）。
2. MSA、ESM 各自对基线做配对 bootstrap（AUROC）。
3. 若两者都过：再对「MSA+ESM」对基线做一次门槛；过则候选为 `msa+esm`，不过则在两个已过的单特征里取训练折 Δ 更大者。
4. 若只有 MSA 过：候选为 `msa`。若只有 ESM 过：候选为 `esm`。
5. 都不过：不评冻结测试，产品仍为 `l1-small-0.3`。
6. 冻结测试只评这一次（计数 3）。采用产品模型仅当测试 AUROC 比 `results/models/l1/metrics.json` 里已记录的 GBDT 测试 AUROC 高至少 0.01。不采用也不改 `results/models/l1/metrics.json`。

## 门槛（预先登记）

每个任务一个主门槛，写进本文件后才跑对应实验。

- 比较对象是同一批训练折样本外预测。
- 配对 bootstrap：对行下标重抽样 200 次，种子 `20261201`，看 Δ 的 95% 分位。
- **通过**：点估计 Δ ≥ 0.01，且 95% 区间下限 > 0。
- L1 的 Δ 用 AUROC；L2 / L3 的 Δ 用 AUPRC。
- 未通过：不评冻结测试，不改产品模型。
- 通过：冻结测试只评一次，写入新文件，`metrics.json` 不动。页面标明「该冻结测试的第 N 次使用」。
- 1 星外部集不是冻结测试，可以打分；须写明标签更噪。

## 冻结测试使用计数

| 任务 | 已评变体 | 次数 | 下一次若评则为 |
|---|---|---|---|
| L1 | `l1-small-0.3`，`l1-nw-0.1`（未采用），`l1-evo-0.1` | 3 | 4 |
| L2 | `l2-small-0.4`，`l2-small-0.5`（未采用），`l2-evo-0.1`，本次 `l2-evo-0.2` | 4 | 5 |
| L3 | 体积规则 | 1 | 2 |

`l2-small-0.5` 曾在同一 32 个蛋白上评过一次且未采用，不计入 `0.4` 的计数，但页面须写「同一 32 曾用于未采用的 0.5」。本次 `l2-evo-0.1` 是同一 32 个蛋白的第 3 次打分（`0.4`、`0.5` 各一次）。口袋中心命中仍以 `l2-small-0.4` 的结果为准（0/32），本次不评。

本轮 L1 若评冻结测试，次数为 3，写入 `results/models/l1-evo-0.1/`，不覆盖 `results/models/l1/`。L2 / L3 本轮默认只跑训练折。

## ESM 约定

- 先做一遍前向的野生型边缘概率，不做逐位点遮蔽。
- 必须有去掉 ESM 的消融。
- 写明预训练库可能含测试蛋白的同源序列。
- 优先 `esm2_t33_650M_UR50D` 半精度；显存不够则 `150M`，再不够则已冒烟通过的 `8M`。
- 序列长于 1022 用重叠窗口，每个位点取最靠近窗口中心的那一次 logits。
- 8 GB 显存冒烟失败则只用 CPU 小模型或跳过本步。

## Swiss-Prot MSA 约定

- 库是 Swiss-Prot 全物种序列，搜索和比对只用序列，不用 ClinVar / 配体 / 效价标签。
- 查询蛋白自己的 accession 和与查询完全相同的序列不进入比对。
- 训练和测试蛋白走同一条管线；门槛 JSON 必须写出两侧的特征覆盖率。
- 允许写明：测试蛋白的直系同源序列在 Swiss-Prot 里。

## L2 evo 冻结测试预登记

本节在看到本次冻结测试数字之前写入。训练折门槛已通过，见 `results/l2_evo_gate.json`：148 个训练蛋白，AUPRC 0.207251 → 0.247200，Δ +0.039949，配对 bootstrap 95% CI 0.032602–0.046516（n_boot=200，种子 `20261201`），`passed: true`。因此允许对冻结 32 评一次。

候选：

- 超参 = 冻结 `l2-small-0.4` 的 GBDT 超参（从 `results/models/l2/gbdt.pkl` 读取，不在测试上再搜）。
- 特征 = `L2_FEATURES` + `[esm_wt_logp, esm_missing, msa_depth]`，并用 Swiss-Prot 版 `cons` / `wt_freq` / `cons_missing` 覆盖旧列，与 `pipeline/l2_evo_gate.py` 的 `L2_EVO` / `_overlay` 一致。
- 在全部训练蛋白上拟合一次（同一套 overlay；缺失特征不填 0）。
- 测试蛋白的残基与标签取法参照 `pipeline/eval_l2_frozen32.py`（`results/models/l2/metrics.json` 的 `test_symbols` + `results/l2_labels.json`）；特征构造与训练蛋白完全一致。
- 写入 `results/models/l2-evo-0.1/` 与 `results/l2_evo_test.json`。不覆盖 `results/models/l2/` 或该目录下 `metrics.json`。

采用准则（写在打分之前）：测试 AUPRC 比 `results/models/l2/metrics.json` 里记录的冻结 `B2_gbdt` AUPRC 至少高 0.01，且 AUROC 不低于该冻结 AUROC。不满足则不采用，产品仍为 `l2-small-0.4`。

诚实标注：这是同一 32 个蛋白的第 3 次打分（`l2-small-0.4`、`l2-small-0.5` 各一次；0.5 未采用）。`frozen_test_use_count` = 3。fpocket / P2Rank 是外部基线，不是 Landfall 特征，也不是「Landfall 预测口袋」。口袋中心命中仍是 `l2-small-0.4` 的 0/32，本次不评。ESM 预训练库可能含测试蛋白同源。

## L2 v3 冻结测试预登记

本节在看到本次冻结测试数字之前写入。训练折门槛已通过，见 `results/l2_v3_gate.json`：116 个训练蛋白，基线 `seq+struct+zscore+search` AUPRC 0.254998；全部组合中训练折 Δ 最大者为 `spatial+rankz+embed32+pocket2s`（AUPRC 0.328583，Δ +0.073585，配对 bootstrap 95% CI 0.063993–0.084785，n_boot=200，种子 `20261201`，`passed: true`）。该候选依赖（空间邻域、蛋白内 rank/z、ESM 末层 PCA32、口袋二阶段）均可在测试蛋白上按与训练一致的流程构造；若某依赖当时无法得到，则改用其余组合中 Δ 最大且依赖可得到者。因此允许对冻结 32 评一次。

候选：

- id = `l2_v3_gate.json` 中全部组合里训练折 Δ 最大者（当前为 `spatial+rankz+embed32+pocket2s`）。
- 训练集 = 全部训练蛋白（与门槛同一批：`ok`、有 AF、残基 ≥60、阳性 ≥8、且 `symbol`/`uniprot` 不在冻结 32）。
- 特征 = v2 基线 `L2_EVO` + 序列窗口 ±3/±7 + CA 8Å 邻域 cons/esm_wt_logp 均值最大值 + 蛋白内 z，再叠 spatial、rankz、ESM 隐藏 PCA→32、口袋二阶段；与 `pipeline/l2_v3_gate.py` / `src/landfall/l2_v3_features.py` 一致。
- 超参：口袋第一阶段用冻结 `l2-small-0.4` GBDT 超参（只读 `results/models/l2/gbdt.pkl`）；第二阶段在全部训练蛋白上按蛋白 `GroupKFold` 嵌套搜 `GBDT_GRID`（mean AUPRC）。不在测试上搜超参。
- 测试蛋白 ESM 嵌入与邻域特征走与训练同一管线；缺失保持 NaN，不填 0。PCA 只在训练嵌入上拟合，再变换测试。
- 口袋二阶段：第一阶段在全部训练蛋白上拟合后给测试打分再聚类。
- 测试残基与标签取法参照 `pipeline/eval_l2_frozen32.py`（`results/models/l2/metrics.json` 的 `test_symbols` + `results/l2_labels.json`）。
- 写入 `results/models/l2-evo-0.2/` 与 `results/l2_v3_test.json`。不覆盖 `results/models/l2/`、`results/models/l2-evo-0.1/` 或其他官方 `metrics.json`。不改网站/演示数据。

采用准则（写在打分之前）：测试 AUPRC ≥ `l2-evo-0.1` 冻结测试 AUPRC 0.2545 + 0.01，且相对 `l2-evo-0.1` 同批测试行的配对 bootstrap 95% CI 下界 > 0（n_boot=200，种子 `20261201`）。AUROC 对照为 `l2-evo-0.1` 的 0.7254。fpocket 外部基线 AUPRC 0.360 只作对照，不进特征，不是采纳门槛。不满足则不采用，产品仍为 `l2-evo-0.1`。不得改判据重跑。

诚实标注：只评分一次，结果好坏都报告。这是同一 32 个蛋白的第 4 次打分（`l2-small-0.4`、`l2-small-0.5`（未采用）、`l2-evo-0.1` 各一次）。L2 冻结 32 蛋白使用计数 3→4。`frozen_test_use_count` = 4。ESM 预训练库可能含测试蛋白同源序列，须披露。fpocket / P2Rank 是外部基线，不是 Landfall 特征，也不是「Landfall 预测口袋」。口袋中心命中仍是 `l2-small-0.4` 的 0/32，本次不评。

预登记写入时间：`2026-12-02T01:23:28+08:00`。该时间戳写入之后才打分。

## L2 v5 冻结测试预登记

本节在看到本次冻结测试数字之前写入。训练折门槛已通过，见 `results/l2_v5_gate.json`：116 个训练蛋白，基线 `spatial+rankz+embed32+pocket2s` AUPRC 0.328583；全部组合中训练折 Δ 最大者为 `C`（AUPRC 0.427818，Δ +0.099235，配对 bootstrap 95% CI 0.090727–0.106297，n_boot=200，种子 `20261201`，`passed: true`）。该候选依赖（多种子 MLP + 基线 GBDT 等权平均；ESM 全维隐藏、表格特征、口袋二阶段）均可在测试蛋白上按与训练一致的流程构造；若某依赖当时无法得到，则改用其余组合中 Δ 最大且依赖可得到者。因此允许对冻结 32 评一次。

候选：

- id = `l2_v5_gate.json` 中 `best_id`（当前为 `C`）。
- 训练集 = 全部训练蛋白（与门槛同一批：`ok`、有 AF、残基 ≥60、阳性 ≥8、且 `symbol`/`uniprot` 不在冻结 32）。
- 特征 = v3 最佳去掉 ESM PCA32（改由全维/PCA64/PCA128 嵌入替代，训练折已选 `full`）+ 折内嵌套口袋二阶段对应的全训练拟合口袋二阶段 + 表格特征；C = A 的折内结构 × 多种子（seed 20261201/02/03）等权平均，再与基线 GBDT（`l2-evo-0.2` / v3 最佳）等权平均。与 `pipeline/l2_v5_gate.py` / `src/landfall/l2_v5_features.py` 一致。
- 超参：只用训练折已选定的（C：`embed=full`，`hidden=128`，`dropout=0.1`，`lr=0.001`；MLP 种子固定 20261201/02/03，不得因结果换种子）。不在测试上搜超参。
- 测试蛋白 ESM 嵌入与邻域特征走与训练同一管线；缺失保持 NaN，不填 0。PCA / 归一化只在训练数据上拟合，再变换测试。
- 口袋二阶段：第一阶段在全部训练蛋白上拟合后给测试打分再聚类。
- 测试残基与标签取法参照 `pipeline/eval_l2_frozen32.py`（`results/models/l2/metrics.json` 的 `test_symbols` + `results/l2_labels.json`）。
- 写入 `results/models/l2-evo-0.3/` 与 `results/l2_v5_test.json`。不覆盖 `results/models/l2/`、`results/models/l2-evo-0.1/`、`results/models/l2-evo-0.2/` 或其他官方 `metrics.json`。不改网站/演示数据。

采用准则（写在打分之前）：测试 AUPRC ≥ `l2-evo-0.2` 冻结测试 AUPRC 0.3297 + 0.01，且相对 `l2-evo-0.2` 同批测试行的配对 bootstrap 95% CI 下界 > 0（n_boot=200，种子 `20261201`）。AUROC 对照为 `l2-evo-0.2` 的 0.7563。fpocket 外部基线 AUPRC 0.360 只作对照，不进特征，不是采纳门槛。不满足则不采用，产品仍为 `l2-evo-0.2`。不得改判据重跑。

诚实标注：只评分一次，结果好坏都报告。这是同一 32 个蛋白的第 5 次打分（`l2-small-0.4`、`l2-small-0.5`（未采用）、`l2-evo-0.1`、`l2-evo-0.2` 各一次）。L2 冻结 32 蛋白使用计数 4→5。`frozen_test_use_count` = 5。ESM 预训练库可能含测试蛋白同源序列，须披露。MLP 种子固定且不得因结果换种子。fpocket / P2Rank 是外部基线，不是 Landfall 特征，也不是「Landfall 预测口袋」。口袋中心命中仍是 `l2-small-0.4` 的 0/32，本次不评。

预登记写入时间：`2026-12-02T02:04:55+08:00`。该时间戳写入之后才打分。

## L2 外部独立验证预登记

本节在看到本次外部集模型分数之前写入。不是冻结 32 的第 6 次打分；冻结 32 本轮不再使用（已 5 次）。产品模型仍为 `l2-evo-0.3`。不改 `results/models/` 下已有目录，不覆盖任何官方 `metrics.json`，不改网站/演示/模型卡。

数据源（URL 已实际探测可下载，单文件均 <1 GB）：

- 主集：P2Rank 项目公开的 COACH420 蛋白列表 `https://raw.githubusercontent.com/rdk/p2rank-datasets/master/coach420.ds`（420 行 PDB+chain；HEAD/GET 200，7980 字节）。许可：该 GitHub 仓库未附 LICENSE 文件；COACH420 来自 Yang/Zhang COACH 基准，按原论文引用、研究/教学使用。
- 若 UniProt 去重 + 4-mer 同簇排除 + AF/标签过滤后保留蛋白 <30：在**不放宽去重阈值**的前提下，按文件顺序从 BioLiP2 非冗余表补足到可做的最大集。表：`https://zhanggroup.org/BioLiP/download/BioLiP_nr.txt.gz`（HEAD 200，15207756 字节）。许可：BioLiP 学术使用，须引用 Yang, Roy, Zhang, *NAR* 2013。不整库下载受体/配体坐标包。

去重规则（写在打分之前）：

- 已用蛋白 = L1 训练面板与 L1 已评蛋白、L2 `l2_labels.json` 全部蛋白（含冻结 32）、L3 `l3_per_target.json` 训练/测试靶、demo 基因、`gene_panel_250`。
- 先按 UniProt accession 完全匹配排除。
- 再把候选与已用蛋白的序列（AF 迹或 UniProt FASTA）一并做 `cluster_sequences(k=4, threshold=0.12)`（与训练相同的 4-mer min-containment 连通簇）。候选若与任一已用蛋白同簇则排除。
- **不得放宽** k 或 0.12。排除数写入结果。目标保留 ≥30 个互不相同的 UniProt；不足则如实报告并保留过滤后的最大集。
- 缺 AF F1 模型的蛋白排除并记录。长度 <60 或 >1500 排除。AF 优先本地人类蛋白组 tar（`UP000005640_9606_HUMAN_v6.tar`）；EBI 单条 `AF-{acc}-F1-model_v6/v4` 若 404 则排除，不因此改去重阈值。

标签（必须与训练一致）：

- 结合残基 = 指定基准 PDB 中、SIFTS 映射到该 UniProt 的聚合物原子，与类药配体或有机辅因子任意原子距离 ≤5 Å 的残基并集。
- 排除水/溶剂/结晶试剂、糖、金属离子；有机辅因子保留。规则同 `landfall.ligands.classify_comp` + `experimental_pockets(..., druglike=True)`，与 `pipeline/train_l2.py` 的 `druglike-v1` 相同。
- **不用** COACH/BioLiP 自带的残基编号当标签。差异：基准可能把某些离子/糖位点算正例，本管线会丢掉；只评我们重算后的标签。
- 最少阳性 8、最少评测残基 60（与 L2 训练纳入规则相同）。不在看到分数后改阈值或挑子集。

模型与指标（只评分一次）：

- 加载已保存的 `l2-evo-0.1` / `l2-evo-0.2` / `l2-evo-0.3`，不在本集上重训或搜超参。PCA / 填补 / 标准化只用各模型训练时保存的变换。缺失 ESM/MSA/邻域/嵌入保持 NaN，不填 0。
- 残基级 AUPRC、AUROC；蛋白内平均 AUPRC；置信区间按**蛋白** bootstrap（重抽样蛋白，n_boot=200，种子 `20261201`）。
- 对照：同集 fpocket（Docker 若可用）与 P2Rank（本地 `E:/p2rank_2.5.1` 若可用）仅作外部基线，不进特征。不可用则记录失败，不改为别的工具。
- 采纳规则：本次**不改变产品模型**。只报告能否泛化。相对冻结 32 的 AUPRC 差距写入说明。结果不佳也报告，不得换规则重评。

诚实标注：ESM 预训练库可能含本集蛋白同源。fpocket / P2Rank 不是 Landfall 特征。冻结 32 不评分。

预登记写入时间：`2026-12-02T16:54:00+08:00`。该时间戳写入之后才打分。

