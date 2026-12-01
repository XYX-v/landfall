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
| L2 | `l2-small-0.4`，`l2-small-0.5`（未采用），本次 `l2-evo-0.1` | 3 | 4 |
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
