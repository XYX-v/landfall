# L1 v3 训练折升级计划（新信息源）

研究/教学用途，不做临床结论。本文件写于跑实验之前。数字只来自已有 `results/`，实验数字写入后再填，此处不编造。

基线：`l1-evo-0.1` 特征集 `FEATURE_BOTH`（`pipeline/l1_evo_gate.py`）训练折 OOF。GBDT 超参冻结为 `l1-evo-0.1`（depth3 lr0.08 iter120 seed20261119），配对 bootstrap 种子 `20261201`。超参若搜索，只在训练分组内嵌套 `GroupKFold`。缺失不填 0，另加缺失指示列。AlphaMissense 及其他外部预测器分数不是特征。冻结测试（`rows.json` 里 `split=='test'`）不打分、不选型、不调参，只统计特征覆盖率。不评 1 星外部集。不为通过改规则。不覆盖 `results/models/` 官方 `metrics.json`。

动机（已有数字，见 `results/l1_v2_gate.json`）：在「现有特征 + 调参」框架内无候选通过；最佳 `profile+esm+search_blend` ΔAUROC +0.006553613816174919，95% CI 0.004945…–0.008244…，点估计未达 0.01。本轮改试新信息源，不放宽门槛。

## 基线 OOF

对 `l1-evo-0.1` **同一批训练折**、同一套 `GroupKFold(3)`（组=`cluster`）用 `FEATURE_BOTH` 重算 OOF，再与各候选做配对 bootstrap。本轮以本次重算的 OOF 为准做 Δ。

## 候选（label-free）

新列写在 `src/landfall/l1_v3_features.py`。不改 `src/landfall/evo.py` / `conservation.py` 已有函数签名。不覆盖 `data/cache/esm/` 已有 650M wt-marginal 缓存。新缓存放 `data/cache/` 子目录。ESM 预训练库可能含测试蛋白同源，须披露。

| id | 内容 |
|---|---|
| A_ensemble | 多 ESM 模型集成：ESM-2 150M 与已有 650M 的 `esm_llr` 平均与差；ESM-1v 仅当 Hugging Face 上可用且本地已有（或可小量下载）时加入。缺失指示，不填 0。 |
| B_masked_marginal | 掩码边际 llr（位点遮蔽后 logp(mut)−logp(wt)）代替 wt-marginal。需 GPU（约 8GB）；按窗口批处理；只对 L1 蛋白、且只算 L1 行出现过的位点。失败则跳过并记阻塞，不改门槛。 |
| C_mutspec | 突变特异 ESM：`mut_aa` logp − `wt_aa` logp，以及 20 氨基酸上重归一化后的 p(wt)/p(mut) 与 aa20-llr。用已缓存的 unmasked forward logp（`data/cache/esm/`）；不存在才重算。相对「仅 wt_logp」多出 mut 侧信息。 |
| D_struct | 结构感知：AlphaFold CA 8Å 邻域聚合 `esm_llr`（位点对 19 个非 WT 的均值 llr）与 `cons` 的均值/最大值。思路复用 `src/landfall/l2_v3_features.py`，但不套用其「8Å cons 只补 missing」的 L2-v2 兼容分支。 |
| E_combo | A+B+C+D，外加 ESM 末层嵌入 PCA→16（只在外层训练折内拟合，再变换该折验证行）。该候选允许在训练分组内嵌套搜 GBDT 网格。 |

不用的：蛋白内对变异分数做 rank-normalize；AlphaMissense / 其他外部预测器分数当特征；为通过而改 Δ 或 CI 规则。

## 门槛

对同一批训练折、同一套 `l1-evo-0.1` OOF：

`paired_delta_ci(y, p_evo, p_cand, metric="auroc", seed=20261201, n_boot=200)`（`src/landfall/ml_metrics.py`）

通过：点估计 `ΔAUROC >= 0.01` 且 95% CI 下界 `> 0`。与 `docs/rule-revision-2026-12-01.md` 相同，本文件不改那份文档、不放宽。

多个通过时取训练折 Δ 最大的一个。无人通过则写明「无候选通过」，不评冻结测试，不评 1 星。结果弱如实写。

## 产出与禁止

- 写：`docs/l1-v3-plan.md`（本文件）、`src/landfall/l1_v3_features.py`、`pipeline/l1_v3_esm.py`、`pipeline/l1_v3_gate.py`、`results/l1_v3_gate.json`、`tests/test_l1_v3.py`；缓存 `data/cache/esm_150m/`、`data/cache/esm_mm/`、可选 `data/cache/esm_1v/`；嵌入复用 `data/cache/esm_hidden/`
- 不覆盖 `results/models/*/`、不覆盖 `data/cache/esm` 与 `data/cache/swiss_msa` 已有文件、不改 `docs/rule-revision-2026-12-01.md`
- 不碰 PanLoom、`web/`、`demo-data/`、`DATA_MANIFEST.json`、L2/L3 流水线、其他子代理文件
- 不跑冻结测试，不评 1 星外部集

## 训练折结果（跑完后填，来自 `results/l1_v3_gate.json`）

基线训练折 OOF AUROC 0.954908。无候选通过。未打冻结测试，未评 1 星。

- A_ensemble Δ −0.001688（CI −0.002687…−0.000614）不过
- B_masked_marginal Δ +0.001264（CI 0.000088…0.002179）不过（点估计 <0.01）
- C_mutspec Δ −0.001783（CI −0.002283…−0.001202）不过
- D_struct Δ +0.000251（CI −0.000380…0.000964）不过
- E_combo Δ +0.006331（CI 0.004220…0.008370）不过（最佳；点估计仍 <0.01）

ESM-1v 本地没有、未下载（非小量）。150M / 掩码边际 / 隐藏向量均成功。门槛未放宽。
