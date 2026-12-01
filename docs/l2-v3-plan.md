# L2 v3 训练折升级计划

研究/教学用途，不做临床结论。本文件写于跑实验之前。数字只来自已有 `results/`，实验数字写入后再填，此处不编造。

Landfall 口袋 = 用本模型残基分数 `pockets_from_scores` / `cluster_pockets` 聚类。fpocket / P2Rank 只作外部基线，不进特征，也不叫「Landfall 预测口袋」。冻结 32 个蛋白（`results/models/l2/metrics.json` 的 `split.test_symbols`）不打分、不选型、不调参。不覆盖 `results/models/` 下官方 `metrics.json`。

## 动机（已有数字）

L1 补 MSA+ESM 后训练折大涨。L2 v2 相对 `l2-evo-0.1`：最佳 `seq+struct+zscore+search` AUPRC 0.234834 → 0.254998（Δ +0.020163），口袋中心命中 5→4/116（`results/l2_v2_gate.json`、`results/l2_v2_pocket_train.json`）。假设：缺的是空间/口袋级信息，不是再堆序列进化。

诊断见 `results/l2_v3_diagnosis.txt`（OOF 重算；数字只来自 `results/` 或该次计算）。

## 蛋白集合

与 v2 相同：`l2_labels.json` 中 `ok`、有 AF、残基数 ≥60、阳性 ≥8，且 `symbol` 或 `uniprot` **不在** `split.test_symbols`。对照：116 蛋白 / 31486 残基 / 3597 正例。

## 基线

当前 L2 v2 最佳：`seq+struct+zscore+search`。

- 特征 = `L2_EVO` + 序列窗口 ±3/±7 + CA 8Å 邻域 cons/esm_wt_logp 均值最大值 + 蛋白内 `esm_wt_logp_z`/`cons_z`
- 外层 `GroupKFold(n_splits=3)`，组 = 蛋白
- 每折训练集内再按蛋白嵌套 `GroupKFold` 搜 `GBDT_GRID`（mean AUPRC）
- 缺失保持 NaN，不填 0
- GBDT 随机种子取已有 `results/models/l2/gbdt.pkl`（只读）

本轮在同一批训练蛋白上重算该基线 OOF，不沿用 JSON 里的点估计做配对（配对必须同一套行）。

## 候选（label-free，ligand-free）

全部叠在基线特征之上。超参协议与基线相同（外层 3 折 + 折内嵌套搜 `GBDT_GRID`）。缺失特征不填 0，另加缺失指示列（0/1）。PCA / 口袋二阶段只在外层训练折内拟合或生成。

| id | 内容 |
|---|---|
| spatial | CA 8Å/10Å 邻域：`cons`、`esm_llr`（位点平均 logp(mut)−logp(wt)，19 个非 WT）、`esm_wt_logp`、`sasa` 的均值/最大值；v2 已有的 8Å cons/esm 均值最大值不重复进列，只补缺失指示与新键/10Å；含残基级 `esm_llr` |
| embed16 | ESM-2 650M 末层每残基隐藏向量（缓存 `data/cache/esm_hidden/`），外层训练折内 PCA→16 维；半精度优先；显存不够则 150M→8M |
| embed32 | 同上，PCA→32 维 |
| rankz | 蛋白内百分位排名（cons / esm_wt_logp / esm_llr / sasa）；邻域内 z 分数（自身相对 CA 8Å/10Å 邻域含自身，有限值 <2 → 缺失） |
| pocket2s | 口袋级二阶段：用**该候选其余特征**在训练折内嵌套 OOF 打残基分，`pockets_from_scores(top_frac=0.1, center_mode=mean)` 聚类，把簇分/秩/大小/到最近簇中心距离写回残基；第一阶段用冻结 GBDT 超参（不再套搜），第二阶段才嵌套搜。测试蛋白：第一阶段在全部训练蛋白上拟合后打分再聚类 |
| spatial+rankz | 1+4 |
| spatial+embed32 | 1+3 |
| embed32+rankz | 3+4 |
| spatial+rankz+embed32 | 1+3+4 |
| spatial+rankz+pocket2s | 1+4+5 |
| spatial+rankz+embed32+pocket2s | 1+3+4+5 |

新列在 `src/landfall/l2_v3_features.py`。不改 `src/landfall/evo.py` / `conservation.py`。不把 fpocket / P2Rank 输出当特征。

ESM 预训练库可能含训练/测试蛋白同源。嵌入不算冻结测试。

## 门槛（见本文件之后才跑）

对同一批训练折、同一套基线 OOF：

`paired_delta_ci(y, p_v2best, p_cand, metric='auprc', seed=20261201, n_boot=200)`

通过：点估计 `Δ >= 0.01` 且 95% CI 下界 `> 0`。超参只在训练蛋白内选。通过与否只看训练折；本轮不打冻结测试。结果弱如实写，不改门槛。

## 口袋中心（仅当至少一候选通过；仅训练蛋白）

口径与 `results/l2_v2_pocket_train.json` 相同：

- 分数：OOF（v2 最佳基线与本轮通过且 Δ 最大的候选各一份）
- `pockets_from_scores(..., top_frac=0.1, center_mode="mean")`
- `pocket_center_hit(..., radius=4.0, top_n=3)`；`residue_overlap(..., top_n=3)` 作 recall
- 蛋白命中 = 该蛋白 `n_hit > 0`

对照 v2 的 5→4/116。fpocket / P2Rank 仅当 `data/slices/pockets` 已有该训练蛋白缓存时算外部对照。

## 产出与禁止

- 写：`docs/l2-v3-plan.md`（本文件）、`results/l2_v3_diagnosis.txt`、`src/landfall/l2_v3_features.py`、`pipeline/l2_v3_diagnosis.py`、`pipeline/l2_v3_embed.py`、`pipeline/l2_v3_gate.py`、`results/l2_v3_gate.json`、通过则 `results/l2_v3_pocket_train.json`、`tests/test_l2_v3.py`、嵌入缓存 `data/cache/esm_hidden/`
- 不覆盖 `results/models/*/`、不改 `docs/rule-revision-2026-12-01.md`、不碰 PanLoom / L1 流水线 / `web/` / `demo-data/` / `DATA_MANIFEST.json`
- 不跑冻结 32 测试
- 新结果文件用 `l2_v3_` 前缀

## 训练折结果（跑完后填，来自 `results/l2_v3_gate.json`）

基线 AUPRC 0.254998。过门槛：embed16 Δ+0.029460；embed32 +0.057690；spatial+embed32 +0.061606；embed32+rankz +0.059991；spatial+rankz+embed32 +0.060715；spatial+rankz+pocket2s +0.013172；spatial+rankz+embed32+pocket2s +0.073585（最佳）。不过：spatial +0.003630（CI 下界<0）；rankz +0.005483；pocket2s +0.004909；spatial+rankz +0.008658。口袋中心：蛋白命中仍 4/116，配体中心命中 4→5。未打冻结测试。
