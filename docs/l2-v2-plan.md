# L2 v2 训练折升级计划

研究/教学用途，不做临床结论。本文件写于跑实验之前。数字只来自已有 `results/`，实验数字写入后再填，此处不编造。

Landfall 口袋 = 用本模型残基分数 `pockets_from_scores` / `cluster_pockets` 聚类。fpocket / P2Rank 只作外部基线，不进特征，也不叫「Landfall 预测口袋」。冻结 32 个蛋白（`results/models/l2/metrics.json` 的 `split.test_symbols`）不打分、不选型、不调参。

## 蛋白集合

- 训练蛋白：`l2_labels.json` 中 `ok`、有 AF、残基数 ≥60、阳性 ≥8，且 `symbol` 或 `uniprot` **不在** `split.test_symbols`。
- `results/l2_evo_gate.json` 记 148 蛋白 / 39860 残基。该脚本读的是 `metrics["test_symbols"]`（顶层为空），冻结 32 可能被算进「训练折」。v2 **按 `split.test_symbols` 排除**，基线 OOF 在同一批真正训练蛋白上重算，不沿用那份可能泄漏的 148。
- 对照：`results/l2_evo_test.json` 训练侧为 116 蛋白 / 31486 残基。

## 基线

`l2-evo-0.1`：`L2_FEATURES + [esm_wt_logp, esm_missing, msa_depth]`。Swiss-Prot `cons`/`wt_freq`，ESM-2 650M 缓存 `data/cache/esm/<acc>.json`，MSA `data/cache/swiss_msa/<acc>.json`。缺失保持 NaN，不填 0。GBDT 超参取已有 `results/models/l2/gbdt.pkl`（只读，不覆盖 `results/models/*`）。

训练折 OOF：`GroupKFold(n_splits=3)`，组 = 蛋白。

已有数字（不可当 v2 结论）：训练折（该 JSON 的 148）AUPRC 0.207→0.247；冻结测试 AUROC/AUPRC 0.725/0.255（`results/l2_evo_test.json`，本轮不重打）。

## 候选（label-free，ligand-free）

| id | 内容 |
|---|---|
| seq | 序列邻域：位置 ±3、±7 窗口内 `esm_wt_logp` 均值/最小值、`cons` 均值/最大值。窗口内无观测则为缺失。 |
| struct | 结构邻域：每个残基对 8 Å 内（CA 距离，`add_geometry` 的 trace 坐标，不含自身）残基的 `cons`、`esm_wt_logp` 取均值/最大值。无邻居观测则为缺失。 |
| zscore | 蛋白内 z-score：`esm_wt_logp_z`、`cons_z`。该蛋白有限值 <2，或该位点原值缺失 → 缺失，**不填 0**。 |
| search | 模型：外层仍是按蛋白 `GroupKFold(3)` OOF；每折训练集内再按蛋白嵌套 `GroupKFold` 搜 `pipeline/train_l1.py` 的 `GBDT_GRID`（mean AUPRC）。 |

组合：`seq+struct`、`seq+zscore`、`struct+zscore`、`seq+struct+zscore`，以及 `search` 加在 `l2-evo-0.1` 上和加在 `seq+struct+zscore` 上。

新列写在 `src/landfall/evo_features_l2.py`，不改 `src/landfall/evo.py` / `conservation.py`。

## 门槛

对同一批训练折、同一套 `l2-evo-0.1` OOF：

`paired_delta_ci(y, p_evo, p_cand, metric='auprc', seed=20261201, n_boot=200)`

通过：`Δ >= 0.01` 且 CI 下界 `> 0`。超参只在训练蛋白内选。通过与否只看训练折；本轮不打冻结测试。

## 口袋中心（仅训练蛋白）

口径对齐 `pipeline/diagnose_l2_geometry.py` / `results/l2_geometry_diag.json` 的残基聚类定位（非 ligsite 格点）：

- 分数：OOF（`l2-evo-0.1` 与最佳候选各一份）
- `pockets_from_scores(..., top_frac=0.1, center_mode="mean")`（与 `l2-small-0.4` 一致）
- `pocket_center_hit(..., radius=4.0, top_n=3)`；`residue_overlap(..., top_n=3)` 作 recall
- 蛋白命中 = 该蛋白 `n_hit > 0`

fpocket / P2Rank：仅当 `data/slices/pockets` 已有该训练蛋白缓存时在同一蛋白上算同样口径，外部对照；没有就不算。不把工具输出当特征。

## 产出与禁止

- 写：`docs/l2-v2-plan.md`（本文件）、`src/landfall/evo_features_l2.py`、`pipeline/l2_v2_gate.py`、`results/l2_v2_gate.json`、`results/l2_v2_pocket_train.json`、`tests/test_l2_v2.py`
- 不覆盖 `results/models/*/`、不写 `data/cache`、不改 `docs/rule-revision-2026-12-01.md`、不碰 PanLoom / L1 流水线 / `web/` / `demo-data/` / `DATA_MANIFEST.json`
- 不跑冻结 32 测试
