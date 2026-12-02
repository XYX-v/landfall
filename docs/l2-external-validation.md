# L2 外部独立验证

数字只来自 `results/l2_external_validation.json`。预登记见 `docs/rule-revision-2026-12-01.md`（`2026-12-02T16:54:00+08:00`）。冻结 32 未再评分。产品仍为 `l2-evo-0.3`。研究/教学，不做临床结论。

## 数据

- 主集：P2Rank [COACH420](https://raw.githubusercontent.com/rdk/p2rank-datasets/master/coach420.ds)（420 链）。SIFTS 映射 412 → 本地人类 AF 69 → UniProt 排除 37、4-mer 同簇排除 4，余 27。
- 不足 30：按文件顺序补 [BioLiP2 NR 表](https://zhanggroup.org/BioLiP/download/BioLiP_nr.txt.gz)（15.2 MB；未下受体/配体整库）。同阈值去重后再取。
- **保留 30** 个 UniProt（残基 10933，阳性 734）。已用蛋白 778。阈值 k=4、containment 0.12 **未放宽**。
- 标签与训练相同：mmCIF 上 5 Å 类药/有机辅因子接触，排除水/离子/糖。**不用** COACH/BioLiP 自带残基号。EBI AF 单条 v4/v6 对非人条目 404，故只留本地人类 AF；COACH420 多数物种被排除。

## 一次评分

| 模型 | AUPRC | AUROC | 蛋白内平均 AUPRC |
|---|---|---|---|
| l2-evo-0.3 | 0.3869 | 0.8327 | 0.4744 |
| l2-evo-0.2 | 0.3024 | 0.8127 | 0.3689 |
| l2-evo-0.1 | 0.2545 | 0.7518 | 0.3104 |
| P2Rank（29 蛋白） | 0.1793 | 0.6740 | — |
| fpocket | 不可用（Docker daemon down） | — | — |

0.3 的蛋白 bootstrap 95% CI：AUPRC 0.298–0.482，AUROC 0.772–0.881（n_boot=200，种子 20261201）。相对 P2Rank AUPRC +0.208。缺失 ESM/MSA/嵌入未填 0（覆盖率均为 1.0）。

## 与冻结 32 的差距

冻结 32 上 l2-evo-0.3 为 AUPRC **0.4484** / AUROC 0.8448。本集 AUPRC **低 0.0615**，AUROC 低 0.012。可能原因：

1. **ESM 同源泄漏**：冻结集与预训练/训练分布更近；本集仍可能含 ESM 见过的同源，但配体与长度分布不同（阳性率 6.7% vs 冻结 9.9%，AUPRC 对患病率敏感）。
2. **分布**：只评到有本地人类 AF 的 COACH/BioLiP 蛋白，不是完整多物种 COACH420。
3. 标签按训练规则重算，离子/糖位点被丢掉，与原基准位点不完全相同。

0.3 > 0.2 > 0.1 的顺序与冻结集一致，且明显优于 P2Rank。AUPRC 从冻结集掉到外部集，说明冻结 0.4484 **不能**当成泛化数字。未改规则、未挑子集、未改产品模型。
