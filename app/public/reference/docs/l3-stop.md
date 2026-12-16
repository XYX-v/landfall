# L3：冻结 `l3-small-0.1`

研究/教学用途，不做临床结论。数字只来自 `results/`。冻结测试集没有重跑。

Landfall L3 的冻结模型是 `l3-small-0.1`。标签：同一文献、人源 WT/突变/化合物 pChEMBL 对，`y=1` 当 `wt_pchembl − mutant_pchembl ≥ 1`（≥10 倍效力下降）。特征不含活性值、P2Rank、fpocket、AlphaMissense。

## 分工

| 任务 | 谁来做 | 依据 |
|---|---|---|
| 新蛋白上的 ≥10 倍效力下降 | 取代基体积变化规则 | target hold-out 上唯一明显好于随机的方法 |
| 同蛋白、新骨架上的效力下降 | Landfall GBDT（scaffold hold-out） | 内验证与外验证一致；不能当成新靶点泛化 |
| 学习模型（GBDT / 双塔）预测新蛋白 | 不采用 | target hold-out 上等于或差于随机 |

没有训练 `l3-small-0.2`。train 组内几何实验未过门槛。没有把化合物指纹当作新靶点模型的主要信号。

## 数据（抽取一次）

来源：`results/l3_extract.json`。

- 10650 对；阳性 1605；182 个 UniProt；191 个 tid；6349 个化合物；6137 个 InChIKey-14；904 篇文献
- 配对：同一 `tid` + `molregno` + `standard_type` + `doc_id`；`variant_sequences.tax_id=9606`
- 类型：IC50 7478，Kd 1292，Ki 1019，EC50 587，AC50 257，Potency 17
- `SINGLE PROTEIN` 10319；其余为嵌合/复合物等

## Target hold-out（官方，只报一次）

来源：`results/models/l3/metrics.json`。UniProt 不跨集合。Train 9017（127 个蛋白，阳性 1255）；test 1633（55 个蛋白，阳性 350）。重叠 `[]`。测试阳性率 0.214。

| 方法 | AUROC | AUPRC | 备注 |
|---|---|---|---|
| 体积变化规则 | 0.718（CI 0.693–0.747） | 0.342（CI 0.304–0.383） | train 上在 charge/volume/blosum 中选出 |
| 逻辑回归 | 0.557 | 0.238 | 突变 + 理化描述符，无哈希指纹 |
| GBDT | 0.504（CI 0.469–0.539） | 0.213 | 与随机一致 |
| 双塔 MLP | 0.423 | 0.204 | 差于随机 |
| GBDT 无突变（只化合物） | 0.388 | 0.171 | 化合物特征伤害跨蛋白迁移 |
| GBDT 无化合物（只突变） | 0.603 | 0.254 | 仍低于体积规则 |

Train 组内 GBDT AUPRC 0.157（train 阳性率约 0.139），当时就已经没有跨蛋白信号。体积规则的 Brier 不可与概率模型比较（分数是原始 `|delta_volume|`）。

Train 约 42% 行来自 P00533 / P00519 / Q9UM73。Test 阳性中 P32245（MC4R）占 95/350。化合物指纹学的是激酶配体，迁不到 GPCR。

## Scaffold hold-out（第二协议，只报一次）

同一文件。InChIKey 前 14 位不跨集合。Train 7331 / test 3319（阳性 1116 / 489）。

| 方法 | AUROC | AUPRC |
|---|---|---|
| GBDT | 0.806（CI 0.784–0.826） | 0.493（CI 0.453–0.532） |
| 双塔 MLP | 0.608 | 0.226 |

内验证 AUPRC 0.487，与测试 0.493 一致。这是「已知靶点、新化合物」，不是新靶点。

## 产品与论文怎么写

- 可以写：对没见过的蛋白，可迁移信号是取代基体积；学习模型没有超过这条规则。
- 可以写：同一靶点换骨架时，GBDT 可以分开效力下降（scaffold 0.806）。
- 不可以写：L3 能预测新靶点耐药或临床用药。

## 几何实验（仅 127 个 train 蛋白）

来源：`results/l3_geom_train.json`。测试的 55 个 UniProt 未下载、未评分、未用于选模型。127/127 个 train 蛋白有 AlphaFold F1；9017/9017 行突变位点都对上了几何。候选特征：突变理化性质 + pLDDT / burial / cleft / ligsite / pocketness 等配体无关量。不含化合物指纹，不含 P2Rank/fpocket。

预注册门槛：GroupKFold OOF AUPRC 比 `|delta_volume|` 至少高 0.03。结果：**fail**（ΔAUPRC = −0.014）。

| 方法（仅 train OOF） | AUROC | AUPRC |
|---|---|---|
| 体积变化规则 | 0.600 | 0.191 |
| ligsite 规则 | 0.502 | 0.139 |
| pocketness 规则 | 0.486 | 0.134 |
| GBDT 只突变 | 0.533 | 0.151 |
| GBDT 只几何 | 0.491 | 0.133 |
| GBDT 突变+几何 | 0.535 | 0.176 |

口袋几何对效力下降几乎没有信号。突变+几何仍低于体积规则，未训练 `l3-small-0.2`，冻结测试集未重跑。

## 不做什么

- 不把 P2Rank/fpocket/AlphaMissense 放进 L3 特征
- 不重切 55 个测试蛋白
- 不再把分子图双塔用到 55 个 target-holdout 测试蛋白上。训练折上的一次探索写在 `results/l3_graph_tower_train.json`，标记为探索，不替代 `l3-small-0.1`。
- 口袋残基图同样只在 train 折上跑过（`results/l3_pocket_graph_train.json`）。预注册门槛是 OOF AUPRC 比体积规则高 0.03。结果 gate fail，ΔAUPRC = −0.054。未评分 55 个测试蛋白，没有 `l3-small-0.2`。
