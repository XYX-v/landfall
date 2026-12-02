# Landfall

把**一条突变**同时落到异构体、蛋白位置、实验结构 / AlphaFold、口袋、配体和化合物活性上，在同一个可停靠工作区里调查。

仅用于研究与教学，**不用于临床决策**。

当前状态：演示基因 **BRAF / EGFR / KRAS**；产品模型 `l1-evo-0.1`、`l2-evo-0.3`、`l3-small-0.1`（体积规则）。官方 `results/models/l1/` 与 `results/models/l2/` 未覆盖。评估数字只来自 `results/`，见 `docs/evaluation.md`。

## 本机运行

需要 Node 20+ 与 Python 3.11+。

```powershell
python tools/dev.py data
cd web
npm install
npm run dev
```

`python tools/dev.py data` 会探测并下载白名单文件，写出 `demo-data/` 和 `DATA_MANIFEST.json`。ChEMBL SQLite（约 5 GB）需另外跑完整下载后再执行 L3 可行性。

浏览器打开终端提示的本地地址。测试：

```powershell
python tools/dev.py test
```

已有冻结权重时，`python tools/dev.py train` 不会重训，只会跳过 L1/L2/L3。

## 模型（测试集各报一次）

数字来自 `results/models/*/metrics.json` 与补全报告，不在 README 里四舍五入成新结论。

- **L1** 结构感知有害性，4-mer 簇留出。产品 `l1-evo-0.1` 冻结测试 AUROC/AUPRC **0.9517 / 0.9726**（`results/l1_evo_test.json`，第 3 次使用）。AlphaMissense 外部基线 0.961 / 0.979。父模型 `l1-small-0.3` GBDT 0.900、GNN 0.911 未覆盖。模型卡 `docs/model-card-L1-evo.md`。
- **L2** 配体接触残基。产品 `l2-evo-0.3` 冻结 32 AUPRC/AUROC **0.4484 / 0.8448**（`results/l2_v5_test.json`，第 5 次使用）；外部独立验证 30 蛋白 **0.3869 / 0.8327**（`results/l2_external_validation.json`）。对照 fpocket AUPRC **0.360**、P2Rank 0.248（冻结集）。口袋中心命中仍是 `l2-small-0.4` 的 0/32，**不宣称预测口袋位置**。见 `docs/model-card-L2-evo-0.3.md`。
- **L3** ≥10 倍效力下降。可行性 10650 对 / 182 靶 / 6137 骨架。官方靶点留出：体积规则 0.718 / 0.342；GBDT 0.504；双塔 MLP 0.423。BRAF 在测试靶点，产品只用体积规则。噪声上限：同一突变跨化合物 y 混杂 **40.7%**（`results/l3_v2_diagnosis.json`）。见 `docs/model-card-L3.md` 与 `docs/l3-stop.md`。

化合物表「对该突变的预期影响」把 ChEMBL 实验配对和预测分行。EGFR 含 T790M；模型页有 ABL1 T315I。

## 仓库

两个课程项目互不共享代码。本仓库只做 Landfall；泛基因组图是另一个独立仓库。

## 许可

代码 MIT。ChEMBL 派生数据必须按 CC BY-SA 3.0 署名，见 `NOTICE.md`。
