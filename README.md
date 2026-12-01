# Landfall

把**一条突变**同时落到异构体、蛋白位置、实验结构 / AlphaFold、口袋、配体和化合物活性上，在同一个可停靠工作区里调查。

仅用于研究与教学，**不用于临床决策**。

当前状态：演示基因 **BRAF / EGFR / KRAS**；冻结模型 `l1-small-0.3`、`l2-small-0.4`、`l3-small-0.1`。评估数字只来自 `results/`，见 `docs/evaluation.md`。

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

- **L1** 结构感知有害性，4-mer 簇留出。AlphaMissense AUROC 0.961；GNN 0.911；GBDT 0.900；去结构消融 0.739。基线 A 是基因级 LOEUF，不是全基因组 AF。模型卡 `docs/model-card-L1.md`。
- **L2** 配体接触残基。Landfall GBDT AUROC/AUPRC 0.700 / 0.225；P2Rank 0.638 / 0.248；fpocket 0.747 / 0.360。口袋中心命中弱于 P2Rank，定位已停，见 `docs/l2-localization-stop.md`。
- **L3** ≥10 倍效力下降。可行性 10650 对 / 182 靶 / 6137 骨架。官方靶点留出：体积规则 0.718 / 0.342；GBDT 0.504；双塔 MLP 0.423。BRAF 在测试靶点，产品只用体积规则。见 `docs/model-card-L3.md` 与 `docs/l3-stop.md`。

化合物表「对该突变的预期影响」把 ChEMBL 实验配对和预测分行。EGFR 含 T790M；模型页有 ABL1 T315I。

## 仓库

两个课程项目互不共享代码。本仓库只做 Landfall；泛基因组图是另一个独立仓库。

## 许可

代码 MIT。ChEMBL 派生数据必须按 CC BY-SA 3.0 署名，见 `NOTICE.md`。
