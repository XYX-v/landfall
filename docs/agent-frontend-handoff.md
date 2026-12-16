# 给「全新前端 Agent」的交接包

> 用途：把本文件整份交给负责 UI 的 Agent。  
> 原则：**只给产品和数据，不给任何旧界面。** 旧 UI 全部作废，从零设计。  
> 核对日：2026-12-10。数字只能来自 `results/` 或 `app/public/demo-data/` 里已有 JSON，禁止编造。产品在 `app/`。`web/` 是旧工作台。

---

## 0. 这个 Agent 的任务

从零做一个 **Landfall 公开网站**（研究/教学，非临床）：

- 形态：真正的网站，不是桌面 App，也不是 IDE/工作台。
- 必须能静态部署（GitHub / Gitee Pages），并加 **PWA**（可安装到桌面）。
- 老师最后只看网站：做过的科学工作必须能在网站上被看到、被理解。
- 审美：高端、精致、互动性强、动效好、新用户一看就会用；不要常规 SaaS 卡片墙、不要紫渐变模板、不要 Bootstrap/Material 味。
- 自行去 GitHub 找 star 高的设计 skill，自行打开同类真实网站学习（AlphaFold DB、gnomAD、Nextstrain、ProteinPaint、cBioPortal、Stripe、Vercel、Raycast 等）。

**明确不要做的：** 不要读、不要参考、不要复用下面「黑名单」里的任何文件或设计。

---

## 1. 黑名单（旧 UI，一律不要）

不要打开、不要抄、不要「在此基础上改」：

| 路径 | 为什么 |
|---|---|
| `web/src/ui/` | 旧工作台组件 |
| `web/src/styles/` | 旧 token / 动效 |
| `web/src/App.tsx` 及 `web/src/App.test.tsx` | 旧壳 |
| `site/` | 被否掉的网站草稿 |
| `docs/ui-redesign-brief.md` | 旧「剧场」简报 |
| `docs/ui-website-brief.md` | 旧网站简报 |
| `docs/ui-concepts/` | 概念原型 A/B/C（用户评为丑） |
| `docs/ui-concepts-v2/` | 第二轮原型 P1/P2（用户评为不如参考站） |
| `docs/ui-checkpoints/` | 旧截图 |
| `docs/ui-data-contract.md` | 可另用下面第 5 节，不要连旧前端字段一起搬 |
| 规格文件里的 **§5 / §5A 界面规格**（停靠面板、IDE 布局、打开即工作区） | 用户已明确抛弃 |
| 总验收目标 **C1 第 1 条**「停靠面板 / 单页工作区」的字面要求 | 同上；功能仍要能找到，布局自己定 |

可以读、建议复用的**非 UI** 部分见第 4–6 节。

建议新代码放在全新目录，例如 `app/` 或重建 `web/`，不要在旧 `ui/` 文件上改。

---

## 2. 产品是什么（给设计用的一句话）

**Landfall**：输入一条人类基因突变，同时看到它：

1. 落在哪条转录本 / 蛋白位置（含异构体切换）  
2. 在三维结构里的位置（实验结构 + AlphaFold，pLDDT）  
3. 离药物结合口袋有多近（实验口袋 + 外部工具 fpocket/P2Rank；自研 L2 **不宣称预测口袋位置**）  
4. 相关化合物的实验活性（ChEMBL）  
5. 人群频率与临床数据库证据（gnomAD、ClinVar、GTEx、AlphaMissense）  
6. 三个自训练模型怎么说，以及它们**失败或不够好的时候**

受众：福州大学本科课程老师 + 同学。截止 2026-12-15。不是临床工具。

与另一门课项目 **PanLoom** 完全独立：不要共享 UI 组件、不要复制论文段落。

---

## 3. 作业硬约束（和界面有关的部分）

| 必须 | 说明 |
|---|---|
| 公开在线演示链接 | 未登录、不装软件，浏览器能打开并跑完一个案例 |
| 静态可部署 | HashRouter 或可配置 `base`，适合 GitHub/Gitee Pages |
| PWA | 可「安装到桌面」 |
| 中英文 | 可切换 |
| 亮 / 暗主题 | 可切换 |
| 命令面板 + 快捷键 | 建议保留 ⌘K |
| URL 可还原状态 | 至少：当前页、当前突变、当前异构体、语言、主题 |
| 会话导出 | HTML / JSON / CSV / `reproduce.sh`（已有逻辑可参考 `web/src` 里非 UI 的导出，不要抄布局） |
| 每个数字可点到来源 | 文件名来自 `results/` 或 demo JSON 的 `source` 字段 |
| 页脚 | 「仅研究/教学，不用于临床」+ 数据版本 + 许可 |
| 不编造 | 没有数据就写「未写入」或「缺失」，不要填 0、不要编 URL |

规格里的「打开即工作区 / 停靠 / 五视图同屏」**不是本 Agent 的约束**。用你认为最好的网站信息架构即可，但第 4 节的内容必须能被找到。

---

## 4. 网站上必须能找到的内容（功能清单，不是版式）

老师会按这个清单点。缺一块就等于那块工作白做。

### 4.1 一条突变的调查（金标准样例必须能打开）

演示基因（`web/public/demo-data/index.json` 的 `genes`）：  
BRAF, EGFR, KRAS, TP53, PIK3CA, ABL1, CFTR, HRAS, MET, ALK, PTEN, IDH1, BRCA1, BRCA2, SOD1, GBA, LDLR, F8。

建议首页一键入口至少三条（数据里 `status: "resolved"`）：

- BRAF V600E  
- EGFR T790M  
- ABL1 T315I  

查询解析要支持：HGVS c./p.、rsID、ClinVar ID、坐标、基因+氨基酸变化；歧义时列出候选（数据在 `queries.json`）。

一条突变打开后，用户应能看到：

| 内容 | 数据位置 |
|---|---|
| 人话摘要 + 四套坐标（基因组 / cDNA / UniProt / 结构） | `genes/<SYM>.json` 的 transcripts、structure.locks |
| 全部转录本，标 MANE；切换后后果、蛋白位置、3D、GTEx、AM 一起变 | `transcripts[]`，`is_mane_select` |
| 蛋白位置图（结构域、当前残基） | `uniprot.features` |
| 3D：实验结构、AlphaFold、pLDDT、突变残基、实验配体 | `structure.alphafold` / `experimental`；CIF 路径见字段 `public_cif` / `cif_path` |
| 口袋：实验 / fpocket / P2Rank / Landfall 残基分数，视觉区分；突变到口袋距离 | `structure.experimental.pockets`、`structure.predicted` |
| 配体叠到 AlphaFold：RMSD 与置信（有则显示，冲突要告警） | 见 `results/superposition.json`、基因 bundle 若含则用 |
| ChEMBL 化合物表；「对该突变的预期影响」把**实验配对**和**预测**分行，不编造结合姿势 | `chembl.activities` / `pairs` / `impacts` |
| ClinVar、gnomAD（含祖先分层若字段存在）、GTEx 组织、AlphaMissense 饱和图 | `clinvar` / `gnomad` / `gtex` / `alphamissense` |
| Landfall L1 分数（单独一行，**不要和 AlphaMissense 加总**） | `scores/l1_<SYM>.json`，版本 `l1-evo-0.1` |
| Landfall L2 残基分数（写明覆盖；缺失残基不要填 0） | `scores/l2_<SYM>.json`，版本 `l2-evo-0.3` |
| L3：体积规则；EGFR T790M、ABL1 T315I 与 ChEMBL 实验对照 | `chembl.impacts`、`models.l3` |

两条突变对照、调查会话导出：要有入口。

### 4.2 模型与评估（必须单独成页或成章，不能藏）

产品模型：

| 任务 | 产品 | 关键数字（只引用文件，页面运行时读） |
|---|---|---|
| L1 有害性 | `l1-evo-0.1` | 冻结测试 AUROC/AUPRC **0.9517 / 0.9726** ← `results/l1_evo_test.json`（第 3 次使用）。外部基线 AlphaMissense **0.961 / 0.979**。1 星外部集 0.9325 / 0.9162 ← `results/l1_evo_star1_external.json`。父模型 `l1-small-0.3` 未覆盖。 |
| L2 结合残基 | `l2-evo-0.3` | 冻结 32：AUPRC/AUROC **0.4484 / 0.8448** ← `results/l2_v5_test.json`（第 **5** 次使用）。外部独立 30 蛋白：**0.3869 / 0.8327** ← `results/l2_external_validation.json`。P2Rank 外部集 AUPRC **0.179**。fpocket 在外部集上 **不可用**（Docker 未开），不要写「外部集超过 fpocket」。冻结集上 fpocket AUPRC **0.360**。 |
| L3 活性下降 | 体积规则 `l3-small-0.1` | 可行性 10650 对 / 182 靶 / 6137 骨架 ← `results/l3_feasibility.json`。官方靶点留出体积规则 AUROC/AUPRC **0.718 / 0.342**；GBDT 0.504；双塔 MLP 0.423。**产品不用学习模型。** |

必须展示的诚实结论：

- L1 后几轮训练折候选全部未过门槛（最佳约 +0.006），产品停在 `l1-evo-0.1`。  
- L2 **不宣称预测口袋位置**（口袋中心命中口径过严，oracle top-3 仅 18/116）。  
- L3 标签冲突 **40.7%**（同一突变跨化合物效应不同），是数据噪声上限 ← `results/l3_v2_diagnosis.json`。  
- ESM 预训练可能见过测试蛋白同源序列，须披露。  
- L2 展示覆盖：**105 个基因有分数，155 个缺失**（缺 ESM/MSA 缓存，不填 0）。18 个演示基因全部有 L2。  
- 失败门槛列表：`web/public/demo-data/index.json` 的 `failed_gates`（若有）。

模型卡（链接即可，不必把 markdown 渲成论文）：

- `docs/model-card-L1-evo.md`  
- `docs/model-card-L2-evo-0.3.md`  
- `docs/model-card-L3.md`

### 4.3 研究过程（老师最容易给高分的一页）

做成可理解的叙事，失败也展示。素材：

- 预登记规则：`docs/rule-revision-2026-12-01.md`  
- 门槛与测试 JSON：`results/l1_evo_gate.json`、`l1_evo_test.json`、`l1_v2_gate.json`、`l1_v3_gate.json`、`l2_evo_gate.json`、`l2_v3_gate.json`、`l2_v5_gate.json`、`l2_v5_test.json`、`l2_external_validation.json`、`l3_evo_gate.json`、`l3_v2_gate.json`、`l3_v3_gate.json`  
- 诊断：`results/l1_gap_diagnosis.txt`（覆盖率 26% vs 4.7% 是 L1 提升的原因）、`l2_v3_diagnosis.txt`、`l3_v2_diagnosis.txt`

### 4.4 数据、复现、关于

| 内容 | 文件 |
|---|---|
| 后果 vs VEP（2000 条，一致率 1.0） | `results/consequence_vs_vep.json`，demo：`vep_compare.json` |
| SIFTS 残基（1000 个，0.996） | `results/sifts_residue_check.json` |
| 公开结论复现 ≥3 | `results/public_reproductions.json` |
| 金标准核对 | `results/gold_standard.json` |
| 配体叠合 | `results/superposition.json` |
| 口袋召回 | `results/pocket_recall_drugs.json` |
| 250 基因面板 | 若有 `results/gene_panel_250.json` / `panel_evo_precompute.json`；没有就写未写入 |
| 数据版本与许可 | `DATA_MANIFEST.json`、`NOTICE.md` |
| 代码 MIT；ChEMBL 派生 **CC BY-SA 3.0**；AlphaFold / AM **CC BY 4.0**；gnomAD CC0 | `NOTICE.md` |

---

## 5. 演示数据怎么用

只读，不要改这些文件里的科学数字。

```
web/public/demo-data/
  index.json          # 基因列表、查询、l1/l2/l3 摘要、vep、sifts
  queries.json        # 每条查询的解析、status、后果、坐标
  genes/<SYM>.json    # 一条基因的完整 bundle（很大）
  scores/l1_<SYM>.json
  scores/l2_<SYM>.json
  vep_compare.json
  sifts_check.json
  l3_gate.json
```

`genes/BRAF.json` 顶层键：  
`symbol, assembly, retrieved_at, sources, gene, uniprot, transcripts, clinvar, gtex, active_transcript_id, structure, chembl, gnomad, alphamissense, models`。

`structure.alphafold.public_cif` / `cif_path`：3D 用。  
`scores/l1_*.json`：`cells` 为位点分数。  
`scores/l2_*.json`：`residues`；有 `n_missing` / `missing` 时如实显示。

类型参考（只当数据字典，不当 UI）：`web/src/data/types.ts`。

3D 查看器：项目曾用 Mol*（`pdbe-molstar` CDN）。新站可继续用，也可换 three.js 等，许可要写进 NOTICE。AlphaFold 结构 **CC BY 4.0**，下载 URL 必须实际可访问，记入 `DATA_MANIFEST.json`。

字体：若用 `web/public/fonts/` 的 IBM Plex，已是 SIL OFL 1.1，署名见 `web/public/fonts/NOTICE.md`。可另选可商用、可自托管字体，禁止运行时依赖 Google Fonts（离线演示）。

---

## 6. 建议读、但不要当 UI 规格的文件

| 文件 | 读什么 |
|---|---|
| 本文件 | 任务边界 |
| `README.md` | 产品现状与模型数字（以 `results/` 为准） |
| `NOTICE.md` | 许可与免责 |
| `docs/evaluation.md` | 评估口径 |
| `docs/model-card-L1-evo.md`、`L2-evo-0.3.md`、`L3.md` | 模型说明 |
| `docs/rule-revision-2026-12-01.md` | 预登记与冻结集使用次数 |
| `docs/l2-external-validation.md` | 外部验证叙事 |
| `docs/l3-stop.md` | 为何 L3 停在体积规则 |
| `e:\生物信息学\新选题\两项目总验收目标.md` 的 A、B、C2、D、E、G、H | **功能与科学验收**；跳过 C1 第 1 条和规格 §5 界面 |
| `e:\生物信息学\新选题\项目B_突变落点台_Landfall_规格.md` 的数据、模型、§9 验证 | 跳过 §5、§5A |

技术栈建议（可改，需说明）：Vite + React + TypeScript；HashRouter；静态 `dist`；中英文用一份字典。Windows + PowerShell；不要用 `&&`、不要 heredoc。不要改 git config、不要 commit（除非用户要求）。不要碰 `PanLoom`、不要覆盖 `results/models/*/metrics.json`。

---

## 7. 验收（给这个 Agent 自己对照）

1. 未读黑名单文件，界面不是工作台、不是旧剧场、不是 P1/P2 克隆。  
2. 冷启动：3 秒内知道「这是什么、点哪里开始」。  
3. 三条金标准突变能走完：位置 → 结构 → 口袋/配体 → 化合物 → 证据 → 模型。  
4. 模型页能看到 L1/L2/L3 产品数字、外部基线、失败门槛、外部验证、覆盖缺失。  
5. 研究过程能看到预登记 → 门槛 → 冻结次数 → 外部验证。  
6. 每个展示数字能点到 `results/` 文件名；缺失写「未写入」。  
7. 暗/亮、中/英、PWA、静态构建通过；截图 1366 与 1920。  
8. 页脚非临床声明。  

用户会自己打开看「好不好看」。科学正确优先于花哨；花哨不能替代第 4 节内容。

---

## 8. 已有查询 API（UI 后接，不要自己再造一套分数）

本仓库已经有预计算 lookup/annotate。静态 Pages 仍只读 `demo-data/`；本机/Docker 可跑 REST。

- CLI：`python -m landfall lookup "BRAF V600E"`、`annotate`、`genes`、`serve-api`
- REST：`GET /v1/query?q=`、`GET /v1/variant/{gene}/{hgvs_p}`、`GET /v1/protein/{gene}/l2`、`POST /v1/annotate`、`GET /v1/coverage`、`GET /health`、`/docs`
- 实现：`src/landfall/lookup.py`、`src/landfall/service.py`
- L1/L2 版本以 `scores/*.json` 的 `model_version` 为准（L2 是 `l2-evo-0.3`，不要用基因 bundle 里可能过期的 `models.l2`）
- 缺失分数字段为 `null` + `missing: true`，禁止填 0
