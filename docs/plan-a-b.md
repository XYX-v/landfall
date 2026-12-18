# Landfall A+B 落地计划

> **作业窗口（至 2027-01-01）**：Lab、Course、250 panel + VCF、`#/audit`、`#/graph` 已进入产品。审计/图谱只读已有 `results/` 与 26 条演示，不是新评测。论文仍要写评估与失败案例。下一产品版本号是 **v1.1.0**（冻结点已是 v1.0.2）。

目标日期：作业截止 2027-01-01（Lab 切片先交）。  
范围：**A = 本科课程/教学用户；B = 计算生物学研究用户**。  
不做：临床决策、全蛋白组、无验证的新模型训练、自由发挥的 LLM 判读。

## 0. 产品定义

Landfall 从“26 条预计算变异的展示站”升级为：

> 一个本地优先、可批量、可审计的变异证据工作台。  
> 公开站点负责展示和教学；研究用户可以在本机对支持的基因/变异运行批量注释。

两条产品线：

| 产品 | 面向 | 默认数据 | 运行方式 |
|---|---|---|---|
| **Landfall Atlas** | A 教学 / 公开演示 | 18 基因、26 条精选记录 | GitHub Pages 静态站 |
| **Landfall Lab** | A 批量课堂 / B 研究 | 先 26 条；后续 250 面板 | 本机 API + 本机页面/CLI |
| **Course Mode** | A 教师与学生 | 26 条案例 | 静态、本地进度、无登录 |
| **Model Audit / Evidence Graph** | B 研究 | 250 面板与冻结结果 | 本机/研究视图 |

Evidence Graph 是 Lab 的数据/查询底座，不是另一套独立前端。

## 1. 第一原则

1. **来源优先**：每个数字带 release、model version、source；缺失保持缺失，不填 0。
2. **适用域优先**：L1/L2 只对覆盖的基因/位点给分；不支持就明确 `unsupported`。
3. **本机优先**：批量输入默认不上云，不保存患者标识。
4. **教学与研究共用数据**：Course Mode 不另造一套假案例，直接引用 Atlas/Lab 的真实变异。
5. **不重训练模型**：v0.1 只使用现有冻结结果和预计算分数；模型审计先做验证，不做新训练。

## 2. 分阶段步骤

### Phase 0：收尾与契约（先做，1–3 天）

1. **补主工具页免责声明**
   - 位置：首页、搜索、突变、基因页；当前这些页面没有常驻 `Research/teaching only; not for clinical decisions`。
   - 可采用固定细条，或让工具页也渲染 footer 的免责声明部分。
   - 验收：任何主页面首屏/底部都能看到免责声明；中英文同步。
2. **同步文档**
   - `README.md` 当前仍写着“不支持 live”和旧读法；更新为当前 API opt-in/新 UI 状态。
   - 新增 `docs/prd-a-b.md`（本文件可升级为正式 PRD）、`docs/data-release.md`、`docs/lab-api.md`。
   - 记录 `/v1/annotate`、`/v1/query`、CLI `annotate` 的输入/输出。
3. **固定范围与适用域**
   - 输入：先 `gene + amino acid change`，其次 CSV/TSV；VCF 放 Phase 3。
   - 变异类型：先 missense SNV；其他类型明确 `unsupported`。
   - 基因：v0.1 先 18 个 demo 基因；Phase 3 扩到 250 面板。
   - 转录本：v0.1 固定 MANE/active transcript；后续再开放多转录本。
   - 定义 `status`：`ok` / `partial` / `missing` / `unsupported` / `ambiguous`。
4. **250 面板数据盘点**
   - 现有结果：`results/gene_panel_250.json`、`results/panel_l2_evo_precompute.json`、L1 panel 结果。
   - 统计：L1 覆盖 227/250，L2 覆盖 105/260（250 面板 + 10 demo extras）。
   - 检查 250 基因是否有可用的 gene bundle（序列、MANE、结构、ClinVar、gnomAD、GTEx、ChEMBL）；没有就列入 Phase 3 的打包任务，不能直接假定可用。
   - 产出：`docs/panel-support-matrix.md`，每个基因一行：L1/L2/L3/AM/结构/ChEMBL/ClinVar 是否有数据。
5. **定义统一输出 schema**
   - 建议 `landfall.annotation.v1`：

```json
{
  "schema": "landfall.annotation.v1",
  "release": "2026.12",
  "query": "BRAF V600E",
  "input_id": "row-1",
  "status": "ok",
  "gene": "BRAF",
  "mutation": "V600E",
  "transcript": "ENST00000646891",
  "consequence": {"hgvs_c": "...", "hgvs_p": "...", "protein_pos": 600, "in_cds": true},
  "scores": {
    "l1": {"value": 0.99, "available": true, "model": "l1-evo-0.1"},
    "am": {"value": 0.99, "available": true},
    "l2": {"value": 0.60, "available": true, "model": "l2-evo-0.3"},
    "l3": {"value": null, "available": false, "reason": "not_in_train_split"}
  },
  "evidence": {"clinvar": [], "gnomad": {}, "gtex": {}, "pockets": [], "compounds": []},
  "applicability": {"transcript_apply": true, "model_domain": "panel", "notes": []},
  "sources": [],
  "disclaimer": "Research and teaching only. Not for clinical decisions."
}
```

   - 每个 `null` 都必须带 `reason`；不能把缺失写成 0。
6. **冻结本阶段分支/标签**
   - 建议分支：`feat/lab-v0.2`；完成前不改变 Atlas 数据。

### Phase 1：Landfall Lab 垂直切片（A+B 共用，约 1 周）

目标：用户能在本机粘贴/上传一批变异，得到可排序、可追溯、可下钻的结果表。

1. **后端扩展（先于 UI）**
   - 现有 `lookup.py` 只解析 demo 查询；把 `gene_aa` 匹配扩展到 Lab 的 18 基因/26 条预计算范围。
   - 复用 `/v1/annotate`（批量）和 `/v1/query`；如需新增，只加：
     - `GET /v1/meta`：release、支持基因、覆盖统计、版本；
     - `POST /v1/annotate`：输入数组，返回每行 `landfall.annotation.v1`。
   - 每个 batch 行返回 `input_id`、`query`、`status`，不能因为一行失败让整批失败。
2. **CLI 扩展**
   - 现有 `python -m landfall annotate` 已支持 text/tsv/csv/json 与 `--format`；补充：
     - `--release` 输出 release 版本；
     - 输入中保留 `input_id`；
     - 输出 `status`/`reason` 列；
     - 文档示例 `docs/batch-example.csv`。
   - 验收命令：

```powershell
python -m landfall annotate docs\batch-example.csv --format csv --out lab-demo.csv
```

3. **Landfall Lab 页面**
   - 新路由：`#/lab`。
   - 入口按钮：Header 或 Home 的“实验室/Lab”；不要挤占现有 26 条展示。
   - 功能：
     - 连接本地 API 的显式按钮/状态（复用已有 opt-in，不自动探测）；
     - 粘贴框 + 文件选择（CSV/TSV） + “载入 26 条演示”；
     - 批量结果表：查询、基因、状态、L1、AM、L2、ClinVar、gnomAD、结构/口袋/化合物摘要；
     - 状态筛选、排序、搜索；
     - 行内“打开详情”复用现有 `#/v/...`；不在 Atlas 的点显示适用域说明；
     - 导出 CSV/JSON；
     - 中英文、390px 无障碍。
   - 关键文件：
     - `app/src/App.tsx`（新增路由）
     - `app/src/pages/Lab.tsx`（新）
     - `app/src/lib/api.ts`（批量接口）
     - `app/src/lib/batch.ts`（解析/展示）
     - `app/src/components/Chrome.tsx`（导航）
     - `app/src/lib/i18n.ts`、`styles/`。
4. **Lab 结果页的行为**
   - `ok`：可打开详情；显示 score 来源。
   - `partial`：显示有哪些层缺失。
   - `unsupported`：不发模型分数，不跳详情；说明支持域。
   - `ambiguous`：展示候选，要求用户选择。
   - 任何批量结果底部常驻临床边界。
5. **验收**
   - 粘贴 20 条 demo 变异：20/20 有明确状态；
   - 其中至少 1 条缺失 AM/结构/口袋：显示 `partial` 而非 0；
   - 输入 1 条非 demo 的 `BRAF V600K`：在已连接 API 时返回本机 L1/L2 或 `unsupported`，不伪造 3D/ClinVar；
   - 未连接 API 时，不请求 localhost；提示如何连接；
   - 导出 CSV/JSON 含 release、来源、免责声明；
   - 26 个现有突变页回归，无 ErrorBox。

### Phase 2：Course Mode（A，约 1 周，可与 Phase 1 并行）

目标：教师可直接用于课堂；学生能“预测—揭示—解释”，不需要登录。

1. **案例数据**
   - 新建 `app/public/course/cases.json`（或 `public/reference/` 下），先 6 个案例：
     - BRAF V600E：L1/AM高、ClinVar冲突、配体距离；
     - EGFR T790M：药敏、L858R 口袋距离不适用；
     - ABL1 T315I：没有实验口袋、L3/ChEMBL配对；
     - KRAS G12C：MANE 188 vs UniProt 189 的适用性提醒；
     - BRCA2 M1V：无同包结构，如何解释缺失；
     - 一个 L1/AM 分歧或 L1/L2/L3 失败案例。
   - 每个案例包含：案例问题、预测选项、揭示步骤、依据、来源、讨论题、常见误解。
   - 直接复用现有 26 条记录，不新造数字。
2. **Course 页面**
   - 新路由：`#/course`（或 `#/teach`）。
   - 学生模式：选案例 → 先回答 2–3 个预测题 → 逐层揭示证据 → 显示解释与来源 → 标记完成。
   - 教师模式：`?role=instructor` 显示答案、讲稿、课堂提问；可复制“课堂链接”。
   - 无登录，进度存本地；分享只带案例 ID。明确说明源码可被查看，不是防作弊系统。
   - 现有 Guide 的七步读法/五道讨论题保留，增加“进入案例模式”入口。
3. **验收**
   - 6 个案例均能完成；预测答案只在提交后显示；
   - 教师链接能显示讲解；学生链接不泄露答案；
   - 390px 可用；中英文；
   - 教师可在 10 分钟内用现成案例开始上课。
4. **课堂试点**
   - 找 1 次课（≥10 人）试用，记录：
     - 每案例用时、完成率、学生最困惑的一步；
     - 哪些解释被误读；
     - 教师是否愿意再次使用。
   - 结果写入 `docs/usability.md`。

### Phase 3：研究深水区（B，约 2–4 周，分批）

#### 3.1 250 面板数据包与 VCF

1. 把 250 panel 的数据打包为本机 Lab 的 release：
   - 基因/转录本/序列、MANE、结构、口袋、ClnVar/gnomAD/GTEx/ChEMBL、L1/L2/L3；
   - 采用 per-gene JSON 或 SQLite/DuckDB；
   - 每个文件带 release、生成时间、来源、覆盖。
2. 支持 VCF/MAF 解析：
   - 先 missense SNV；indel/剪接/无义标记 `unsupported`；
   - 多等位、重复、未匹配基因单独报告；
   - 不默默丢弃。
3. CLI/API 加 `panel` 范围：
   - `landfall annotate --scope panel`
   - 批量接口采用同一 schema；支持输入 ID。
4. 验收：
   - 50 条面板变异批量完成，行级状态、来源、release 完整；
   - L1 227/250、L2 105/260 的支持矩阵与数据页一致；
   - 对未覆盖的 AM/L2/结构不填 0；不存在“推测分数”。

#### 3.2 Model Audit Lab

1. 在现有 Models 数据上做交互页（`#/audit` 或 Models 子页）：
   - 分基因、分结构域、分替代类型/保守性等亚组表现；
   - 校准曲线/Brier、置信区间；
   - 冻结测试使用次数、外部验证、失败案例；
   - L2 0/32、L3 低于体积规则的失败案例浏览；
   - 模型版本/适用域/ESM leakage 说明。
2. 可选：上传预测表与冻结集比较；强制按预注册规则、记录使用次数，不做反复调参。
3. 不做：通用排行榜、无冻结集的新模型宣传、临床结论。

#### 3.3 Evidence Graph / 查询构建器

1. 先做 1 个真实查询场景：
   - “找出 EGFR 中，位于口袋、对某药物 ≥10× 下降、ClinVar 致病、L1/AM 分歧的变异。”
2. 再支持基因/药物两个入口：
   - 基因页加 lollipop/结构域/结构/覆盖/ClinVar 概览；
   - 药物页按化合物反查变异/耐药配对。
3. 数据仍由 Lab release 提供；Atlas 可只展示预计算查询结果。
4. 验收：给出 3 个课程/研究问题，查询结果可追溯、可导出、没有无来源结论。

### Phase 4：硬化与发布（持续，最后 3–5 天集中）

1. **回归**：
   - 26 个 Atlas 突变页、4 种导出、PWA 离线、87 个来源按钮、Compare 来源、本地 API 连接/断开。
   - 新增：Lab batch、Course 案例、250 panel、VCF 解析。
2. **质量**：
   - 390px 无重叠/无截断；键盘操作；英文残留；a11y 标签；错误态。
   - 本地 API 不自动探测；无患者标识上传；CORS/token 说明。
3. **文档**：
   - README、CHANGELOG、`docs/prd`、`docs/data-release.md`、`docs/lab-api.md`、`docs/course-guide.md`。
   - 公开数据/模型版本与许可。
4. **发布**：
   - 先发 Atlas 静态站更新（不改变现有 26 条）；
   - 再发 Lab/CLI 的 GitHub Release 与安装说明；
   - 版本示例：`v0.2.0`（Lab+Course 垂直切片）、`v0.3.0`（250 panel/VCF）、`v0.4.0`（Model Audit/Evidence Graph）。
5. **不做**：
   - 不在没有临床验证的情况下发布治疗/用药建议；
   - 不把 250 面板批量结果包装成临床解释。

## 3. 建议的执行顺序

```text
Phase 0 收尾/契约
        ↓
Phase 1 Batch 垂直切片 ──→ Phase 2 Course Mode
        ↓                         ↓
Phase 3.1 250 panel + VCF    课堂试点
        ↓
Phase 3.2 Model Audit ──→ Phase 3.3 Evidence Graph
        ↓
Phase 4 硬化/发布
```

## 4. 第一个可交付物（我建议从这开始）

**Landfall Lab v0.2 垂直切片：**

1. `landfall annotate` 对 18 基因/26 条 demo 可读 CSV/TSV 并输出带 `input_id`/status 的表格；
2. `#/lab` 页面粘贴/上传后能调用本机 API，展示结果表，点击打开已有突变页，导出 CSV/JSON；
3. 未连接 API 时清晰引导，不做后台 localhost 探测；
4. 所有主工具页有常驻免责声明；
5. 回归 26 个现有页面、4 种导出、PWA 离线；
6. 更新 README 与 API/CLI 文档。

**完成后再做**：Course Mode；然后是 250 panel/VCF；最后才是 Model Audit/Evidence Graph。  
这样能最快得到一个对 A 和 B 都真实可用的东西，而不是先堆一个新页面。
