# Landfall 网站式 UI 简报

> 只调研、不定稿代码。不改 `web/`，不碰 PanLoom。核对日：2026-12-03。URL 均为本机实测；失败项单独标注。
> 相对 [`ui-redesign-brief.md`](ui-redesign-brief.md)：旧方向仍是「可停靠 HUD 工作台」。本文按用户「要网站、不要工作台」重写。数字不抄，只指向 `results/`。

现栈（只读）：React 18.3.1 + TS 5.7 + Vite 6 + Zustand 5；图表自绘 SVG；Mol* 为 CDN `pdbe-molstar`；IBM Plex 已自托管；无动画库。现导航是调查/结构/化合物/模型/关于；调查是 IDE 分栏（`SplitHandle` + 左栏/底抽屉）。空态三入口已是 V600E / T790M / T315I。`App.test` 仍断言进「结构」后轨道不卸载。

---

## A. 理念与视觉方向

产品隐喻是**落点**：一条突变同时砸在异构体、蛋白尺、3D、口袋、配体、活性、人群/ClinVar/AM、Landfall 分数上。老师只看网站，所以首页必须能讲清「这是什么、怎么用、做过什么」；探索页必须一看就会。

**推荐唯一方向：铜针刻度站。** 排版为先、大字号、留白、一处有力主视觉（铜针落入暗色 3D）。暗色为默认舞台；浅色改冷石灰纸（避开现 `--bg #f3f1eb` 奶油底，避免 frontend-design 所列「奶油+陶土」生成味）。强调色只用铜针 `#c9a46a` / 突变针 `#e36d4a`。字体继续 IBM Plex Sans + SC + Condensed + Mono（OFL 1.1，已自托管）。致病性色沿用 `tokens.css` 色盲向，实验/预测用形+色双编码。

与通用模板的区别：不是 Inter/紫渐变/功能卡片墙；不是 VS Code 停靠；不是旧简报的 HUD 剧场（3D 被面板围住、用户说怪且不会用）；不是 AlphaFold DB 百科条目滚屏。首页是杂志式科学产品站；探索页是**印好的图版网格**（固定构图），不是可拖 IDE。

禁止：全大写 eyebrow、每块卡片 fade-up、危害度总分、编造空态数字。大胆只用在铜针与主视觉演示一处。

---

## B. 站点地图与导航

极薄顶栏：`Landfall` | 开始探索 | 模型与评估 | 研究过程 | 数据与关于 | 右：怎么用 · ⌘K · 中/EN · 主题。品牌回首页。现「结构/化合物」**并入探索页**，不再当顶栏页。

| 路由 `page=` | 目的 | 主要模块 |
|---|---|---|
| `home`（默认） | 3 秒懂产品、敢点进去 | 大标题、会动的 3D 演示、三步、三示例、成果数字、信任条 |
| `explore` | 一条突变做完调查 | 人话摘要、步骤条、大 3D、固定联动网格、怎么用、命令面板 |
| `models` | 看 L1/L2/L3 与评估 | 产品模型、对照基线、失败门槛、数字→`results/` |
| `process` | 让老师看见研究过程 | 预登记→门槛→冻结测试→外部验证时间线；失败也展示 |
| `about` | 数据、许可、免责 | 版本表、基因面板、金标准、引用 |
| `guide`（可选叠层） | 怎么用 | 四步 + 词汇表；探索页右上常驻同一入口 |

键盘：⌘K 全局；探索页保留 Alt+D/L、数字键改跳站点页。URL 必须还原 `page/q/iso/ev/pins/pocket/guide`（不再编码分栏像素）。

---

## C. 首页

**一句话：** 输入一条突变，同时看到它落在异构体、蛋白、3D、口袋、配体和证据上。

**三步上手（真序列，可用编号）：** ① 点一个示例或输入 HGVS/rsID ② 看针和 3D 对到残基 ③ 看口袋/配体与 ClinVar·gnomAD·AM·Landfall。主按钮「开始探索」进 `explore`，未选突变则带空网格+三示例。

**三个一键示例**（`LANDING_ENTRIES`，须 `resolved`）：BRAF V600E、EGFR T790M、ABL1 T315I。L858R / G12C / R175H 放「更多」不进英雄区。

**主视觉演示：** 全幅暗色 Mol*（BRAF AF，V600 铜针）。首次编排一次：针落下 → 残基对焦 → 一句人话出现。点示例则演示切到该突变并跳转探索。禁止自动循环干扰；`reduced-motion` 则静帧。

**成果数字区（只引用文件，页面运行时读；无文件则「未写入」）：**

| 区块 | 来源 |
|---|---|
| 后果 vs VEP | `results/consequence_vs_vep.json` |
| SIFTS 残基 | `results/sifts_residue_check.json` |
| 250 基因面板 | `results/gene_panel_250.json` |
| 金标准核对 | `results/gold_standard.json` |
| 公开结论三项 | `results/public_reproductions.json`（`alphamissense_clinvar` / `kinase_positions` / `gnomad_constraint_clinvar`） |
| L1 产品 | `results/l1_evo_test.json`（父模型 `results/models/l1/metrics.json` 不覆盖） |
| L2 产品 | `results/l2_v5_test.json`；外部 `results/l2_external_validation.json` |
| L3 可行性/产品 | `results/l3_feasibility.json`；`results/models/l3/metrics.json`（体积规则） |
| 配体叠合 | `results/superposition.json` |
| 口袋召回 | `results/pocket_recall_drugs.json`、`results/l2_pocket_summary.json` |

数字可点到 `models`/`process` 对应节，并显示文件名。失败门槛不藏：链到 `process`。

**信任条（页脚+首页底）：** 研究/教学、非临床；数据版本来自 `DATA_MANIFEST.json` 与 `demo-data/index.json`；代码 MIT；ChEMBL 派生 CC BY-SA；AM CC BY 4.0。

---

## D. 探索页（无拖拽停靠）

构图：单页工作区、**固定 CSS 网格**，不滚动或仅证据表内滚。右上「怎么用」常驻。

```
┌ 顶栏（站点导航）                              [怎么用] ⌘K ┐
├ 人话摘要：BRAF p.Val600Glu · 激酶激活环 · 距配体 … · 四套坐标 ┤
├ ①选突变  ②看位置  ③口袋与配体  ④证据与模型     omnibox   ┤
├ 大 3D Mol*（≥50% 宽）    ┬ 轨道 view-track + 蛋白尺 view-protein ┤
│ 残基焦点 / 口袋表面      ├ 证据 view-evidence（ClinVar·gnomAD·AM·L1）│
│ 实验配体 / AF 叠合       └ 化合物 view-chem + 口袋四态芯片         │
└ 对照/导出：按钮打开 sheet（非 IDE 底抽屉）                         ┘
```

同屏五视图（testid 不改名）：`view-track` `view-protein` `view-mol` `view-chem` `right-evidence`；`coord-lock` 写入人话摘要。1920 全开。1366：3D 仍最大；轨道+蛋白变矮；证据与化学分上下格仍同屏；对照 sheet 默认关。步骤条点 ③ 只**滚动/高亮**口袋与表，不卸载视图。

异构体是步骤②的芯片（标 MANE），不是左 IDE 大纲。固定突变=摘要下小芯片，满 2 条可开对照 sheet。命令面板：固定、切异构体、口袋源、演示、导出、去模型页。

§5 联动表行为不变（换过渡，见 G）。

### C1 / C2 如何满足

| 条 | 做法 |
|---|---|
| C1-1 单页工作区 | **探索页**是单页工作区；站点打开是首页。放弃「打开即工作区」字面 |
| C1-1 停靠/侧栏/底抽屉 | **放弃拖拽停靠**；侧栏→步骤芯片；底抽屉→对照/导出 sheet |
| C1-2 ≥5 联动同屏 | 上列五视图固定网格；`linkage.test.tsx` 每行保留 |
| C1-3 命令面板/快捷键/URL | 保留 ⌘K；URL 加 `q/iso/ev/pins/pocket/page`，去掉 layout 像素 |
| C1-4 会话导出 | sheet 内 HTML/JSON/CSV/Mol* 快照/`reproduce.sh`（现 `sessionExport`） |
| C1-5 主题/i18n/空加载错/引导/演示 | 首页三示例+探索引导；`demoPlay` 改在探索页播 V600E |
| C1-6～11 | 页脚版本许可；大表虚拟化；数字可点来源；键盘；截图；`usability.md` |
| C2 omnibox～对照～导出 | 全在探索页 |
| C2 评估/模型页 | `models`；证据栏仍有 L1 行，不与 AM 加总 |
| C2 L2 四口袋 / L3 列 | 步骤③；实验实线、预测虚线、Landfall 点线 |
| C2 复现≥3、≥250 基因、金标准 | 首页数字 + `about`/`process` 列表，值来自上表文件 |

### 请拍板的字面放弃（规格原文）

1. C1-1 / §5「打开即是单页工作区」→ 打开是**网站首页**，工作区在「开始探索」。
2. C1-1 / §4.10 / §5A M0「停靠面板、拖拽调整、保存布局」→ 固定网格，无 `SplitHandle`。
3. §5「类似专业 IDE 的停靠布局」「全屏无滚动页面」→ 探索页一屏网格；首页/模型/过程**允许滚动叙事**。
4. §5 ASCII 左大纲+底抽屉常驻 → 芯片 + sheet。
5. 顶栏「结构」「化合物」独立页 → 并入探索；`App.test`「深潜不卸载」改为「探索五视图同屏挂载」。
6. 旧简报 R0「可停靠 HUD」整段作废。

**不放弃：** ≥5 联动同屏、联动表测试、命令面板、URL 还原突变/异构体、C2 全部功能、空/加载/错、非临床、色盲向、1366/1920、动效≤300ms。

---

## E. 研究过程页与模型评估页

**过程页 = 可交互时间线**（横向锚点，滚动对齐章节）。节点来自 `docs/rule-revision-2026-12-01.md` 的预登记逻辑 + `results/*_gate.json` / `*_test.json`。点节点展开：当时门槛、是否通过、冻结测试次数、是否采纳。失败原样展示（如 L3 学习模型未替换体积规则；L2-small-0.5 未采纳；口袋中心命中仍以 `l2_pocket_summary.json` 为准，不声称坐标预测）。

建议锚点：预登记规则 → L1 门槛/冻结（`l1_evo_gate.json` `l1_evo_test.json`）→ L2 多轮门槛与冻结（`l2_evo_gate.json` `l2_v3_gate.json` `l2_v5_gate.json` 及对应 test）→ L2 外部 30（`l2_external_validation.json`）→ L3 可行性与退路（`l3_feasibility.json` `l3_v2_gate.json` `l3_v3_gate.json` `models/l3/metrics.json`）→ 映射核对（VEP/SIFTS）→ 叠合与口袋召回 → 公开三项。每个数字旁文件名，点击打开 JSON 路径说明（静态站用 blob/新标签展示摘要，不编造）。

**模型页：** 三栏叙事而非三张同等卡片：L1 有害性、L2 结合残基、L3 活性影响。每栏：人话任务 → 产品版本 → 基线对照 → 消融/失败 → 模型卡链接（`docs/model-card-*.md`）。现 `pages.tsx` 的校准/曲线/复现/门槛/外部/口袋/叠合/金标准**全部迁入并分组**，禁止再堆成无标题数字墙。L1 不与 AM 加总；fpocket/P2Rank 标「外部基线」。

---

## F. 易用性清单

- 首次：首页演示可跳过；进探索若 `landfall.onboarded` 未写，步骤条高亮①并气泡「点一个示例」。四步与现 `Onboarding` 对齐，文案改人话。
- 术语：异构体 / MANE / pLDDT / 口袋 / pChEMBL / AUROC / 冻结测试 — tooltip + `guide` 词汇表。
- 每区块一句「这里看什么」（轨道=密码子落点；蛋白尺=域与针；3D=残基与配体；化学=活性，无 PDB 不画姿势；证据=多源并排无总分）。
- 空：三示例+输入例句。错：解析失败给原因，不静默改转录本；`demo-error` 保留。加载：与轨道同几何骨架，不转圈挡 3D。
- 键盘：Tab 顺序=步骤条→3D 控件→蛋白尺→表；⌘K；Escape 关 sheet/引导。
- 移动端：首页可滚；探索变单列（3D 上、步骤、摘要、其余手风琴），**声明 1366 仍要五视图同屏，&lt;768 为降级**，验收以 1366/1920 为准。

---

## G. 动效清单

统一 `--ease: cubic-bezier(0.22, 1, 0.36, 1)`。微交互 160ms；换突变/异构体 260ms（硬顶 300ms，§5A）；针滑与相机 280ms。

1. 首页：仅一次落针编排。2. 探索换突变：摘要 crossfade、针滑、Mol* `select({focus:true})`。3. 异构体：轨道/蛋白/GTEx/AM 260ms 内替换。4. 步骤条：高亮平移，不翻页。5. sheet：`popIn` 220ms。6. 过程页：滚动钉住时间线（`prefers-reduced-motion` 则瞬时切章）。7. 禁止每块 fade-up、禁止 CSS transform `.mol-host`。

`prefers-reduced-motion` + 设置开关（已有 `reducedMotion`）：飞入改 jump，滚动叙事改切章。View Transitions 可选，减动时关。

---

## H. 技术落地

保持 React+TS+Vite+Zustand+CSS 变量，不引入 Tailwind/Bootstrap。路由：继续 hash（`#/?page=home&q=…`），`Page` 扩为 `home|explore|models|process|about`。动画：90% CSS；Motion（MIT，[motion.dev](https://motion.dev/)）仅当页面过渡 CSS 不够，tree-shake `motion`。GSAP 标准许可非 OSI，不用。字体：现 `web/public/fonts/` + NOTICE。Mol*：继续 PDBe 插件，禁止第二套 3D。表：饱和图虚拟化；化学表保 `chem-row-*`。

---

## I. 迁移计划

不改数据契约。截图 `docs/ui-checkpoints/rW-*.png`。

| 里程碑 | 交付 | 复用 | 重写 | 截图 |
|---|---|---|---|---|
| W0 站点壳 | token（浅色改冷灰）、顶栏、首页静帧、空探索网格 | fonts、tokens 致病性色、`Mark` | `AppChrome` 导航、去掉 `SplitHandle`、新 `Home` | 首页暗/亮 × 1366/1920；探索空网格 |
| W1 探索网格 | 五视图固定布局、步骤条、人话摘要、怎么用 | `views.tsx` `MolCanvas` `CommandPalette` `sessionExport` store 状态 | `Workspace` 布局；废 layout 宽高 URL | V600E/T790M/T315I 同屏五视图 |
| W2 联动 | §5 表全绿；URL `q/iso` | `linkage.test.tsx` 每行、testid | `App.test` 首页不再要求四空视图；删「结构页仍挂载轨道」 | 切异构体、点饱和图、无姿势提示 |
| W3 叙事页 | 过程时间线+模型页分组 | `pages.tsx` 读数逻辑 | 拆 Models/Process/About | 失败门槛可见；数字旁文件名 |
| W4 动效与打磨 | 落针、针滑、减动、axe | `demoPlay` `Onboarding` `SettingsDialog` | 引导文案 | motion on/off；打印 |

**测：** 选择器绑 testid；fixture `TEST V2E`；联动 8 行不删。W4 前不加 Playwright 依赖。M2/M4 用户测试仍写 `docs/usability.md`。

验收：打开像网站；探索一屏会用；老师在过程/模型页能看到预登记、失败、VEP/SIFTS、叠合、口袋、250 面板、三项复现；未复制参考站布局/配色/文案。

---

## 附录：实测来源（借交互/IA，不抄代码/素材）

| URL | 状态 | 可借 |
|---|---|---|
| https://raw.githubusercontent.com/anthropics/skills/main/skills/frontend-design/SKILL.md | 200 | 题材驱动、避模板五宗罪、动效克制、排版为先。仓库 LICENSE 404，只借原则 |
| https://github.com/anthropics/skills | 200 | Agent Skills 索引 |
| https://alphafold.ebi.ac.uk/ | 200 | 搜索先于条目；例子芯片；3D 是主角不是工具箱 |
| https://alphafold.ebi.ac.uk/entry/P15056 | 200 | 条目路由；不抄分区 |
| https://ourworldindata.org/ | 200 | 大数字+出处；主题页叙事，不是 dashboard 卡片墙 |
| https://linear.app/ | 200 | 英雄区嵌真产品；极薄顶栏；命令面板语法 |
| https://linear.app/method | 200 | 「方法」独立成站，对应本「研究过程」 |
| https://stripe.com/ | 200 | 暗色英雄+稀疏 UI、一句价值主张 |
| https://stripe.com/payments | 200 | 产品页滚动节奏 |
| https://vercel.com/ | 200 | 营销+产品一体，导航少而硬 |
| https://gnomad.broadinstitute.org/ | 200（SPA 壳） | 搜索先于图 |
| https://github.com/broadinstitute/gnomad-browser | 200 MIT | 浏览器形态，不抄 UI |
| https://www.genomenexus.org/ | 200（SPA 壳） | 变异一站注释；URL 带查询 |
| https://github.com/genome-nexus/genome-nexus | 200 | 注释 API 形态 |
| https://molstar.org/ | 200 | WebGL 嵌入、叠合；现插件上游 |
| https://github.com/molstar/molstar | 200 MIT | 程序化选残基 |
| https://github.com/PDBeurope/pdbe-molstar | 200 | 与现 CDN 一致 |
| https://docs.nextstrain.org/ | 200 | Narrative 是一等文档；首页 nextstrain.org **403** |
| https://github.com/nextstrain/nextstrain.org | 200 | 站点源 |
| https://docs.cbioportal.org/user-guide/by-page/#mutations-tab | 200 | Mutations / Details 分栏语法；cbioportal.org **403** |
| https://github.com/cBioPortal/cbioportal | 200 | 产品源 |
| https://github.com/cBioPortal/mutation-mapper | 200 | 棒棒糖+3D 独立包；**不再引入 3Dmol** |
| https://github.com/observablehq/framework | 200 ISC | 预计算快照+数据叙事；observablehq.com GET **429** |
| https://github.com/observablehq/plot | 200 | 图表语法索引 |
| https://github.com/stjude/proteinpaint | 200 | 蛋白可视化交互；LICENSE **学术使用**，禁搬代码 |
| https://carbondesignsystem.com/ | 200 | 密度与层，不抄组件 |
| https://github.com/gztchan/awesome-design | 200 | 设计索引 |
| https://developer.mozilla.org/en-US/docs/Web/CSS/@media/prefers-reduced-motion | 200 | 减动 |
| https://developer.mozilla.org/en-US/docs/Web/API/View_Transitions_API | 200 | 可选页过渡 |
| https://motion.dev/ | 200 MIT | 仅作后备 |
| https://raw.githubusercontent.com/IBM/plex/master/LICENSE.txt | 200 OFL | 保留名 Plex |
| https://gsap.com/community/standard-license/ | 200 | 非 OSI，不用 |
| https://github.com/Ensembl/ensembl-vep | 200 | 后果对照语境 |

未通：nextstrain.org 403；cbioportal.org 403；observablehq.com / framework GET 429（首页 HEAD 曾 200）；observablehq.com/plot HEAD 308 未跟；anthropics LICENSE 404。不引用未通页的具体视觉。
