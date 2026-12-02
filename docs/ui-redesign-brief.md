# Landfall UI 重设计简报

> 只调研、不定稿代码。不改 `web/`。借鉴交互语法，不复制布局/配色/图标/文案/素材。
> 核对日：2026-12-03。下列 URL 均为本机 HTTP 实测；失败项单独标注，不得当已访问。

## 0. 现状（为何「停靠工作台」怪）

现栈：React 18.3.1 + TS 5.7 + Vite 6.0 + Zustand 5.0；图表自绘 SVG；Mol* 为 CDN `pdbe-molstar@3.3.2`（非 npm）；无动画库、无字体自托管。`tokens.css` 已有亮/暗与色盲向致病性色。

调查页是 IDE 分栏：左大纲 / 上轨道 / 中蛋白条 / 下 3D∥化学表 / 右证据 Tab / 底抽屉。五个顶栏页（调查、结构、化合物、模型、关于）会**卸载**调查工作区（`App.test.tsx` 明确断言进「结构」后 `view-track` 消失）。主对象「一条突变」被切成工具箱，3D 只是一块等权面板。

URL 只还原 `lang/theme/page/pocket/布局`，**不还原** `activeQuery` / 异构体 / 证据 Tab（`workspace.ts`）。`reducedMotion` 有 store 位但无 UI 开关。空态芯片是 `DEMO_ENTRIES`：BRAF V600E、EGFR L858R、KRAS G12C、TP53 R175H、ABL1 T315I；**没有 EGFR T790M**。

必须保住：C1 单页工作区 + 侧栏 + 底抽屉 + 可停靠；同屏 ≥5 联动视图；命令面板/快捷键/URL；C2 全功能；§5 联动表每行有测试；§9 首屏 ≤3s、异构体 ≤300ms。

---

## A. 设计理念与方向

产品隐喻是**落点**：一条突变同时砸在异构体、蛋白尺、3D、口袋、配体、活性、人群/ClinVar/AM、Landfall 分数上。视觉应像仪器台，不像 VS Code，也不像卡片墙。

原则（吸收 [frontend-design skill](https://github.com/anthropics/skills/blob/main/skills/frontend-design/SKILL.md)，Apache 2.0 仓库）：从题材长出外观；大胆只用在一处；禁止 SaaS 卡片组、全大写 eyebrow、奶油底+衬线+陶土强调、酸绿黑底、Bootstrap 味。文案用用户语言（「这条突变落在哪」），失败/空态给下一步。

| | 方向 1：落点剧场（推荐） | 方向 2：粘性 3D + 单页滚动 |
|---|---|---|
| 结构 | 3D 铺满舞台；轨道/蛋白/化学/证据是可停靠 HUD | 上固定 3D，下滚分区（结构页雏形） |
| 突破点 | 突变是主角，仪器围着它转 | 叙事章节，适合第一次讲解 |
| 风险 | 1366×768 密度；HUD 与 WebGL 层叠 | 滚动时同屏不足 5 视图，顶 C1/§5A |
| 适合 | 调查主线、联动测试、对照/导出抽屉 | 结构/模型深潜，不当默认 |

**推荐方向 1。** 理由：规格要求「一屏做完一次调查、不翻页」；滚动会把化学表/证据栏推走。剧场把 3D 从「第四块面板」升成舞台，停靠能力仍在（HUD 可拖、可叠、可收成轨），侧栏与底抽屉保留。结构页可改为剧场的「深潜层」而非另开一页。

---

## B. 信息架构

默认永远是调查剧场。顶栏五页改为**同一舞台上的深度**，不卸载五视图。

同屏五视图（测试 id 不改）：`view-track` 顶栏轨道、`view-protein` 蛋白尺、`view-mol` 舞台、`view-chem` 右侧或底托化学表、`right-evidence` 证据检查器。外加 `coord-lock` 四套坐标、`left-sidebar` 调查大纲、`bottom-drawer` 对照/时间线/导出。

```
┌ 极薄顶栏：Mark | 突变身份（大号） | omnibox | 数据版本 | 中/EN | 主题 | ⌘K ┐
├ 左轨(可折叠/停靠)     ┼──────── 3D 舞台（Mol*，突变残基为焦点） ────────┼ 证据检查器 ┤
│ 三次「落点」入口        │ 四套坐标条叠在舞台上沿（genome/cDNA/UniProt/结构） │ ClinVar…  │
│ 已固定 / 候选           │ 蛋白尺贴舞台下沿；红针=当前残基                   │ AM 饱和图 │
│ 异构体（MANE 标）       │ 化合物表默认底托，可停到右                       │ GTEx/评估 │
│ 口袋源四态              └─────────────────────────────────────────────────┘           │
├ 底抽屉：对照 | 时间线 | 导出 | 日志 ───────────────────────────────────────────────────┤
└ 页脚免责声明 · 数据版本 · 许可 ───────────────────────────────────────────────────────┘
```

「结构 / 化合物 / 模型」= 舞台变焦：结构展开口袋/叠合/序列；化合物拉满表+L3 列；模型展开评估。`view-track` 等保持挂载（可用 CSS 压缩，不卸载）。

联动（§5 表，行为不变、过渡见 D）：

| 动作 | 必须同时发生 |
|---|---|
| 切换异构体 | 轨道、蛋白条、3D 残基、GTEx、AM、后果文字 |
| 点蛋白条 | 3D 高亮、轨道定位密码子、证据滚到位点 |
| 点 3D 残基 | 蛋白条定位、可生成候选、列出已知变异 |
| 点饱和图格 | 候选突变 + 其余视图更新 |
| 点化合物 | 表高亮；有 PDB 则 3D 亮配体/口袋，否则明示无姿势 |
| 切换结构 | 配体/口袋/RMSD 同步，保留当前突变 |
| 固定突变 | 进左栏、可对照、写入会话 |
| 筛选化合物 | 图表与表一致 |

---

## C. 设计 token

**字体（均可自托管、免费商用 OFL）**

| 角色 | 字体 | 许可（实测） |
|---|---|---|
| UI / 中文 | IBM Plex Sans + IBM Plex Sans SC | SIL OFL 1.1，保留名 Plex。[LICENSE](https://raw.githubusercontent.com/IBM/plex/master/LICENSE.txt)、[README 含 `@ibm/plex-sans-sc`](https://raw.githubusercontent.com/IBM/plex/master/README.md) |
| 坐标 / HGVS | IBM Plex Mono | 同上 |
| 突变身份（可选紧缩） | IBM Plex Sans Condensed | 同一家族，避免第二套性格 |

不用 Inter 当主 UI（太「默认生成页」）。Source Serif 4 / Fraunces / JetBrains Mono / Source Han Sans 亦 OFL，本方向不采用。Google Fonts CDN 不作为运行时依赖（首屏与离线）；`npm` 包 woff2 打进 `web/public/fonts/`，NOTICE 署名。

**色板**（沿用现有色盲向，扩展舞台）

致病性/频率/pLDDT 继续 `tokens.css`：`#0072b2 / #56b4e9 / #c4b000 / #e69f00 / #d55e00`；实验 `#009e73`、预测 `#cc79a7`（与实验必须可区分）。强调色不用陶土、不用酸绿。

| token | 暗（默认舞台） | 亮 |
|---|---|---|
| `--bg` | `#07090c` | `#f3f1eb` |
| `--surface` | `#12161c` | `#fffcf7` |
| `--text` | `#e8edf4` | `#16181d` |
| `--accent` | `#c9a46a`（落点铜） | `#8a5a12` |
| `--danger` / 突变针 | `#e36d4a` | `#c1121f` |
| `--mol-bg` | `#05070a` | `#0e1218`（3D 始终偏暗） |

对比：正文 vs 底 ≥ 4.5:1；突变针 vs 舞台 ≥ 3:1。色盲友好只用于分类色，不用红绿互为唯一编码（口袋源用形：实线实验、虚线预测、点 Landfall）。

**间距 / 圆角 / 阴影 / 层级**

4/8/12/16/24。圆角：舞台 0；芯片 6；检查器 10。阴影仅浮层 `0 16px 40px rgba(0,0,0,.35)`。`z`: 舞台 0 · HUD 10 · 顶栏 20 · 抽屉 25 · 命令面板 40 · 对话框 50 · tooltip 60。

---

## D. 动效

一条曲线：`--ease: cubic-bezier(0.22, 1, 0.36, 1)`（已在 `app.css`）。时长：微交互 120–180ms；异构体/视图换 220–280ms（硬顶 300ms）；相机飞入 240–300ms；条形/热图 220ms；骨架脉冲 1.2s。禁止每块卡片 fade-up。

清单：

1. 首次进入：只编排一次——突变名落位、针出现、3D 对焦；其余静。
2. 换突变：坐标条数字 crossfade；针沿蛋白尺滑到新位点；Mol* `select({focus:true})` 飞入（现 `MolCanvas` 已 focus 残基，补缓动与 reduced-motion 瞬切）。
3. 换异构体：轨道/蛋白/GTEx/AM 内容在 280ms 内替换；超时不算通过。
4. 悬停：芯片 180ms 背景，不位移（避免 1366 抖动）。
5. 聚焦：`--focus` 双环，键盘可见。
6. 条形：gnomAD 祖先、GTEx 用 `width` + `--ease`。
7. 骨架：现 `skel-line` 改为与真实轨道同几何的占位，无数据不编造坐标。
8. 命令面板：沿用 `popIn` 220ms。

`prefers-reduced-motion: reduce` 已切动画（MDN：[prefers-reduced-motion](https://developer.mozilla.org/en-US/docs/Web/CSS/@media/prefers-reduced-motion)）。补：设置页开关写入已有 `reducedMotion`；相机飞入改为 jump；View Transition 不启用。

性能：60fps 只要求 HUD/条/针，不要求 Mol* 重绘达标。禁止 CSS transform 整个 `.mol-host`（与 WebGL 冲突）。首屏 demo 切片 ≤3s：字体子集、Mol* 脚本 defer、3D 可后于轨道/蛋白出现。

---

## E. 新用户

**首次 3 条（demo 已 resolved）**：`demo-data/index.json` + `queries.json` 含 BRAF V600E、EGFR T790M、ABL1 T315I，`status: "resolved"`。首次空舞台只放这三颗「落点」；L858R/G12C/R175H 进「更多样例」（规格空态列表仍覆盖）。

引导 4 步：① 点 BRAF V600E → 针+3D 对焦；② 切一条非 MANE 异构体看后果变；③ 点饱和图格出现候选；④ 打开对照/导出。可跳过，localStorage `landfall.onboarded`。演示模式自动播放 V600E（规格 4.10）。

空：三入口 + omnibox 例句。错：解析失败给原因与修正，不静默选转录本。加载：骨架，不转圈挡住舞台。

保留 Ctrl/⌘K、Ctrl+B/J、Ctrl+\\、Alt+D/L、数字 1–5。命令面板加：固定当前、切异构体、口袋源、演示播放。

中英文继续 `i18n.ts`。URL 必须加 `q`、`iso`、`ev`、`drawer`、`pins`（C1-3 缺口）。页脚固定研究/教学、非临床。

---

## F. 线框

空舞台（首次）：

```
[ Landfall ]     [ 输入一条突变…                    ]  ⌘K  中/EN  亮
                 这条突变会同时落到异构体 · 蛋白 · 结构 · 口袋
                 ( ) BRAF V600E   ( ) EGFR T790M   ( ) ABL1 T315I
                              [ 暗色 3D 空舞台 / 网格 ]
证据栏：选中后并排多源，不做危害度总分。
```

调查中（V600E）：

```
BRAF p.Val600Glu     chr7:140753336 A>T | ENST…c.1799T>A | P15056 p.600 | 1UWH/AF
[异构体清单]     ════ 外显子轨道 ════●════
                 ──域──│──激酶域──│──    ● 蛋白尺
                 ┌ Mol* 焦点 V600，8Å，口袋可切换 ─┐  ┌ ClinVar/gnomAD/AM ┐
                 │                                 │  │ 饱和图窗口        │
                 └ 化合物底托：配对 vs 预测分色 ───┘  └ L1/L2 不与 AM 加总┘
```

```mermaid
flowchart LR
  Q[omnibox / 三入口] --> Pin[固定突变]
  Pin --> Iso[异构体]
  Iso --> Track[轨道]
  Iso --> Strip[蛋白条]
  Iso --> Mol[Mol* 舞台]
  Iso --> Ev[证据]
  Strip -->|点残基| Mol
  Mol -->|点残基| Strip
  Sat[饱和图] -->|格| Cand[候选]
  Chem[化合物] -->|有 PDB| Mol
```

1366×768：左轨与底抽屉默认收；五视图仍在（轨道/蛋白变矮，化学底托 120px）。1920：全开。

---

## G. 技术落地

保持 React+TS+Vite+Zustand+CSS 变量。不引入 Tailwind/Bootstrap。

| 手段 | 用途 | 许可/体积 | 决定 |
|---|---|---|---|
| CSS + 现有 `--ease` | 90% HUD | 0 | 默认 |
| View Transitions API | 页深潜 | 平台，无包。[MDN](https://developer.mozilla.org/en-US/docs/Web/API/View_Transitions_API) | 可选；reduced-motion 关闭 |
| Motion（原 Framer Motion） | 共享布局（HUD 停靠） | MIT，[motion.dev](https://motion.dev/) / [LICENSE.md](https://raw.githubusercontent.com/motiondivision/motion/main/LICENSE.md) | 仅当 CSS 做不好停靠 morph；tree-shake 只引 `motion` |
| GSAP | 时间轴 | 现免费但 Webflow 标准许可，非 OSI，可改条款。[标准许可](https://gsap.com/community/standard-license/) | **不用**（课程开源 + 体积） |

Mol*：继续 PDBe 插件（[pdbe-molstar](https://github.com/PDBeurope/pdbe-molstar) 走 jsDelivr；上游 [Mol* MIT](https://raw.githubusercontent.com/molstar/molstar/master/LICENSE)）。AlphaFold DB 现预载 IBM Plex 且用 `pdbe-molstar@3.11.0` 样式，可后续升插件，非本简报范围。禁止再嵌一套 3D。相机只走插件 `visual.select`。快照导出沿用现会话逻辑。

表/热图：饱和图虚拟化（规格 10 万点）；化学表以后再 TanStack，本阶段保 `chem-row-*`。

无付费字体、无付费图标。ProteinPaint LICENSE 为**学术使用**条款（[LICENSE](https://raw.githubusercontent.com/stjude/proteinpaint/master/LICENSE)）——只借交互，不借代码。

---

## H. 迁移计划

不改数据契约。截图统一 `docs/ui-checkpoints/`，文件名 `rN-场景-theme.png`。

| 里程碑 | 交付 | 截图 | 测试 |
|---|---|---|---|
| R0 剧场骨架 | token、字体、空舞台、可停靠 HUD、侧栏/抽屉、空/骨架/错 | `r0-empty-dark/light`、`r0-1366` | `App.test` 四视图+coord-lock 仍绿；改断言「结构页卸载轨道」 |
| R1 首次体验 | 三落点、引导、URL `q/iso/ev` | `r1-v600e`、`r1-t790m`、`r1-t315i` | 新测：三 query 可 pin；URL round-trip 含 q |
| R2 联动不卸视图 | 深潜不卸载五视图；口袋四态；L3 分色 | `r2-isoform`、`r2-ligand`、`r2-pockets` | `linkage.test.tsx` **每行仍在**；testid 不改名 |
| R3 动效 | 飞入、针滑动、条缓动、reduced-motion | `r3-motion-on/off` | 异构体切换测加时间预算注释；e2e 以后补 300ms |
| R4 打磨 | 对照、导出、打印、axe、两分辨率 | `r4-compare`、`r4-1920`、`r4-1366` | 导出四按钮；中英；主题 |

测试改写原则：选择器绑定 `data-testid` 与角色名，不绑「pane 边框」。`opens the scrolling structure entry` 改为「结构深潜后 `structure-page` 或等价区仍能读到配体，且 `view-track` 仍在文档」。联动表 8 行一条不删。fixture `TEST V2E` 继续用。Playwright 未进 package.json，R4 前不要为动效加 E2E 依赖爆炸。

---

## I. 验收清单

- [ ] 打开即剧场，不是卡片墙；有侧栏、底抽屉、HUD 可停靠
- [ ] 同屏 ≥5 类视图；点任一处至少一处响应
- [ ] §5 联动表 8 行自动化全绿；testid 覆盖仍在
- [ ] 深潜不卸载五视图
- [ ] 首次三入口：V600E / T790M / T315I 均 resolved
- [ ] 命令面板 + 快捷键 + URL 含突变/异构体
- [ ] 亮/暗、中/EN、空/加载/错、引导、演示
- [ ] 实验 vs 预测视觉可分；无危害度总分
- [ ] 动效有目的、≤300ms、可关；尊重 prefers-reduced-motion
- [ ] 1366×768 与 1920×1080；Lighthouse/axe 无严重项
- [ ] 首屏 demo ≤3s；异构体 ≤300ms
- [ ] 页脚非临床；数据版本可见；字体 OFL 自托管并署名
- [ ] 截图入 `docs/ui-checkpoints/`；M2/M4 用户测试仍写 `docs/usability.md`
- [ ] 未复制任何参考站布局/配色/图标/文案

---

## 附录：实测来源（借鉴思路，不复制）

### 设计 skill / 指南

| URL | 状态 | 可借 |
|---|---|---|
| https://github.com/anthropics/skills | 200 | Agent Skills；文档技能 Apache 2.0 |
| https://github.com/anthropics/skills/blob/main/skills/frontend-design/SKILL.md | 200 | 题材驱动、避免模板五宗罪、动效克制 |
| https://raw.githubusercontent.com/anthropics/skills/main/skills/frontend-design/SKILL.md | 200 | 全文 |
| https://github.com/gztchan/awesome-design | 200 | 字体/色/奖项索引；列有 Awwwards |
| https://carbondesignsystem.com/ | 200 | 密度与层（IBM Carbon）；不抄组件 |
| https://developer.mozilla.org/en-US/docs/Web/CSS/@media/prefers-reduced-motion | 200 | 减动 |
| https://developer.mozilla.org/en-US/docs/Web/API/View_Transitions_API | 200 | 同文档过渡 |

### 同类产品

| URL | 状态 | 可借 |
|---|---|---|
| https://github.com/stjude/proteinpaint | 200 | 队列基因型×表型可视化框架；站点 403 |
| https://raw.githubusercontent.com/stjude/proteinpaint/master/LICENSE | 200 | **学术使用**，禁搬代码 |
| https://docs.cbioportal.org/user-guide/by-page/#mutations-tab | 200 | Mutations / Mutation Details / OncoPrint 分栏语法 |
| https://github.com/cBioPortal/cbioportal | 200 | Apache 2.0（2026-10 前 AGPL）；站点 403 |
| https://github.com/cBioPortal/mutation-mapper | 200 | 棒棒糖+3Dmol 独立包；**不要**再引入 3Dmol |
| https://molstar.org/ | 200 | WebGL 插件、snapshot URL、叠合 |
| https://github.com/molstar/molstar | 200 MIT | 嵌入、程序化选残基 |
| https://github.com/PDBeurope/pdbe-molstar | 200 | 与现 CDN 一致；AF/PDBe 同插件 |
| https://alphafold.ebi.ac.uk/ | 200 | 3D+条目滚动；IBM Plex；pLDDT |
| https://alphafold.ebi.ac.uk/entry/P15056 | 200 | BRAF 条目路由 |
| https://gnomad.broadinstitute.org/ | 200 | 全页 SPA；搜索先于图 |
| https://github.com/broadinstitute/gnomad-browser | 200 MIT | 约束/频率浏览器 |
| https://github.com/Ensembl/ensembl-vep | 200 | 后果预测（官方 HTML 308 未跟） |
| https://www.genomenexus.org/ | 200 | 变异注释一站；URL 带 HGVS（README 示例） |
| https://github.com/genome-nexus/genome-nexus | 200 | 注释 API 形态 |
| https://genome.ucsc.edu/ | 200 | 多轨缩放（交互语法） |

### 非生信叙事

| URL | 状态 | 可借 |
|---|---|---|
| https://linear.app/ | 200 | 命令面板、暗默认、极薄顶栏 |
| https://linear.app/method | 200 | 产品方法页节奏 |
| https://stripe.com/ | 200 | 暗 3D 英雄 + 稀疏 UI |
| https://stripe.com/payments | 200 | 产品页滚动与舞台感 |
| https://github.com/observablehq/framework | 200 | 数据叙事、预计算快照；observablehq.com 429 |

未通：proteinpaint.stjude.org 403；cbioportal.org 与 mutation_mapper 403；awwwards.com 403；observablehq.com / plot 429；ensembl.org VEP 文档 308；viewer.molstar.org 连接失败；jfly 色盲页 500。Awwwards 仅能从 awesome-design 条目确认存在，**不引用具体获奖站**。

### 字体与动画许可

IBM Plex / Source Serif / Fraunces / JetBrains Mono / Source Han / Inter：均 SIL OFL 1.1（raw LICENSE 200）。Motion MIT。GSAP 标准许可允许商用但非 OSI、条款可改，不用。

---

## 风险（实施时先处理）

1. **密度 vs C1**：1366 上五视图+舞台，HUD 必须可收成轨。
2. **测试耦合页切换**：深潜不得卸 DOM，否则 linkage 大面积改写。
3. **Mol* 与 HUD**：禁止变换 canvas 父级；飞入走插件 API。
4. **URL 缺口**：不补 `q/iso` 则 C1-3 失败。
5. **T790M 芯片**：数据有、UI 无，R1 必加。
6. **许可**：Plex 保留名；ProteinPaint 学术条款；ChEMBL 派生仍 CC BY-SA。
