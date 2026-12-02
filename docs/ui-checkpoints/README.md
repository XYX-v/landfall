# UI checkpoints (M0–M2)

Screenshots from Chrome (Cursor browser MCP) against `vite preview` at `http://127.0.0.1:4173/` on 2026-12-03. Dark/light × 1366×768 and 1920×1080.

## M0 — design skeleton

Token sheet (dark default, copper accent, colorblind pathogenicity palette), IBM Plex self-hosted under `web/public/fonts/` (OFL 1.1, see `NOTICE.md` there), motion tokens + Settings 「减少动效」, geometric skeleton on demo load.

| File | Scene |
|---|---|
| `m0/m0-empty-dark-1920.png` | Empty theater, dark, 1920×1080 |
| `m0/m0-empty-light-1920.png` | Empty theater, light, 1920×1080 |
| `m0/m0-empty-dark-1366.png` | Empty theater, dark, 1366×768 |
| `m0/m0-empty-light-1366.png` | Empty theater, light, 1366×768 |

Older files `m0-empty-workspace-*.png` in this folder predate the theater and are not this drop.

## M1 — theater layout

3D stage fills the center; coords / track / protein ruler / chem tray / evidence / outline / drawer stay mounted. Structure / chemistry / models are CSS zoom depths (investigation testids remain in the DOM).

| File | Scene |
|---|---|
| `m1/m1-theater-dark-1920.png` | BRAF V600E theater, dark, 1920×1080 |
| `m1/m1-theater-light-1920.png` | same, light |
| `m1/m1-theater-dark-1366.png` | same, dark, 1366×768 |
| `m1/m1-theater-light-1366.png` | same, light |

## M2 — linkage and first run

Classic landings BRAF V600E / EGFR T790M / ABL1 T315I; URL `q/iso/ev/drawer/pins`; 4-step onboarding (`landfall.onboarded`); command palette pin / isoform / pocket / demo. Needle + coord crossfade + Mol* `select({focus})`.

| File | Scene |
|---|---|
| `m2/m2-v600e-dark-1920.png` | V600E locked coords + Mol* + isoforms, dark 1920 |
| `m2/m2-v600e-light-1920.png` | same, light |
| `m2/m2-v600e-dark-1366.png` | same, dark 1366 |
| `m2/m2-v600e-light-1366.png` | same, light |

Performance numbers: `perf-m2.md`.

## M2b — 视觉修整

针对 M2 截图：字号偏小、证据栏中文竖排、异构体截断、空舞台叠压、3D 纯灰。功能与 `data-testid` 未删。`npm test` 23/23，`npm run build` 通过。截图：Chrome（Cursor browser MCP）× `vite preview` `http://127.0.0.1:4173/`。

| File | Scene |
|---|---|
| `m2b/m2b-empty-dark-1920.png` | 空舞台，暗，1920×1080 |
| `m2b/m2b-empty-light-1920.png` | 同上，亮 |
| `m2b/m2b-empty-dark-1366.png` | 空舞台，暗，1366×768 |
| `m2b/m2b-empty-light-1366.png` | 同上，亮 |
| `m2b/m2b-v600e-dark-1920.png` | V600E + AF pLDDT，暗 1920 |
| `m2b/m2b-v600e-light-1920.png` | 同上，亮 |
| `m2b/m2b-v600e-dark-1366.png` | 同上，暗 1366 |
| `m2b/m2b-v600e-light-1366.png` | 同上，亮 |

### 改了什么（对照 M2）

1. **排版层级**：正文 14px；突变身份 IBM Plex Condensed `clamp(1.35–2.05rem)` + 等宽 HGVS 副行；坐标值等宽加权重。
2. **证据栏竖排 bug**：`.metrics` 改为标签在上、值在下；`dt` nowrap，`dd` 正常折行。截图里「临床意义」已横排。
3. **异构体**：紧凑两行（状态点 / ENST / MANE 徽章 / 一句话后果），长文本 `title` 悬停；`aria-label` 仍是完整 transcript id。
4. **空舞台**：文案在上、三颗落点在下，不再叠压；残基点阵 + 聚焦光晕 + 缓网格；落点微呼吸（减动关闭）。空态 HUD 收矮。
5. **3D**：默认 AF；`alphafoldView` pLDDT（蓝–青–黄–橙，非红绿）；突变残基铜 + ball-and-stick + `V600E` 标签；口袋残基着色；实验 CIF 走非选中浅灰 + 图例「实验配体」。相机 `visual.focus` ±14 残基，`durationMs: 280`，减动则不飞。
6. **蛋白条 / 轨道 / 表**：线宽与刻度统一；表行悬停 / 选中内描边。
7. **动效**：身份落位、针滑、坐标淡入、条宽、落点呼吸；尊重 `prefers-reduced-motion` 与设置开关。
8. **新手**：关键控件 tooltip；引导加点条；加载骨架跟轨道/蛋白几何；演示失败有文案。

### 仍存在的问题（诚实）

- **Mol* 限制（pdbe-molstar 3.3.2）**：没有独立的「pLDDT 叠加层」API。pLDDT 来自 `alphafoldView` 预设；`visual.select({ keepColors: true })` 尽力保留，不能保证所有版本都不覆盖。实验结构没有 pLDDT，配体靠 CIF 里的 HET 默认绘制，没有单独的口袋网格/表面。`durationMs` 若被插件忽略，缓动就是 Mol* 默认插值。
- **相机**：单残基 `focus` 会贴太近，所以改成 ±14 窗口；仍可能因 CIF 坐标轴不同而偶发偏斜。
- **1366**：五视图仍满，轨道/化合物会压舞台；不再叠字，但密度高。
- **证据 Tab**：`AlphaMissense` 等长名在 300px 栏里仍横向滚动，不缩短（测试绑的是完整 tab 名）。
- **WebGL 截图**：自动化视口改尺寸后若未 `handleResize`，画布曾画出视口；已加 ResizeObserver，仍依赖插件实现。

## W1 — 网站化（铜针刻度站）

用户决定 UI 不再按停靠/打开即工作区规格走。按 `docs/ui-website-brief.md` 做成杂志式科学产品站：顶栏站点导航、默认 `page=home`、探索页固定 CSS 网格。无新 npm 依赖。`npm test` 与 `npm run build` 见本批末。截图：Chrome（Cursor browser MCP）× `vite preview` `http://127.0.0.1:4173/`。Headless Edge 无 WebGL，3D 帧以 Chrome 为准。

| File | Scene |
|---|---|
| `w1/w1-home-dark-1920.png` | 首页价值主张 + 全幅暗色 BRAF AF，暗 1920 |
| `w1/w1-home-dark-1366.png` | 同上，暗 1366 |
| `w1/w1-home-light-1920.png` | 同上，亮 1920（主视觉仍暗底） |
| `w1/w1-home-light-1366.png` | 同上，亮 1366 |
| `w1/w1-home-metrics-light-1920.png` | 首页成果数字：有则读 `demo-data/index.json`，无则「未写入」+ results 路径 |
| `w1/w1-explore-empty-dark-1920.png` | 探索空态，暗 1920 |
| `w1/w1-explore-empty-dark-1366.png` | 同上，暗 1366 |
| `w1/w1-explore-empty-light-1920.png` | 同上，亮 1920 |
| `w1/w1-explore-empty-light-1366.png` | 同上，亮 1366 |
| `w1/w1-v600e-dark-1920.png` | BRAF V600E 锁定坐标，暗 1920（Mol* 有时尚未出第一帧） |
| `w1/w1-v600e-dark-1366.png` | 同上，暗 1366（含 3D） |
| `w1/w1-v600e-light-1920.png` | 同上，亮 1920（含 3D） |
| `w1/w1-v600e-light-1366.png` | 同上，亮 1366 |
| `w1/w1-t790m-dark-1920.png` | EGFR T790M，暗 1920 |
| `w1/w1-t790m-dark-1366.png` | 同上，暗 1366 |
| `w1/w1-t790m-light-1920.png` | 同上，亮 1920 |
| `w1/w1-t315i-dark-1920.png` | ABL1 T315I，暗 1920 |
| `w1/w1-t315i-light-1366.png` | 同上，亮 1366 |
| `w1/w1-guide-dark-1920.png` | 引导 4 步 + 词汇表，暗 1920 |
| `w1/w1-guide-dark-1366.png` | 同上，暗 1366 |
| `w1/w1-guide-light-1920.png` | 同上，亮 1920 |

性能：`perf-w1.md`。

### 做了什么（对照 M2b 工作台）

1. **站点骨架**：顶栏 Landfall | 开始探索 | 模型与评估 | 研究过程 | 数据与关于；右侧 怎么用 · ⌘K · 中/EN · 主题。默认 `page=home`。models/process/about 为标题 + 一句 +「W2 将填充」，无编造数字。
2. **URL**：还原 `page/q/iso/ev/pins/pocket/guide/lang/theme`；去掉 layout 像素与 SplitHandle。
3. **首页**：大标题价值主张、全幅暗色 3D（BRAF AF V600 铜针一次编排，减动则静帧）、三步上手、三例（先切主视觉再进探索）、成果数字只读已有 demo JSON、信任条。
4. **探索页**：固定网格，无拖拽停靠。人话摘要 + 四步条 + omnibox + 大 3D + 轨道/蛋白尺/证据/化合物 + 口袋四态。异构体为步骤②芯片（MANE 标）。对照/导出走 sheet。右上「怎么用」。每块「这里看什么」。五视图 testid 未改名，联动表保留。
5. **动效**：`cubic-bezier(0.22,1,0.36,1)`；Mol 宿主不加 transform。

### 仍存在的问题（诚实）

- **1366 探索**：异构体芯片横向溢出；五视图一屏可用但不宽松。
- **Mol* 出画**：部分 1920 暗色探索帧在坐标已锁定时画布仍黑/棋盘；首页 3D 正常。WebGL 第一帧未计时。
- **异构体切换**：rAF 轮询到轨道文案更新 **320.5 ms**，略超 300 ms HUD 预算（方法含等待，见 `perf-w1.md`）。
- **成果数字**：`index.json` 有的（VEP 100%、SIFTS 99.60%、gold 21/22、RMSD 3.920、口袋 8 sites 26.02%）已显示；L1/L2/L3 产品 JSON 与 `gene_panel_250.json` 不在 demo-data，标「未写入」。`l3_gate` 在 index 里，W1 未当成 L3 分数展示。
- **缺帧**：T315I 无 1920 亮色、无 1366 暗色；T790M 无 1366 亮色。
- **models/process/about** 仍是占位。
- 示例条在首页下半仍偏按钮组，未完全摆脱控件感。

## S1 全新网站

全新工程 `landfall/site/`（Vite + React 18 + TS + HashRouter）。**未改 `web/`、`results/`、`pipeline/`、`web/public/demo-data/`。** 旧工作台由别的子代理维护，本站不继承其布局。Playwright Chromium × `vite preview` `http://127.0.0.1:4174/`。暗/亮 × 1366×768 与 1920×1080。

| File | Scene |
|---|---|
| `s1/s1-home-{dark,light}-{1920,1366}.png` | 杂志首页首屏 |
| `s1/s1-home-screen-{mast,hero,steps,metrics,trust}-dark-1920.png` | 首页五屏 |
| `s1/s1-explore-{dark,light}-{1920,1366}.png` | 选突变（标本尺，非卡片墙） |
| `s1/s1-{v600e,t790m,t315i}-{dark,light}-{1920,1366}.png` | 三条报告入口帧 |
| `s1/s1-{v600e,t790m,t315i}-{identity,isoform,structure,pocket,chem,evidence,models}-dark-1920.png` | 三条报告各章 |

性能：`perf-s1.md`。

### 做了什么

1. **独立站点**：HashRouter 路由 `/` `/explore` `/m/:gene/:variant` `/models` `/process` `/about` 404。`base` 可由 `LANDFALL_BASE` 配置；`site/dist` 可静态托管。demo-data 构建时从 `web/public/demo-data` 复制，源文件只读。字体复制到 `site/public/fonts`（NOTICE + OFL）。
2. **首页**：排版为先的杂志叙事（Land**f**all 铜针字母）→ Mol* 主视觉 → 三步 → 只读数字（缺则「未写入」）→ 信任与大按钮。
3. **选突变**：全宽 omnibox（HGVS / rsID / 基因+氨基酸；歧义列候选）。三枚标本挂在铜尺上，不是卡片墙。基因面板为等宽索引（250 文件未写入）。
4. **报告**：sticky 3D + 七章滚动叙事；蛋白尺/异构体与 3D、证据、摘要、轨道联动；口袋四源；对照/导出弹层。
5. **全站**：顶栏、⌘K、中/EN、主题、减少动效、引导、页脚非临床。动效 CSS/WAAPI only（未引入 Motion/GSAP）。
6. **测试**：vitest 14/14；`npm run build` 通过。

### 设计决策

- 抛弃工作台与同屏五视图规格字面。每页一件事。
- 强调色只用铜针 `#c9a46a` / 突变针 `#e36d4a`。浅色冷灰，不用奶油底。
- 标本尺 + 杂志大字，避免 SaaS 卡片墙 / Inter / 紫渐变。
- 动画库：CSS 体积 0；GSAP 非 OSI 不用。

### 遗留问题（诚实）

- **Mol* 首帧**：部分报告入口截图 3D 仍黑，章节帧才出画。CDN `pdbe-molstar@3.3.2` + CIF，自动化 600ms 不够稳。
- **顶栏密度**：1366 上「减少动效」+ CTA 与导航争宽；手机导航收入。
- **异构体列表**：BRAF 转录本很多，蛋白尺被推到章下半。
- **models/process/about** 仅骨架，W2 填充，无假数字。
- **250 面板**：`gene_panel_250.json` 不在 demo-data，标未写入；演示 18 基因索引可用。
- **rsID**：demo queries 的 `parsed.rsid` 均为 null，omnibox 支持语法但切片里匹配不到 rs113488022。
- **Hash 换页滚动**：已加 ScrollToTop；章节 `scroll-margin-top` 避免标题钻进顶栏。
