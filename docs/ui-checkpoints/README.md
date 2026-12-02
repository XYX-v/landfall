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
