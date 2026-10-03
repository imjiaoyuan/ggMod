# locus 后续计划（mod-link 之后）

背景：`b0dfc6e` 已把 fan 底边和扇线以下的三个面板（raw prob / smooth / coverage）统一到
`mod_frame_x()` 的 mod space；reads/genes 仍是基因组坐标。下面三项是图里对不上/不够读的部分，
按建议顺序排列，第 1、2 项互相独立，第 3 项必须最后跑。

## 1. reads 面板密度：`max_reads` 自动封顶

现状
- `R/pl-locus.R:584` `max_reads = NULL` → 不封顶；GAPDH 探针区 16429 条读全部画。
- `R/pl-locus.R:1453-1466` 只在显式给值时用 `sample.int()` **随机**抽样并打印
  `reads panel: %d of %d reads drawn at random (max_reads)`。
- 行距随读数压缩，标记尺寸自动降到 0.5 mm 下限 → 每行 ~0.01 mm，整块糊成色斑（右侧参考图能
  看出行 + 只画 C 位点 + 去重，我们三者都不同）。

方案
- `max_reads = NULL` 时按面板高度定上限：`max_rows <- max(80L, as.integer(reads_pt / 1.2))`
  （`reads_pt` 由 `reads_h` 换算，参考 gutter 的 `panel_pt` 做法），超限则**等距抽样**
  `round(seq(1, n, length.out = max_rows))` —— 确定性，README 图可复现；现在把
  `md5`/随机种子问题省掉。
- 决定点 A：显式 `max_reads=` 是否也改成等距（推荐统一，改成
  `reads panel: N of M reads drawn (evenly spaced)`）。
- 决定点 B：只做行数封顶（小改），还是连标记策略一起：行距 < ~1.2 pt 时降低 mark alpha /
  停画 canonical 空心标记。后者才是参考图那种可读性，但改动面更大。
- 同步：`R/cli.R` 的 `--max-reads` 帮助、`inst/webui/global.R` + `server.R`（locus inspector
  是否有 max_reads 控件要先确认）、`tests/run_test.R`、`docs/cli-reference.md`、`AGENTS.md`。

验证：`plot_locus("test/human/dna_bam/NA12878.EMSEQ.GAPDH.bam", region="chr12:6517169-6555718")`
前后对比；`testthat::test_local(filter = "pl-locus")`。

## 2. 底部 CpG index 轴

现状
- fan 以下三个面板已是 CpG space，但唯一的刻度尺在顶部且是基因组的 → 会被读成基因组位置。
-  在底部标 CpG index（0..n_cpg），与顶部基因组尺并置。

方案
- 复用 `build_chr_axis_panel()`（`R/pl-bigwig.R:62`）那套 patchwork strip：新增
  `build_mod_axis_panel(max_rank, ...)`，x 尺度 0..`max_rank`，`pretty()` 整数刻度，标签
  `CpG index`。
- 只在 `aggregate_modspace`（`show_mod_link` 且有 mod-space map）时挂到底部：
  `patchwork::wrap_plots(p, p_cpg, ncol = 1, heights = ...)`，同时更新 `plot_h` 与
  `attr(p, "height")`，strip 的左 margin 与主图帧对齐（参照 `R/pl-locus.R:2662-2680` 顶部
  strip 的做法 —— 历史上 karyotype 对齐花了几个 commit，这里是主要风险点）。
- 决定点 A：刻度用**绝对** CpG 序数（0..1922，甲基artist 做法）还是区域内相对百分比。
- 决定点 B：是否顺手给聚合块加个"此块为 CpG space"的提示（或在顶部尺旁标注基因组）。
- 同步：`man/plot_locus.Rd`（roxygen）、`AGENTS.md` 的 locus 规则段、必要时 `docs/`。

验证：GAPDH 区 + 小鼠 chr16 Sst 区各渲染一次，确认 rank R 的曲线点落在刻度 R 处。

## 3. 重跑 README 图

- `Rscript docs/regenerate_assets.R`（需要 magick/gs/ragg，本机都有；单图失败是隔离的，
  只在日志里 warning）。基线已在跑（后台 `nohup`，当前已渲染 11 张）。
- 顺序：1、2 定稿后再跑一次，然后 `docs/assets/*.webp` + `output/example_outputs.txt` 一起
  提交（README 里的图和控制台片段引用它们）。
- 检查清单：`locus-*` 系列每张都生成成功；fan 的收束点落在曲线塌陷处；新 CpG 轴与曲线对齐；
  reads 面板不再糊（若做了第 1 项）。

## 顺序

1 → 2 → 3（1 是低风险快改，2 有对齐调试，3 必须最后）。若想先看图效果，可 2 → 1 → 3。
