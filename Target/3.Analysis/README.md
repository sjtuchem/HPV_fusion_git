# Target/3.Analysis — 纯靶向融合汇总与网页报告

汇总 `Target/2.HPV-target` 的常规 v5 断点与 HPV16:226 专项候选，生成纯靶向 TSV 与交互式 `index.html`（完全独立，不依赖 RNA-seq）。

## 运行方式
```bash
TARGET_RESULT_DIR=/path/to/2.HPV-target/fusion \
OUT_DIR=/path/to/3.Analysis \
bash Target/3.Analysis/00_run_analysis.sh
```

## 主要输出
- `index.html`：交互式纯靶向报告（含 v5 reads / 独立片段 / 校正 UMI 及 226 专项片段 / 226 专项校正 UMI）
- `Target.MAIN.tsv`：通过 MAIN 门槛（独立片段 ≥ 3、校正 UMI ≥ 2）的合并靶向断点
- `Target.merged.breakpoints.tsv` / `Target.50bp.tsv`：全量 50 bp 合并靶向断点
- `Target.v5.breakpoints_50bp.tsv`、`HPV16_226.all.events.tsv`、`HPV16_226.sample_summary.tsv`：可直接交给根目录 `Compare/` 做可选的跨平台比对
