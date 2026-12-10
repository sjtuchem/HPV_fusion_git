# RNAseq/2.Analysis — 纯 RNA-seq 融合汇总与网页报告

汇总 `RNAseq/1.HPV-RNAseq` 所有样本的 50 bp 方向合并断点（按原始片段去重），生成纯 RNA-seq TSV 与交互式 `index.html`（完全独立，不依赖 `Target/`）。

## 运行方式
```bash
RNA_RESULT_DIR=/path/to/1.HPV-RNAseq/result \
OUT_DIR=/path/to/2.Analysis \
bash RNAseq/2.Analysis/00_run_analysis.sh
```

## 主要输出
- `index.html`：交互式 RNA-seq 报告
- `RNAseq.MAIN.tsv`：通过 MAIN 门槛（独立片段 ≥ 3 且不同序列 ≥ 2）的断点
- `RNAseq.breakpoints_50bp.tsv` / `RNAseq.50bp.tsv`：全量 50 bp 断点（可直接交给根目录 `Compare/` 与 `Target` 做可选跨平台比对）
