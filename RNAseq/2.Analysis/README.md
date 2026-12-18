# RNAseq/2.Analysis — 纯 RNA-seq 融合汇总与网页报告

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| RNAseq/2.Analysis · 汇总与报告 | 无 | 逐步串行 |

当前入口未提供样本并发或每样本线程参数。设置 `PARALLEL_JOBS` 不会改变本阶段的执行方式。

汇总 `RNAseq/1.HPV-RNAseq` 所有样本的 50 bp 方向合并断点（按原始片段去重），生成纯 RNA-seq TSV 与交互式 `index.html`（完全独立，不依赖 `Target/`）。

## 运行方式
```bash
RNA_RESULT_DIR=/path/to/1.HPV-RNAseq/result \
OUT_DIR=/path/to/2.Analysis \
bash RNAseq/2.Analysis/00_run_analysis.sh
```

## 查看任务进度

第 1 步每汇总一个样本会打印 `样本名 数字`，数字是断点条数。用对应比对结果目录里的样本结果表统计总数，再从分析日志数完成的样本。例如从项目根目录运行（自定义路径时对应替换）：

```bash
log=$(ls -t RNAseq/result/2.Analysis/run_rnaseq_analysis_*.log | head -n 1)
total=$(find RNAseq/result/1.HPV-RNAseq -mindepth 3 -maxdepth 3 -type f \
  -path '*/final/*.fusion_events.breakpoint_merged.tsv' | wc -l)
awk -v n="$total" '/^\[STEP 1\/2\]/{active=1}
     /^\[STEP 2\/2\]/{active=0}
     active && NF==2 && $2~/^[0-9]+$/{done++}
     END{printf "断点已汇总 %d / %d，剩 %d\n",done,n,n-done}' "$log"
tail -n 8 "$log"
```

所有样本汇总后还会执行第 2 步渲染。`HTML Report` 路径出现时报告已生成。

## 主要输出
- `index.html`：交互式 RNA-seq 报告
- `RNAseq.MAIN.tsv`：通过 MAIN 门槛（独立片段 ≥ 3 且不同序列 ≥ 2）的断点
- `RNAseq.breakpoints_50bp.tsv` / `RNAseq.50bp.tsv`：全量 50 bp 断点（可直接交给根目录 `Compare/` 与 `Target` 做可选跨平台比对）
