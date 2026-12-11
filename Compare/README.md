# Compare — Target vs RNA-seq 独立跨平台比对工具

完全独立的跨平台比对工具，**不调用、不导入 `Target/` 或 `RNAseq/` 中的任何代码**，只读取两边各自 `Analysis` 产出的 TSV 文件做坐标/序列核对配对，生成交互式对比报告 `index.html` 与分来源对比表。

## 运行方式

### 方式一：按默认路径直接运行（自动读取 `Target/result/3.Analysis` 与 `RNAseq/result/2.Analysis`）
```bash
bash Compare/00_run_compare.sh
```
默认输出到 `Compare/result/index.html`。

### 方式二：通过环境变量指定其他结果目录
```bash
TARGET_ANALYSIS_DIR=/path/to/Target_3_Analysis \
RNA_ANALYSIS_DIR=/path/to/RNAseq_2_Analysis \
OUT_DIR=/path/to/compare_report \
bash Compare/00_run_compare.sh
```

### 方式三：直接传入单个 TSV 文件
```bash
TARGET_V5_TSV=/path/to/Target.v5.breakpoints_50bp.tsv \
PRIMER_226_TSV=/path/to/HPV16_226.all.events.tsv \
PRIMER_SUMMARY_TSV=/path/to/HPV16_226.sample_summary.tsv \
RNA_TSV=/path/to/RNAseq.breakpoints_50bp.tsv \
OUT_DIR=/path/to/compare_report \
bash Compare/00_run_compare.sh
```

## 查看任务进度

这一步按事件集合做跨平台比较，日志没有样本剩余数。启动后可用 `pgrep -af 'compare_and_render[.]py'` 查当前进程。从项目根目录运行 `tail -F "$(ls -t Compare/result/run_compare_*.log | head -n 1)"` 追踪最新日志（使用自定义 `OUT_DIR` 时替换路径）。`All done.` 和 `HTML Report` 出现时已完成。

## 主要输出
- `index.html`：交互式比对网页（含 `226 专项片段` 与 `226 专项校正 UMI`）
- `Comparison.MAIN.tsv`：常规 v5 + 226 专项合并后 vs RNA-seq 主结果
- `Comparison.v5_vs_RNA.MAIN.tsv` / `Comparison.226_vs_RNA.MAIN.tsv`：拆分对比表
- `Comparison.50bp.tsv`：未做 MAIN 过滤的 50 bp 全量比对表
- `comparison_summary.json`：三组独立验证率与统计计数

## 自测
```bash
python3 Compare/99_self_test.py
```
