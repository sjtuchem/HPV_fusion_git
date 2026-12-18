# Compare 融合断点比对

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Compare · 跨平台比较 | 无 | 逐步串行 |

当前入口未提供样本并发或每样本线程参数。设置 `PARALLEL_JOBS` 不会改变本阶段的执行方式。

Compare 读取两种方法的结果 TSV 和完整样本清单，先按样本配对，再在每对样本内比对断点。

## 运行方式

### Target Purify UMI 与 RNA-seq

默认读取 `Target/result/4.Purify_UMI/` 的全量 UMI 审计表 `Target.MAIN.umi_contamination.tsv` 和 `RNAseq/result/2.Analysis/RNAseq.breakpoints_50bp.tsv`。若目录里只有 `Target.MAIN.purified.tsv`，则读取这份已筛选表。

```bash
bash Compare/00_run_compare.sh
```

可用 `TARGET_PURIFY_DIR` 和 `RNA_ANALYSIS_DIR` 指定结果目录，或用 `TARGET_PURIFIED_TSV` 和 `RNA_TSV` 直接指定文件。网页导出的 `Target.MAIN.purified_le<pct>pct.tsv` 也可以作为 Purify 输入。该导出的事件范围由导出时的阈值决定。

### 两套 Target Purify UMI 结果

```bash
TARGET_PURIFY_DIR=/path/to/purify_a \
METHOD2_PURIFY_DIR=/path/to/purify_b \
METHOD1_LABEL="Target Cell" METHOD2_LABEL="Target Tissue" \
OUT_DIR=Compare/result/purify_a_vs_b \
bash Compare/00_run_compare.sh
```

TARGET_PURIFY_DIR=/data2/huangqh/HPV_fusion_cell/Target/result/4.Purify_UMI \
METHOD2_PURIFY_DIR=/data2/huangqh/HPV_fusion_from_git/Target/result/4.Purify_UMI \
METHOD1_LABEL="Target Cell" METHOD2_LABEL="Target Tissue" \
OUT_DIR=Compare/result/purify_cell_vs_tissue_261218 \
bash Compare/00_run_compare.sh

cd /data2/huangqh/HPV_fusion_cell

TARGET_PURIFY_DIR=/data2/huangqh/HPV_fusion_cell/Target/result/4.Purify_UMI \
RNA_ANALYSIS_DIR=/data2/huangqh/HPV_fusion_from_git/RNAseq/result/2.Analysis \
RNA_RESULT_DIR=/data2/huangqh/HPV_fusion_from_git/RNAseq/result/1.HPV-RNAseq \
METHOD1_LABEL="Target cell" \
METHOD2_LABEL="RNAseq" \
OUT_DIR=Compare/result/purify_cell_vs_RNAseq_261218 \
bash Compare/00_run_compare.sh


cd /data2/huangqh/HPV_fusion_cell

TARGET_PURIFY_DIR=/data2/huangqh/HPV_fusion_from_git/Target/result/4.Purify_UMI \
RNA_ANALYSIS_DIR=/data2/huangqh/HPV_fusion_from_git/RNAseq/result/2.Analysis \
RNA_RESULT_DIR=/data2/huangqh/HPV_fusion_from_git/RNAseq/result/1.HPV-RNAseq \
METHOD1_LABEL="Target Cell" \
METHOD2_LABEL="RNAseq" \
OUT_DIR=Compare/result/purify_Tissue_vs_RNAseq_261218 \
bash Compare/00_run_compare.sh

两个目录各自优先读取本组的 `Target.MAIN.umi_contamination.tsv`，也可用 `TARGET_PURIFIED_TSV` 和 `METHOD2_PURIFIED_TSV` 分别指定文件。网页默认沿用各组的 Purify 状态，两个「最大共享 UMI（%）」输入分别作用于各组的审计结果。

旧版 Target Analysis 与 RNA-seq 的比较仍可通过 `TARGET_ANALYSIS_DIR` 或 `TARGET_V5_TSV` 选择。逐文件传入时，可加 `PRIMER_226_TSV` 和 `PRIMER_SUMMARY_TSV`。

### 网页筛选

- 两侧各有一个 MAIN 开关，默认开启。RNA-seq MAIN 要求独立片段 ≥3、不同序列 ≥2。Target MAIN 要求独立片段 ≥3、校正 UMI ≥2。Purify 的上游输入通常已是 MAIN，关闭开关所能查看的范围仍以本次输入的事件为限。
- 两侧可分别设置最少 reads。RNA-seq 和常规 v5 使用 50 bp reads，226 专项使用原始读端数。旧版 Purify TSV 缺这列时，Compare 尝试从 Purify 汇总中记录的上游结果定位 `HPV16_226.all.events.tsv`，也可用 `TARGET_PURIFY_PRIMER_TSV` 或 `METHOD2_PURIFY_PRIMER_TSV` 显式指定。仍缺原始读端数的专项记录在应用正数 reads 下限时排除。
- 每个 Target 方法都可另设最少校正 UMI。如果输入含共享 UMI 数据，还可设置最大共享比例（%）。留空沿用输入的 `purify_status`。填入数值后，按当前上限和输入批次记录的原最少独有 UMI 条件筛选。共享比例沿用审计表的匹配口径。
- 点击「应用阈值」后会重新匹配断点，并刷新页签、计数和导出的 TSV。要在网页放宽 Purify 阈值并找回原先被过滤的事件，请使用全量审计表。运行时写出的默认 TSV 对应网页初始筛选，调整后的结果可在网页导出。

### 样本清单与配对规则

- 默认查找各输入 TSV 同目录的 `samples.analyzed.tsv`。如果缺少清单，Target Purify 侧会尝试从 `umi_purify_summary.json` 记录的上游目录识别有最终事件表的样本。已跑完的批次可以用 `METHOD1_SAMPLES_TSV` 和 `METHOD2_SAMPLES_TSV` 直接指定当次批次的 `sample_names.txt`（每行一个样本），或指定包含 `sample` 或 `sample_id` 列的 TSV。有 `enabled` 列时只取值为 `1` 的样本。
- RNA-seq 默认在 Analysis 目录的同级 `1.HPV-RNAseq` 中查找完成的样本，包含没有断点的样本。自定义布局可设 `RNA_RESULT_DIR`，也可继续显式提供 `METHOD2_SAMPLES_TSV`。
- 清单应包含已完成分析但没有检出断点的样本。如果批次中有失败样本，请使用该批次成功完成的样本清单。缺少清单、标准化后样本名重复，或清单遗漏输入里的断点样本时，Compare 会报错。
- 患者样本统一使用 `Patient` 编号。数字和字母编号支持 `Target`、`Tissue`、`Cell`、`Patient` 前缀。去掉末尾单独的 `@`，保留 `@2`、`-3` 等后缀。`CellControL` 显示为 `ControL` 并保留为未配对记录。断点坐标精确匹配优先。剩余断点默认容许两端坐标各偏移 1 bp，并要求双方互为唯一近邻且跨断点预览核对通过。旧版 Purify TSV 的 v5 记录可能缺序列预览，此时相应近邻进入待核对。精确坐标的匹配仍会显示。

## 输出

默认写入 `Compare/result/`。多套比较可分别设置 `OUT_DIR`。

- `Comparison.sample_pairing.tsv` 保存配对状态和两边原始样本名，包括没有检出断点的样本。
- `index.html` 顶部显示配对数和两边未配对名单。页签「仅方法1」「仅方法2」只显示已配对样本的单侧检出断点。未配对样本的断点在各自的页签内查看和导出。
- `Comparison.MAIN.tsv` 保存比对明细。配对和断点分类各有一列。与 RNA-seq 比较时还输出 `Comparison.50bp.tsv`。旧版 Target Analysis 模式额外输出常规和专项拆分表。
- `comparison_summary.json` 记录样本配对和断点统计。方法间重叠率以已配对样本中的断点为分母。

## 查看任务进度

运行日志写入输出目录的 `run_compare_*.log`。日志中的 `[SAMPLES]` 显示样本配对状态的计数，出现 `HTML Report` 表示输出完成。

## 自测

```bash
python3 Compare/99_self_test.py
```
