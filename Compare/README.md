# Compare 融合断点比对

Compare 读取两种方法的结果 TSV 和完整样本清单，先按样本配对，再在每对样本内比对断点。

## 运行方式

### Target Purify UMI 与 RNA-seq

默认读取 `Target/result/4.Purify_UMI/Target.MAIN.purified.tsv` 和 `RNAseq/result/2.Analysis/RNAseq.breakpoints_50bp.tsv`。

```bash
bash Compare/00_run_compare.sh
```

可用 `TARGET_PURIFY_DIR` 和 `RNA_ANALYSIS_DIR` 指定结果目录，或用 `TARGET_PURIFIED_TSV` 和 `RNA_TSV` 直接指定文件。网页导出的 `Target.MAIN.purified_le<pct>pct.tsv` 也可以作为 Purify 输入。默认视图使用 RNA-seq MAIN，关闭网页上的 RNA-seq MAIN 筛选可查看它的 50 bp 全量。Target 侧始终使用所选 Purify 结果中保留的断点。

### 两套 Target Purify UMI 结果

```bash
TARGET_PURIFY_DIR=/path/to/purify_a \
METHOD2_PURIFY_DIR=/path/to/purify_b \
METHOD1_LABEL="批次 A" METHOD2_LABEL="批次 B" \
OUT_DIR=Compare/result/purify_a_vs_b \
bash Compare/00_run_compare.sh
```

也可用 `TARGET_PURIFIED_TSV` 和 `METHOD2_PURIFIED_TSV` 分别指定筛选结果。两侧各自沿用输入文件里的筛选结果。

旧版 Target Analysis 与 RNA-seq 的比较仍可通过 `TARGET_ANALYSIS_DIR` 或 `TARGET_V5_TSV` 选择。逐文件传入时，可加 `PRIMER_226_TSV` 和 `PRIMER_SUMMARY_TSV`。

### 样本清单与配对规则

- 默认查找各输入 TSV 同目录的 `samples.analyzed.tsv`。已跑完的批次可以用 `METHOD1_SAMPLES_TSV` 和 `METHOD2_SAMPLES_TSV` 直接指定当次批次的 `sample_names.txt`（每行一个样本），或指定包含 `sample` 或 `sample_id` 列的 TSV。有 `enabled` 列时只取值为 `1` 的样本。
- 清单应包含已完成分析但没有检出断点的样本。如果批次中有失败样本，请使用该批次成功完成的样本清单。缺少清单、标准化后样本名重复，或清单遗漏输入里的断点样本时，Compare 会报错。
- 两边样本名去掉首尾空白和开头的 `Tissue` 后相同即配对。断点坐标精确匹配优先。剩余断点默认容许两端坐标各偏移 1 bp，并要求双方互为唯一近邻且跨断点预览核对通过。旧版 Purify TSV 的 v5 记录可能缺序列预览，此时相应近邻进入待核对。精确坐标的匹配仍会显示。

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
