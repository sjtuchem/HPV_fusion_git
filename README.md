# HPV Fusion Analysis Pipelines

本仓库保持 **纯代码目录**（不包含 `result/` 或 `runs/` 隔离目录），按功能分为 **三套完全解耦、互不复用代码** 的独立目录：

| 目录 | 定位 | 阶段与默认结果路径 |
| --- | --- | --- |
| `Target/` | **靶向建库 UMI 融合分析独立套件**（零引用 `RNAseq/`） | `0.Prepare` → `1.OTR` → `2.HPV-target` → `3.Analysis`（结果自动生成在 `Target/result/`） |
| `RNAseq/` | **RNA-seq 无 UMI 融合分析独立套件**（零引用 `Target/`） | `0.Prepare`（PEAR） → `1.HPV-RNAseq` → `2.Analysis`（结果自动生成在 `RNAseq/result/`） |
| `Compare/` | **可选跨平台比对独立工具**（零代码依赖，仅读取两边产出的 TSV） | `00_run_compare.sh`（结果自动生成在 `Compare/result/`） |

> 注：`.gitignore` 已忽略各套件下的 `result/`、日志及临时备份文件；运行前如需将结果输出到其他路径，修改各阶段 `config.sh` 或在命令行覆盖对应环境变量即可。各阶段的原始 PEAR 过程文件、比对中间文件均**默认强制保留**，且均已支持带输入签名校验的 `[SKIP]` 断点续跑（若同名样本更换了原始 FASTQ 而未开强制重跑，会自动报错阻止误复用）。

---


## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Target/0.Prepare · 目录扫描 | 无 | 单进程 |
| Target/1.OTR · PEAR | `PARALLEL_JOBS=5` `THREADS=20` | 5 × 20 = 100 线程 |
| Target/1.OTR · fastp | 同 PEAR | 5 × 16 = 80 线程 |
| Target/1.OTR · OTR 统计 | `OTR_COUNT_WORKERS=4` | 最多 4 个工作进程 |
| Target/2.HPV-target · 比对 | `PARALLEL_JOBS=8` `THREADS_PER_SAMPLE=2` | 8 × 2 = 16 比对线程 |
| Target/3.Analysis · 断点汇总 | `TARGET_ANALYSIS_WORKERS=24` | 最多 24 个工作进程 |
| Target/4.Purify_UMI · UMI 提取（可选） | `PURIFY_UMI_WORKERS=16` | 最多 16 个工作进程 |
| RNAseq/0.Prepare · 目录扫描 | 无 | 单进程 |
| RNAseq/0.Prepare · 批量 PEAR | `PARALLEL_JOBS=2` `THREADS=16` | 2 × 16 = 32 线程 |
| RNAseq/1.HPV-RNAseq · 比对 | `PARALLEL_JOBS=8` `THREADS_PER_SAMPLE=2` | 8 × 2 = 16 比对线程 |
| RNAseq/2.Analysis · 汇总与报告 | 无 | 逐步串行 |
| Compare · 跨平台比较 | 无 | 逐步串行 |

按批处理入口计算，`PARALLEL_JOBS` 控制同时处理的样本数，`THREADS` 或 `THREADS_PER_SAMPLE` 控制每个样本的工具线程数。两者相乘可估算满载线程数。实际占用还取决于待处理样本数、辅助线程和磁盘读写。顺序执行时按最忙的阶段估算 CPU 需求。

OTR 的 PEAR 和 fastp 共用样本槽位。脚本给 fastp 的每样本线程数为 `min(THREADS, 16)`。统计阶段单独读取环境变量 `OTR_COUNT_WORKERS`。

临时调整时，在项目根目录运行对应的一行。以下示例会启动任务，参数只对该次命令生效。长期调整可修改阶段目录 `config.sh` 中已有变量的默认值。跨阶段共用的 `PARALLEL_JOBS` 建议逐条设置，避免全局导出影响其他阶段。

~~~bash
PARALLEL_JOBS=2 THREADS=8 OTR_COUNT_WORKERS=2 bash Target/1.OTR/00_run_all.sh
PARALLEL_JOBS=4 THREADS_PER_SAMPLE=4 bash Target/2.HPV-target/00_run_batch.sh
TARGET_ANALYSIS_WORKERS=8 bash Target/3.Analysis/00_run_analysis.sh
PURIFY_UMI_WORKERS=8 bash Target/4.Purify_UMI/00_run_purify_umi.sh
PARALLEL_JOBS=2 THREADS=8 bash RNAseq/0.Prepare/00_run_step1_batch.sh
PARALLEL_JOBS=4 THREADS_PER_SAMPLE=4 bash RNAseq/1.HPV-RNAseq/00_run_batch.sh
~~~

## 环境准备

```bash
source /data2/huangqh/miniconda3/etc/profile.d/conda.sh
conda activate hpv-exact
export LC_ALL=C
```

---

## 1. 独立运行靶向建库流程（`Target/`）

```bash
# 1) 0.Prepare：自动扫描原始目录并填充 Target/1.OTR/samples.tsv（不依赖 .xlsx）
#    先 --dry-run 预览；若 1.OTR/samples.tsv 已有旧样本，按提示选择 --append 或 --overwrite
bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Tissue/Lib_Expression \
    --dry-run

bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Cell/libExpression \
    --dry-run

bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Tissue/Lib_Expression \
    --overwrite

# 2) 1.OTR：确认 Target/1.OTR/config.sh 中的 RAW_DIR 与并行线程后运行
#    默认输出到 Target/result/1.OTR/，并生成 hpv_target.sample.list
cd Target/1.OTR
nohup bash 00_run_all.sh > otr.nohup.log 2>&1 &

# 3) 2.HPV-target：确认 Target/2.HPV-target/config.sh 后直接运行
#    默认自动读取 ../result/1.OTR/hpv_target.sample.list，输出到 Target/result/2.HPV-target/fusion/
cd ../2.HPV-target
nohup bash 00_run_batch.sh > target.nohup.log 2>&1 &

# 4) 3.Analysis：汇总常规 v5 与 HPV16:226 专项并生成 Target/result/3.Analysis/index.html
cd ../3.Analysis
bash 00_run_analysis.sh
```

先确认 RAW_DIR，再按顺序运行。以下后台示例手动改为两阶段各 64 个工具线程，汇总沿用默认配置。任一阶段失败时停止。

~~~bash
nohup bash -c '
  set -euo pipefail
  export LC_ALL=C
  PARALLEL_JOBS=12 THREADS=4 bash Target/1.OTR/00_run_all.sh
  PARALLEL_JOBS=12 THREADS_PER_SAMPLE=4 bash Target/2.HPV-target/00_run_batch.sh
  bash Target/3.Analysis/00_run_analysis.sh
' > target_all.nohup.log 2>&1 &

~~~
看进度
tail -f target_all.nohup.log 
---

## 2. 独立运行 RNA-seq 流程（`RNAseq/`）

```bash
# 1) 0.Prepare：自动扫描原始目录填充 RNAseq/0.Prepare/samples.tsv（不依赖 .xlsx）
bash RNAseq/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue \
    --dry-run

bash RNAseq/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue \
    --overwrite

# 2) 0.Prepare：批量 PEAR 预处理，输出到 RNAseq/result/step1_pear/ 并生成 rnaseq.sample.list
cd RNAseq/0.Prepare
nohup bash 00_run_step1_batch.sh > step1_batch.nohup.log 2>&1 &

# 3) 1.HPV-RNAseq：确认 RNAseq/1.HPV-RNAseq/config.sh 后直接运行
#    默认自动读取 ../result/step1_pear/rnaseq.sample.list，输出到 RNAseq/result/1.HPV-RNAseq/
cd ../1.HPV-RNAseq
nohup bash 00_run_batch.sh > rnaseq.nohup.log 2>&1 &

# 4) 2.Analysis：汇总并生成 RNAseq/result/2.Analysis/index.html
cd ../2.Analysis
bash 00_run_analysis.sh
```

> **注意**：同样必须**等上一步跑完再启动下一步**。如果在第 1 步扫描并核对好 `RNAseq/0.Prepare/config.sh` 后想一次性后台串联第 2 → 3 → 4 步，可在仓库根目录执行：
以下示例将预处理和比对分别设为 64 个工具线程。

~~~bash

nohup bash -c '
  set -euo pipefail
  export LC_ALL=C
  PARALLEL_JOBS=4 THREADS=16 bash RNAseq/0.Prepare/00_run_step1_batch.sh
  PARALLEL_JOBS=8 THREADS_PER_SAMPLE=8 bash RNAseq/1.HPV-RNAseq/00_run_batch.sh
  bash RNAseq/2.Analysis/00_run_analysis.sh
' > rnaseq_all.nohup.log 2>&1 &

~~~
看进度
tail -f rnaseq_all.nohup.log
---

## 3. 可选：跨平台比对（`Compare/`）

当 `Target/` 和 `RNAseq/` 各自跑完后，默认自动读取 `Target/result/3.Analysis` 与 `RNAseq/result/2.Analysis`，输出到 `Compare/result/index.html`：

```bash
bash Compare/00_run_compare.sh
```

如需比对指定结果目录，可通过环境变量覆盖：`TARGET_ANALYSIS_DIR=... RNA_ANALYSIS_DIR=... OUT_DIR=... bash Compare/00_run_compare.sh`。

---

## 查看任务进度

从项目根目录运行 `tail -F target_all.nohup.log` 或 `tail -F rnaseq_all.nohup.log`。也可以另开终端执行 `pgrep -af 'HPV_fusion|02_calculate_on_target_rates[.]py|analyze_umi_contamination[.]py'` 查看进程。`Ctrl+C` 退出 `tail` 后，使用 `nohup` 启动的任务会继续运行。

对于使用 GNU Parallel 的批次，启动日志里的 `[BATCH LOG]` 指向该次运行，`[SAMPLES]` 是本批总数。用下面的命令查看已成功、失败、还没结束的样本数。将 `batch_dir` 设置为**要查看的那次批次**日志中打印的路径。

```bash
batch_dir=/path/from/BATCH_LOG
plan="$batch_dir/sample_names.txt"
[[ -f "$plan" ]] || plan="$batch_dir/sample_ids.txt"  # RNAseq PEAR 预处理
if [[ -f "$plan" && -f "$batch_dir/parallel.joblog" ]]; then
  awk -v n="$(wc -l < "$plan")" '
    NR > 1 && $7 ~ /^[0-9]+$/ && $8 ~ /^[0-9]+$/ {
      if ($7 == 0 && $8 == 0) ok++; else fail++
    }
    END {
      printf "成功 %d / %d，失败 %d，尚未结束 %d，尚未成功 %d\n",
             ok, n, fail, n-ok-fail, n-ok
    }' "$batch_dir/parallel.joblog"
else
  echo "等待样本清单或 parallel.joblog 生成"
fi
```

`尚未结束` 包含正在运行和还在排队的样本；本次校验后成功复用的样本计入成功。OTR 计数、报告和 Purify_UMI 的进度标记见 [Target 各阶段](Target/README.md#查看任务进度)、[RNAseq 各阶段](RNAseq/README.md#查看任务进度) 和 [Compare](Compare/README.md#查看任务进度)。

## 全套自测

```bash
python3 Target/0.Prepare/99_self_test.py
python3 Target/3.Analysis/99_self_test.py
python3 RNAseq/0.Prepare/99_self_test.py
python3 RNAseq/1.HPV-RNAseq/99_self_test.py
python3 RNAseq/1.HPV-RNAseq/99_batch_self_test.py
python3 RNAseq/2.Analysis/99_self_test.py
python3 Compare/99_self_test.py
```
