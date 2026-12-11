# HPV Fusion Analysis Pipelines

本仓库保持 **纯代码目录**（不包含 `result/` 或 `runs/` 隔离目录），按功能分为 **三套完全解耦、互不复用代码** 的独立目录：

| 目录 | 定位 | 阶段与默认结果路径 |
| --- | --- | --- |
| `Target/` | **靶向建库 UMI 融合分析独立套件**（零引用 `RNAseq/`） | `0.Prepare` → `1.OTR` → `2.HPV-target` → `3.Analysis`（结果自动生成在 `Target/result/`） |
| `RNAseq/` | **RNA-seq 无 UMI 融合分析独立套件**（零引用 `Target/`） | `0.Prepare`（PEAR） → `1.HPV-RNAseq` → `2.Analysis`（结果自动生成在 `RNAseq/result/`） |
| `Compare/` | **可选跨平台比对独立工具**（零代码依赖，仅读取两边产出的 TSV） | `00_run_compare.sh`（结果自动生成在 `Compare/result/`） |

> 注：`.gitignore` 已忽略各套件下的 `result/`、日志及临时备份文件；运行前如需将结果输出到其他路径，修改各阶段 `config.sh` 或在命令行覆盖对应环境变量即可。各阶段的原始 PEAR 过程文件、比对中间文件均**默认强制保留**，且均已支持带输入签名校验的 `[SKIP]` 断点续跑（若同名样本更换了原始 FASTQ 而未开强制重跑，会自动报错阻止误复用）。

---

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

> **注意**：第 2 → 3 → 4 步必须**等上一步跑完再启动下一步**（带 `&` 放入后台后不能同时回车往下贴）。如果不想守着等，可以在第 1 步扫描并核对好 `Target/1.OTR/config.sh` 里的 `RAW_DIR` 后，在仓库根目录用一条后台命令顺序串联第 2 → 3 → 4 步（任何一步失败会自动中止）fastp 单进程上限就是 16 线程：
>（fastp 单进程上限就是 16 线程，按空闲内存定 PARALLEL_JOBS（大约 可用内存GB ÷ 35），把单样本 THREADS_PER_SAMPLE调大）
> ```bash

nohup bash -c '
  set -euo pipefail
  export LC_ALL=C
  PARALLEL_JOBS=4 THREADS=16 bash Target/1.OTR/00_run_all.sh
  PARALLEL_JOBS=8 THREADS_PER_SAMPLE=8 bash Target/2.HPV-target/00_run_batch.sh
  bash Target/3.Analysis/00_run_analysis.sh
' > target_all.nohup.log 2>&1 &

> ```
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
>
> ```bash

nohup bash -c '
  set -euo pipefail
  export LC_ALL=C
  PARALLEL_JOBS=4 THREADS=16 bash RNAseq/0.Prepare/00_run_step1_batch.sh
  PARALLEL_JOBS=8 THREADS_PER_SAMPLE=8 bash RNAseq/1.HPV-RNAseq/00_run_batch.sh
  bash RNAseq/2.Analysis/00_run_analysis.sh
' > rnaseq_all.nohup.log 2>&1 &

> ```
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
