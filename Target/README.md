# Target — 靶向建库 UMI HPV 融合分析独立套件

Cell 项目的两批历史结果完成一次性合并后，继续使用下方标准入口。保留 `Target/2.HPV-target/00_run_one_logged.sh` 中的旧批次兼容设置，常规比对使用 `THREADS_PER_SAMPLE=4` 和默认 `VERIFY_RAW_MD5=auto`。若要更新 Compare，完成 3.Analysis 后还需运行 4.Purify_UMI。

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

按批处理入口计算，`PARALLEL_JOBS` 控制同时处理的样本数，`THREADS` 或 `THREADS_PER_SAMPLE` 控制每个样本的工具线程数。两者相乘可估算满载线程数。实际占用还取决于待处理样本数、辅助线程和磁盘读写。顺序执行时按最忙的阶段估算 CPU 需求。

OTR 的 PEAR 和 fastp 共用样本槽位。脚本给 fastp 的每样本线程数为 `min(THREADS, 16)`。统计阶段单独读取环境变量 `OTR_COUNT_WORKERS`。

临时调整时，在项目根目录运行对应的一行。以下示例会启动任务，参数只对该次命令生效。长期调整可修改阶段目录 `config.sh` 中已有变量的默认值。跨阶段共用的 `PARALLEL_JOBS` 建议逐条设置，避免全局导出影响其他阶段。

~~~bash
PARALLEL_JOBS=2 THREADS=8 OTR_COUNT_WORKERS=2 bash Target/1.OTR/00_run_all.sh
PARALLEL_JOBS=4 THREADS_PER_SAMPLE=4 bash Target/2.HPV-target/00_run_batch.sh
TARGET_ANALYSIS_WORKERS=8 bash Target/3.Analysis/00_run_analysis.sh
PURIFY_UMI_WORKERS=8 bash Target/4.Purify_UMI/00_run_purify_umi.sh
~~~

完全独立的靶向建库分析流程（不依赖、不引用 `RNAseq/` 中的任何代码），各阶段默认把运行产物输出到 `Target/result/`。

| 目录 | 作用 | 默认结果目录 |
| --- | --- | --- |
| `0.Prepare` | 自动扫描靶向原始目录（不依赖 `.xlsx`），配对 A/B 管并填入 `1.OTR/samples.tsv` | — |
| `1.OTR` | PEAR 拼接 + On-target rate 统计 + 生成 `paired_input` 与 `hpv_target.sample.list` | `Target/result/1.OTR/` |
| `2.HPV-target` | 靶向 UMI 融合检测（常规 v5 环状参考 + HPV16:226 引物锚定专项） | `Target/result/2.HPV-target/fusion/` |
| `3.Analysis` | 纯靶向汇总与交互式网页报告（`Target.MAIN.tsv`、`Target.merged.breakpoints.tsv`、`index.html`） | `Target/result/3.Analysis/` |
| `4.Purify_UMI` | 核查 `Target.MAIN.tsv` 跨样本 UMI 共享/污染，生成交互式阈值调节网页与再筛选 MAIN TSV | `Target/result/4.Purify_UMI/` |

## 快速运行

```bash
source /data2/huangqh/miniconda3/etc/profile.d/conda.sh
conda activate hpv-exact
export LC_ALL=C

# 1. 自动扫描并更新 Target/1.OTR/samples.tsv（先 --dry-run 预览；已有旧样本时用 --append 或 --overwrite）
bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Cell/libExpression \
    --overwrite

# 2. 在 1.OTR 确认 config.sh（尤其是 RAW_DIR 与线程数）后运行
cd Target/1.OTR
nohup bash 00_run_all.sh > otr.nohup.log 2>&1 &

# 3. 完成后运行 2.HPV-target（默认自动读取 Target/result/1.OTR/hpv_target.sample.list）
cd ../2.HPV-target
nohup bash 00_run_batch.sh > target.nohup.log 2>&1 &

# 4. 生成纯靶向汇总与交互式网页 Target/result/3.Analysis/index.html
cd ../3.Analysis
bash 00_run_analysis.sh

# 5.（可选）核查 MAIN 事件跨样本 UMI 共享/污染并生成交互式再筛选网页 Target/result/4.Purify_UMI/index.html
cd ../4.Purify_UMI
bash 00_run_purify_umi.sh
```

> **注意**：第 2 → 3 → 4 步必须**等上一步跑完再执行下一步**（切勿把带 `&` 的命令同时贴进去一起跑）。如果不想守着等，可以在第 1 步扫描并核对好 `Target/1.OTR/config.sh` 里的 `RAW_DIR` 后，在仓库根目录用一条后台命令顺序串联第 2 → 3 → 4 步：
>
> ```bash
> nohup bash -c '
>   set -euo pipefail
>   export LC_ALL=C
>   bash Target/1.OTR/00_run_all.sh
>   bash Target/2.HPV-target/00_run_batch.sh
>   bash Target/3.Analysis/00_run_analysis.sh
> ' > target_all.nohup.log 2>&1 &
> ```
>
> 说明：`1.OTR` 与 `2.HPV-target`（含常规 v5 和 HPV16:226 专项）均支持按输入签名自动 `[SKIP]` 断点续跑，且默认强制保留全部原始 PEAR 与中间产物文件。

## 查看任务进度

整条流程后台运行时，在项目根目录执行 `tail -F target_all.nohup.log`。分阶段启动时，查看该阶段的 `nohup` 日志或它自己输出的运行日志。

| 阶段 | 查看完成数和剩余数 |
| --- | --- |
| `0.Prepare` | 查看[扫描和样本清单进度](0.Prepare/README.md#查看任务进度) |
| `1.OTR` | [分别统计预处理和计数](1.OTR/README_使用说明.txt)，两者均按样本计数 |
| `2.HPV-target` | [查看本批 v5 和 226](2.HPV-target/README.md#查看任务进度)，以 226 完成数判断整批是否结束 |
| `3.Analysis` | [查看断点汇总样本数和报告阶段](3.Analysis/README.md#查看任务进度) |
| `4.Purify_UMI` | [查看 UMI 提取剩余数和报告阶段](4.Purify_UMI/README.md#查看任务进度) |

## 自测

```bash
python3 Target/0.Prepare/99_self_test.py
python3 Target/3.Analysis/99_self_test.py
python3 Target/4.Purify_UMI/99_self_test.py
```
