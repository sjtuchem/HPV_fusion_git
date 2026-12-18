# RNAseq — 无 UMI RNA-seq HPV 融合分析独立套件

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| RNAseq/0.Prepare · 目录扫描 | 无 | 单进程 |
| RNAseq/0.Prepare · 批量 PEAR | `PARALLEL_JOBS=2` `THREADS=16` | 2 × 16 = 32 线程 |
| RNAseq/1.HPV-RNAseq · 比对 | `PARALLEL_JOBS=8` `THREADS_PER_SAMPLE=2` | 8 × 2 = 16 比对线程 |
| RNAseq/2.Analysis · 汇总与报告 | 无 | 逐步串行 |

按批处理入口计算，`PARALLEL_JOBS` 控制同时处理的样本数，`THREADS` 或 `THREADS_PER_SAMPLE` 控制每个样本的工具线程数。两者相乘可估算满载线程数。实际占用还取决于待处理样本数、辅助线程和磁盘读写。顺序执行时按最忙的阶段估算 CPU 需求。

临时调整时，在项目根目录运行对应的一行。以下示例会启动任务，参数只对该次命令生效。长期调整可修改阶段目录 `config.sh` 中已有变量的默认值。跨阶段共用的 `PARALLEL_JOBS` 建议逐条设置，避免全局导出影响其他阶段。

~~~bash
PARALLEL_JOBS=2 THREADS=8 bash RNAseq/0.Prepare/00_run_step1_batch.sh
PARALLEL_JOBS=4 THREADS_PER_SAMPLE=4 bash RNAseq/1.HPV-RNAseq/00_run_batch.sh
~~~

完全独立的 RNA-seq 融合分析流程（不依赖、不引用 `Target/` 中的任何代码），各阶段默认把运行产物输出到 `RNAseq/result/`。

| 目录 | 作用 | 默认结果目录 |
| --- | --- | --- |
| `0.Prepare` | 自动扫描原始目录填充 `samples.tsv`（`01_scan_samples.sh`，不依赖 `.xlsx`）+ 批量 PEAR 预处理（`00_run_step1_batch.sh`）并生成 `rnaseq.sample.list` | `RNAseq/result/step1_pear/` |
| `1.HPV-RNAseq` | 片段去重 + 环状 HPV 融合检测（`00_run_batch.sh`） | `RNAseq/result/1.HPV-RNAseq/` |
| `2.Analysis` | 纯 RNA-seq 汇总与交互式网页报告（`RNAseq.MAIN.tsv`、`RNAseq.breakpoints_50bp.tsv`、`index.html`） | `RNAseq/result/2.Analysis/` |

## 快速运行

```bash
source /data2/huangqh/miniconda3/etc/profile.d/conda.sh
conda activate hpv-exact
export LC_ALL=C

# 1. 自动扫描原始目录填充 RNAseq/0.Prepare/samples.tsv（先 --dry-run 预览；已有旧样本时用 --append 或 --overwrite）
bash RNAseq/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue \
    --overwrite

# 2. 在 0.Prepare 确认 config.sh 后，批量跑 PEAR 并生成 RNAseq/result/step1_pear/rnaseq.sample.list
cd RNAseq/0.Prepare
nohup bash 00_run_step1_batch.sh > step1_batch.nohup.log 2>&1 &

# 3. 完成后在 1.HPV-RNAseq 确认 config.sh 后运行（默认自动读取 ../result/step1_pear/rnaseq.sample.list）
cd ../1.HPV-RNAseq
nohup bash 00_run_batch.sh > rnaseq.nohup.log 2>&1 &

# 4. 在 2.Analysis 生成纯 RNA-seq 汇总与网页 RNAseq/result/2.Analysis/index.html
cd ../2.Analysis
bash 00_run_analysis.sh
```

> **注意**：第 2 → 3 → 4 步必须**等上一步跑完再执行下一步**（切勿把带 `&` 的命令同时贴进去一起跑）。如果不想守着等，可以在第 1 步扫描并核对好 `RNAseq/0.Prepare/config.sh` 后，在仓库根目录用一条后台命令顺序串联第 2 → 3 → 4 步：
>
> ```bash
> nohup bash -c '
>   set -euo pipefail
>   export LC_ALL=C
>   bash RNAseq/0.Prepare/00_run_step1_batch.sh
>   bash RNAseq/1.HPV-RNAseq/00_run_batch.sh
>   bash RNAseq/2.Analysis/00_run_analysis.sh
> ' > rnaseq_all.nohup.log 2>&1 &
> ```
>
> 说明：`0.Prepare`（PEAR）与 `1.HPV-RNAseq` 均支持按输入签名自动 `[SKIP]` 断点续跑（若原 FASTQ 变更而未设强制重跑会报错保护），且默认强制保留所有过程文件。

## 查看任务进度

整条流程后台运行时，从项目根目录执行 `tail -F rnaseq_all.nohup.log`。

- [原始目录扫描和 PEAR 预处理](0.Prepare/README.md#查看任务进度)。PEAR 用启动日志中的 `[SAMPLES]` 和本批 `parallel.joblog` 查剩余样本。
- [HPV-RNAseq 批量比对](1.HPV-RNAseq/README_使用说明.txt)。使用这一阶段的 `[BATCH LOG]`，按[根目录的批次计数命令](../README.md#查看任务进度)统计还没完成的样本。
- [分析和报告](2.Analysis/README.md#查看任务进度)。先统计断点收集已完成的样本，最后确认 `HTML Report` 已打印。

## 自测

```bash
python3 RNAseq/0.Prepare/99_self_test.py
python3 RNAseq/1.HPV-RNAseq/99_self_test.py
python3 RNAseq/1.HPV-RNAseq/99_batch_self_test.py
python3 RNAseq/2.Analysis/99_self_test.py
```
