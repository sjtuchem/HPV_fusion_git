# RNAseq/0.Prepare — RNA-seq 原始路径扫描与批量 PEAR 预处理

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| RNAseq/0.Prepare · 目录扫描 | 无 | 单进程 |
| RNAseq/0.Prepare · 批量 PEAR | `PARALLEL_JOBS=2` `THREADS=16` | 2 × 16 = 32 线程 |

按批处理入口计算，`PARALLEL_JOBS` 控制同时处理的样本数，`THREADS` 或 `THREADS_PER_SAMPLE` 控制每个样本的工具线程数。两者相乘可估算满载线程数。实际占用还取决于待处理样本数、辅助线程和磁盘读写。顺序执行时按最忙的阶段估算 CPU 需求。

直接调用单样本脚本且未设置 `THREADS` 时回退到 20。批处理会显式传入上表中的 16。

在项目根目录运行下例可临时调整本次任务。

~~~bash
PARALLEL_JOBS=2 THREADS=8 bash RNAseq/0.Prepare/00_run_step1_batch.sh
~~~

负责在运行 `1.HPV-RNAseq` 前完成两件事（**不依赖 `.xlsx`，也不生成 `runs/`**）：
1. 用 `01_scan_samples.sh` 自动扫描原始 FASTQ 目录并填入 [samples.tsv](samples.tsv)（同时产出 `.audit.tsv` 审阅表）；
2. 用 `00_run_step1_batch.sh` 批量调用 [step1_hpvFusion_alignment.sh](step1_hpvFusion_alignment.sh) 做多样本 PEAR 预处理，默认强制保留全部原始 `.fastq.gz` 拆分文件，并在 `${OUT_LOC_ALL}/rnaseq.sample.list` 生成两列样本清单供下游使用。

## 用法示例

```bash
# 1. 自动扫描原始目录填充 samples.tsv（先 --dry-run 预览；已有旧样本时用 --append 或 --overwrite）
bash RNAseq/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue \
    --dry-run

bash RNAseq/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue \
    --overwrite

# 2. 复核 samples.tsv 与 config.sh（OUT_LOC_ALL、PARALLEL_JOBS、THREADS），批量跑 PEAR
cd RNAseq/0.Prepare
export LC_ALL=C
nohup bash 00_run_step1_batch.sh > step1_batch.nohup.log 2>&1 &
```

完成后，直接到下游运行：

```bash
cd ../1.HPV-RNAseq
nohup bash 00_run_batch.sh > rnaseq.nohup.log 2>&1 &
```

## 查看任务进度

目录扫描一次性生成样本清单。`pgrep -af 'RNAseq/0[.]Prepare/scan_samples[.]py'` 可查是否仍在扫描；`[DONE] Wrote ...` 或 `[DONE] Appended ...` 出现时会给出写入或追加的样本数。

PEAR 预处理启动后，从项目根目录执行 `tail -F RNAseq/0.Prepare/step1_batch.nohup.log`（整条链运行时改为 `rnaseq_all.nohup.log`）。根据 `[BATCH LOG]` 用[批次进度命令](../../README.md#查看任务进度)查看成功和剩余数；预处理的清单名是 `sample_ids.txt`。若 `PARALLEL_JOBS=1`，从该阶段的 `[SAMPLES]` 减去日志中的 `[DONE] ..._merged.fastq.gz` 行数。

> 说明：如已有手工整理的 `samples.tsv` 且只填了样本名和 `.`，`00_run_step1_batch.sh` 会在 `${DATA_LOC}/${sample_id}/` 下自动匹配唯一双端 FASTQ；`step1` 已支持按原始 R1/R2 签名自动 `[SKIP]` 断点续跑，若原文件被替换且未设置 `FORCE_RERUN_PEAR=1` 会报错拦截。
