# Target/0.Prepare — 靶向库原始路径自动扫描与配对

## 默认 CPU 用量与线程设置

| 阶段 | 默认参数 | 并发规模 |
| --- | --- | --- |
| Target/0.Prepare · 目录扫描 | 无 | 单进程 |

当前入口未提供样本并发或每样本线程参数。设置 `PARALLEL_JOBS` 不会改变本阶段的执行方式。

使用 `01_scan_samples.sh` 直接扫描靶向原始目录中的 A/B 管子目录、`*_R1.fastq.gz` / `*_R2.fastq.gz` 与 `.md5` 文件（**不依赖 `.xlsx`**），将配对结果写入 [Target/1.OTR/samples.tsv](../1.OTR/samples.tsv)（同时生成 `.audit.tsv` 审阅表，异常/缺管/复测重复样本以 `#` 注释保留在表尾）。

## 用法示例

```bash
# 1. 先 --dry-run 预览扫描与 A/B 配对结果（不写文件）
bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Cell/libExpression \
    --dry-run

# 2. 写入 Target/1.OTR/samples.tsv
#    - 若目标 samples.tsv 已有非空样本行，为防误覆盖默认会拦截并提示：
#      --append     仅追加新发现的样本（保留已有行）
#      --overwrite  先自动备份 samples.tsv.bak.<时间戳>，再用本次扫描结果替换
bash Target/0.Prepare/01_scan_samples.sh \
    /data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Cell/libExpression \
    --overwrite
```

写完后确认 [Target/1.OTR/config.sh](../1.OTR/config.sh) 中的 `RAW_DIR` 与刚才扫描的目录一致，即可直接运行 `cd Target/1.OTR && bash 00_run_all.sh`。

## 查看任务进度

原始目录扫描是一次性生成样本清单，没有逐样本完成计数。启动后可在另一终端执行 `pgrep -af 'Target/0[.]Prepare/scan_samples[.]py'` 查看进程。扫描结果里的 `[DONE] Wrote ... READY sample(s)` 是写入的样本数；`[DONE] Appended ...` 只统计新追加的样本。进入 OTR 后再按 [Target 流程进度](../README.md#查看任务进度)查看待处理样本。

## 常用选项

- `--dry-run`：仅扫描并打印汇总，不写文件
- `--append` / `--overwrite`：追加新样本，或备份后全量替换现有 `samples.tsv`
- `--prefer-latest`：同一样本 A/B 管存在多批复测目录时，自动选取修改时间最新的目录
- `--samples s1,s2` / `--include <regex>` / `--exclude <regex>`：按样本筛选
- `--out <path>`：将扫描结果写到指定的自定义 TSV 文件路径
