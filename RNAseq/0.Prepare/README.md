# RNAseq/0.Prepare — RNA-seq 原始路径扫描与批量 PEAR 预处理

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

> 说明：如已有手工整理的 `samples.tsv` 且只填了样本名和 `.`，`00_run_step1_batch.sh` 会在 `${DATA_LOC}/${sample_id}/` 下自动匹配唯一双端 FASTQ；`step1` 已支持按原始 R1/R2 签名自动 `[SKIP]` 断点续跑，若原文件被替换且未设置 `FORCE_RERUN_PEAR=1` 会报错拦截。
