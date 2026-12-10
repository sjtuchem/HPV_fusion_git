#!/usr/bin/env bash
# RNAseq 0.Prepare (PEAR 批量预处理) 配置模板
# 用法：
#   1. 编辑本目录下的 samples.tsv（或在环境变量中指定 DATA_LOC / SAMPLES_TABLE）
#   2. bash 00_run_step1_batch.sh
#   3. 完成后生成的 rnaseq.sample.list 可直接传给 ../1.HPV-RNAseq/00_run_batch.sh

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RNASEQ_ROOT="$(cd "${CFG_DIR}/.." && pwd)"

# 样本清单：4 列 TSV（sample_id  raw_r1  raw_r2  enabled）
SAMPLES_TABLE="${SAMPLES_TABLE:-${CFG_DIR}/samples.tsv}"

# 当 samples.tsv 中 raw_r1/raw_r2 填为 . 时，按 ${DATA_LOC}/${sample_id}/ 自动查找双端 FASTQ
DATA_LOC="${DATA_LOC:-/data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue}"

# PEAR 输出根目录；每个样本输出到 ${OUT_LOC_ALL}/${sample_id}/merged_fastq/
OUT_LOC_ALL="${OUT_LOC_ALL:-${RNASEQ_ROOT}/result/step1_pear}"

# 自动生成的两列 sample.list 输出路径（供 1.HPV-RNAseq/00_run_batch.sh 直接使用）
SAMPLE_LIST_OUT="${SAMPLE_LIST_OUT:-${OUT_LOC_ALL}/rnaseq.sample.list}"

# 并发样本数与单样本 PEAR 线程数（总 CPU 上限约 PARALLEL_JOBS * THREADS）
PARALLEL_JOBS="${PARALLEL_JOBS:-2}"
THREADS="${THREADS:-16}"

# 0：已存在且输入签名未变时 [SKIP]，若原始 FASTQ 变更则报错保护；1：强制重跑 PEAR
FORCE_RERUN_PEAR="${FORCE_RERUN_PEAR:-0}"

# 强制保留所有 PEAR 原始输出文件（.assembled/.unassembled.*/.discarded .fastq.gz）
KEEP_PEAR_RAW=1
