#!/usr/bin/env bash
# ============================================================
# On-target rates 通用流程配置文件
# 以后有新批次时，原则上只需要修改本文件 + samples.tsv
# ============================================================

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGET_ROOT="$(cd "${CFG_DIR}/.." && pwd)"

# 1) 原始 FASTQ 根目录（运行前请确认或用环境变量 RAW_DIR 覆盖）
RAW_DIR="${RAW_DIR:-/data2/lindf/1_rawdata_fastq/HPV_fusion_lib/Targeted_Library_Rawdata/Targeted_Library_Tissue/Lib_Expression}"

# 2) 本阶段代码目录（config、samples.tsv、primer Excel、脚本均放这里）
CODE_DIR="${CODE_DIR:-${CFG_DIR}}"

# 3) 本阶段结果目录（默认生成在 Target/result/1.OTR）
RESULT_DIR="${RESULT_DIR:-${TARGET_ROOT}/result/1.OTR}"

# 4) Primer 表与样本表
PRIMER_EXCEL="${PRIMER_EXCEL:-${CODE_DIR}/20250520_126_plex.xlsx}"
SAMPLE_TABLE="${SAMPLE_TABLE:-${CODE_DIR}/samples.tsv}"
PRIMER_SHEET="${PRIMER_SHEET:-Sheet1}"

# 5) ARRP/X7 参数
ANCHOR_RC="${ANCHOR_RC:-CTTGCAC}"

# 6) 并行参数
# 总 CPU 需求大约 = PARALLEL_JOBS × THREADS（PEAR/fastp阶段）
PARALLEL_JOBS="${PARALLEL_JOBS:-5}"
THREADS="${THREADS:-20}"

# 7) PEAR 参数（沿用原脚本）
PEAR_MIN_OVERLAP="${PEAR_MIN_OVERLAP:-30}"
PEAR_MAX_ASSEMBLY_LENGTH="${PEAR_MAX_ASSEMBLY_LENGTH:-604}"
PEAR_MIN_ASSEMBLY_LENGTH="${PEAR_MIN_ASSEMBLY_LENGTH:-30}"
PEAR_QUALITY_THRESHOLD="${PEAR_QUALITY_THRESHOLD:-20}"
PEAR_TRIM_LENGTH="${PEAR_TRIM_LENGTH:-30}"
PEAR_P_VALUE="${PEAR_P_VALUE:-0.01}"

# 8) fastp 参数（沿用原脚本；明确禁用 adapter trimming）
FASTP_QUALIFIED_QUALITY_PHRED="${FASTP_QUALIFIED_QUALITY_PHRED:-20}"
FASTP_UNQUALIFIED_PERCENT_LIMIT="${FASTP_UNQUALIFIED_PERCENT_LIMIT:-20}"
FASTP_LENGTH_REQUIRED="${FASTP_LENGTH_REQUIRED:-30}"
FASTP_LENGTH_LIMIT="${FASTP_LENGTH_LIMIT:-604}"

# 9) 默认强制保留 01_pear 中的全部原始 PEAR 拆分 FASTQ（.fastq.gz）
KEEP_PEAR_RAW=1

# 10) 是否强制重跑：0=已有且签名有效则 [SKIP]（若原 FASTQ 变更则报错保护）；1=强制重跑
FORCE_RERUN_PEAR="${FORCE_RERUN_PEAR:-0}"
FORCE_RERUN_PAIRED="${FORCE_RERUN_PAIRED:-0}"
FORCE_RERUN_COUNT="${FORCE_RERUN_COUNT:-0}"
# 兼容旧配置变量名（设为1时会同步触发 FORCE_RERUN_PAIRED=1）
FORCE_RERUN_MERGE="${FORCE_RERUN_MERGE:-0}"
FORCE_RERUN_FASTP="${FORCE_RERUN_FASTP:-0}"
