#!/usr/bin/env bash
# RNAseq/2.Analysis 纯 RNA-seq 汇总配置文件（所有参数均可环境变量覆盖）

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RNASEQ_CODE_ROOT="${RNASEQ_CODE_ROOT:-$(cd "${CFG_DIR}/.." && pwd)}"

# 必需：RNAseq/1.HPV-RNAseq 批量运行结果目录（默认指向 RNAseq/result/1.HPV-RNAseq）
RNA_RESULT_DIR="${RNA_RESULT_DIR:-${RNASEQ_CODE_ROOT}/result/1.HPV-RNAseq}"

# 输出目录（默认生成在 RNAseq/result/2.Analysis）
OUT_DIR="${OUT_DIR:-${RNASEQ_CODE_ROOT}/result/2.Analysis}"

# 网页标题说明
RNA_SCOPE="${RNA_SCOPE:-RNA-seq 环状参考融合检测（按原始片段去重）}"
