#!/usr/bin/env bash
# Compare 独立跨平台比对配置（仅读取 Target/3.Analysis 与 RNAseq/2.Analysis 导出的 TSV，不调用两边代码）

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${CFG_DIR}/.." && pwd)"

# 方式一（默认）：自动读取各自 Analysis 输出目录（可用环境变量覆盖）
TARGET_ANALYSIS_DIR="${TARGET_ANALYSIS_DIR:-${REPO_ROOT}/Target/result/3.Analysis}"
RNA_ANALYSIS_DIR="${RNA_ANALYSIS_DIR:-${REPO_ROOT}/RNAseq/result/2.Analysis}"

# 方式二：或直接分别指定单个 TSV 文件路径（设置单个 TSV 时不会混用默认目录的 226 文件）
TARGET_V5_TSV="${TARGET_V5_TSV:-}"
PRIMER_226_TSV="${PRIMER_226_TSV:-}"
PRIMER_SUMMARY_TSV="${PRIMER_SUMMARY_TSV:-}"
RNA_TSV="${RNA_TSV:-}"

# 输出目录（默认生成在 Compare/result）
OUT_DIR="${OUT_DIR:-${CFG_DIR}/result}"

# 坐标近邻容差（bp，默认 ±1 bp，需跨断点序列核对通过且唯一配对）
TOLERANCE="${TOLERANCE:-1}"

# 报告说明
TARGET_SCOPE="${TARGET_SCOPE:-靶向（v5 常规 + HPV16:226 专项）vs RNA-seq 跨平台比对}"
