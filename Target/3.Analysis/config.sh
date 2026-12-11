#!/usr/bin/env bash
# Target/3.Analysis 纯靶向汇总配置文件（所有参数均可环境变量覆盖）

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGET_CODE_ROOT="${TARGET_CODE_ROOT:-$(cd "${CFG_DIR}/.." && pwd)}"

# 必需：Target/2.HPV-target 批量运行结果目录（默认指向 Target/result/2.HPV-target/fusion）
TARGET_RESULT_DIR="${TARGET_RESULT_DIR:-${TARGET_CODE_ROOT}/result/2.HPV-target/fusion}"

# 可选：validated_jobs.tsv 或 sample.list（留空自动扫描）
TARGET_JOBS="${TARGET_JOBS:-}"

# 输出目录（默认生成在 Target/result/3.Analysis）
OUT_DIR="${OUT_DIR:-${TARGET_CODE_ROOT}/result/3.Analysis}"

# 网页标题说明
TARGET_SCOPE="${TARGET_SCOPE:-靶向逐片段归并导出（v5 常规 + HPV16:226 专项）}"

TARGET_ANALYSIS_WORKERS="${TARGET_ANALYSIS_WORKERS:-24}"