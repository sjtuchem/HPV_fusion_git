#!/usr/bin/env bash
# Target/4.Purify_UMI 跨样本 UMI 污染核查与 MAIN 再筛选配置（所有参数均可环境变量覆盖）

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGET_CODE_ROOT="${TARGET_CODE_ROOT:-$(cd "${CFG_DIR}/.." && pwd)}"

# 必需：Target/2.HPV-target 批量运行结果目录（用于读取各样本校正后的 UMI 集合）
TARGET_RESULT_DIR="${TARGET_RESULT_DIR:-${TARGET_CODE_ROOT}/result/2.HPV-target/fusion}"

# 必需：Target/3.Analysis 输出目录及 Target.MAIN.tsv 路径
TARGET_ANALYSIS_DIR="${TARGET_ANALYSIS_DIR:-${TARGET_CODE_ROOT}/result/3.Analysis}"
MAIN_TSV="${MAIN_TSV:-${TARGET_ANALYSIS_DIR}/Target.MAIN.tsv}"

# 输出目录（默认生成在 Target/result/4.Purify_UMI）
OUT_DIR="${OUT_DIR:-${TARGET_CODE_ROOT}/result/4.Purify_UMI}"

# 静态汇总与网页初始默认门槛：某样本某融合事件共享 UMI 占该样本该事件总校正 UMI 的比例 <= 该阈值(%) 时保留
DEFAULT_MAX_SHARED_PCT="${DEFAULT_MAX_SHARED_PCT:-20}"

# UMI 跨样本匹配口径：umi_only（按 UMI 序列跨 A/B 管匹配，默认）或 tube_umi（严格要求同 A/B 管 + UMI 一致）
DEFAULT_MATCH_MODE="${DEFAULT_MATCH_MODE:-umi_only}"

# 附加保守条件（仅在存在 UMI 共享时生效）：0=纯按共享比例过滤（默认）；2=存在共享时同时要求独有 UMI >= 2
REQUIRE_MIN_EXCLUSIVE_UMI="${REQUIRE_MIN_EXCLUSIVE_UMI:-0}"

# 网页标题说明
PURIFY_SCOPE="${PURIFY_SCOPE:-靶向 MAIN 事件跨样本 UMI 污染核查与再筛选}"
