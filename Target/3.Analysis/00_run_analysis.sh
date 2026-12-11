#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${1:-${CONFIG_FILE:-${SCRIPT_DIR}/config.sh}}"

if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config file not found: ${CONFIG_FILE}" >&2
    exit 1
fi
# shellcheck disable=SC1090
source "${CONFIG_FILE}"

command -v python3 >/dev/null 2>&1 || {
    echo "[ERROR] python3 not found in PATH" >&2
    exit 1
}

if [[ ! -d "${TARGET_RESULT_DIR}" ]]; then
    echo "[ERROR] TARGET_RESULT_DIR not found: ${TARGET_RESULT_DIR}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
RUN_TS="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${OUT_DIR}/run_target_analysis_${RUN_TS}.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================================"
echo "Target/3.Analysis: 2.HPV-target summary & HTML report"
echo "Start time        : $(date '+%F %T')"
echo "TARGET_CODE_ROOT  : ${TARGET_CODE_ROOT}"
echo "TARGET_RESULT_DIR : ${TARGET_RESULT_DIR}"
echo "TARGET_JOBS       : ${TARGET_JOBS:-<auto>}"
echo "OUT_DIR           : ${OUT_DIR}"
echo "============================================================"

TARGET_V5_TSV="${OUT_DIR}/Target.v5.breakpoints_50bp.tsv"
echo "[STEP 1/3] Collecting Target v5 50 bp breakpoints..."
python3 "${SCRIPT_DIR}/collect_target_breakpoints.py" \
    --run-root "${TARGET_RESULT_DIR}" \
    --target-code-root "${TARGET_CODE_ROOT}" \
    --workers "${TARGET_ANALYSIS_WORKERS:-4}" \
    --out "${TARGET_V5_TSV}"

echo "[STEP 2/3] Summarizing HPV16:226 primer-anchored results..."
jobs_args=()
if [[ -n "${TARGET_JOBS:-}" ]]; then
    jobs_args=(--jobs "${TARGET_JOBS}")
fi
python3 "${SCRIPT_DIR}/summarize_hpv16_226.py" \
    "${TARGET_RESULT_DIR}" \
    ${jobs_args[@]+"${jobs_args[@]}"} \
    --out-dir "${OUT_DIR}"

echo "[STEP 3/3] Merging Target v5 + 226 and rendering report..."
python3 "${SCRIPT_DIR}/render_target_report.py" \
    --target "${TARGET_V5_TSV}" \
    --primer "${OUT_DIR}/HPV16_226.all.events.tsv" \
    --primer-summary "${OUT_DIR}/HPV16_226.sample_summary.tsv" \
    --out "${OUT_DIR}" \
    --target-scope "${TARGET_SCOPE}"

echo "============================================================"
echo "All done."
echo "HTML Report     : ${OUT_DIR}/index.html"
echo "Target MAIN     : ${OUT_DIR}/Target.MAIN.tsv"
echo "Target Merged   : ${OUT_DIR}/Target.merged.breakpoints.tsv"
echo "Target v5 50bp  : ${TARGET_V5_TSV}"
echo "HPV16:226       : ${OUT_DIR}/HPV16_226.all.events.tsv"
echo "Summary JSON    : ${OUT_DIR}/target_summary.json"
echo "============================================================"
