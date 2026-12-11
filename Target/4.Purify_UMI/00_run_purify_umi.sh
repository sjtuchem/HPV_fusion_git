#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENTRY_DIR="${SCRIPT_DIR}"
CONFIG_FILE="${1:-${CONFIG_FILE:-${ENTRY_DIR}/config.sh}}"

if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config file not found: ${CONFIG_FILE}" >&2
    exit 1
fi
# shellcheck disable=SC1090
source "${CONFIG_FILE}"
SCRIPT_DIR="${ENTRY_DIR}"

command -v python3 >/dev/null 2>&1 || {
    echo "[ERROR] python3 not found in PATH" >&2
    exit 1
}

if [[ ! -d "${TARGET_RESULT_DIR}" ]]; then
    echo "[ERROR] TARGET_RESULT_DIR not found: ${TARGET_RESULT_DIR}" >&2
    exit 1
fi
if [[ ! -f "${MAIN_TSV}" ]]; then
    echo "[ERROR] MAIN_TSV not found: ${MAIN_TSV}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
RUN_TS="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${OUT_DIR}/run_purify_umi_${RUN_TS}.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================================"
echo "Target/4.Purify_UMI: Cross-sample MAIN UMI Contamination Audit"
echo "Start time                : $(date '+%F %T')"
echo "TARGET_CODE_ROOT          : ${TARGET_CODE_ROOT}"
echo "TARGET_RESULT_DIR         : ${TARGET_RESULT_DIR}"
echo "MAIN_TSV                  : ${MAIN_TSV}"
echo "OUT_DIR                   : ${OUT_DIR}"
echo "DEFAULT_MAX_SHARED_PCT    : ${DEFAULT_MAX_SHARED_PCT}%"
echo "DEFAULT_MATCH_MODE        : ${DEFAULT_MATCH_MODE}"
echo "REQUIRE_MIN_EXCLUSIVE_UMI : ${REQUIRE_MIN_EXCLUSIVE_UMI}"
echo "============================================================"

python3 "${SCRIPT_DIR}/analyze_umi_contamination.py" \
    --main-tsv "${MAIN_TSV}" \
    --target-result-dir "${TARGET_RESULT_DIR}" \
    --target-code-root "${TARGET_CODE_ROOT}" \
    --out-dir "${OUT_DIR}" \
    --max-shared-pct "${DEFAULT_MAX_SHARED_PCT}" \
    --match-mode "${DEFAULT_MATCH_MODE}" \
    --min-exclusive-umi "${REQUIRE_MIN_EXCLUSIVE_UMI}" \
    --workers "${PURIFY_UMI_WORKERS:-16}" \
    --scope "${PURIFY_SCOPE}"

echo "============================================================"
echo "All done."
echo "HTML Report         : ${OUT_DIR}/index.html"
echo "Contamination Table : ${OUT_DIR}/Target.MAIN.umi_contamination.tsv"
echo "Purified MAIN TSV   : ${OUT_DIR}/Target.MAIN.purified.tsv"
echo "Shared Pairs TSV    : ${OUT_DIR}/Target.MAIN.umi_shared_pairs.tsv"
echo "Summary JSON        : ${OUT_DIR}/umi_purify_summary.json"
echo "============================================================"
