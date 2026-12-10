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

if [[ ! -d "${RNA_RESULT_DIR}" ]]; then
    echo "[ERROR] RNA_RESULT_DIR not found: ${RNA_RESULT_DIR}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
RUN_TS="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${OUT_DIR}/run_rnaseq_analysis_${RUN_TS}.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================================"
echo "RNAseq/2.Analysis: 1.HPV-RNAseq summary & HTML report"
echo "Start time       : $(date '+%F %T')"
echo "RNASEQ_CODE_ROOT : ${RNASEQ_CODE_ROOT}"
echo "RNA_RESULT_DIR   : ${RNA_RESULT_DIR}"
echo "OUT_DIR          : ${OUT_DIR}"
echo "============================================================"

RNA_50BP_TSV="${OUT_DIR}/RNAseq.breakpoints_50bp.tsv"
echo "[STEP 1/2] Collecting RNA-seq 50 bp breakpoints..."
python3 "${SCRIPT_DIR}/collect_rnaseq_breakpoints.py" \
    --run-root "${RNA_RESULT_DIR}" \
    --rnaseq-code-root "${RNASEQ_CODE_ROOT}" \
    --out "${RNA_50BP_TSV}"

echo "[STEP 2/2] Rendering RNA-seq MAIN/50bp TSV and HTML report..."
python3 "${SCRIPT_DIR}/render_rnaseq_report.py" \
    --rna "${RNA_50BP_TSV}" \
    --out "${OUT_DIR}" \
    --rna-scope "${RNA_SCOPE}"

echo "============================================================"
echo "All done."
echo "HTML Report  : ${OUT_DIR}/index.html"
echo "RNAseq MAIN  : ${OUT_DIR}/RNAseq.MAIN.tsv"
echo "RNAseq 50bp  : ${RNA_50BP_TSV}"
echo "Summary JSON : ${OUT_DIR}/rnaseq_summary.json"
echo "============================================================"
