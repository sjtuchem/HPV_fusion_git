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

# Resolve TSV inputs from TARGET_ANALYSIS_DIR / RNA_ANALYSIS_DIR when individual paths are unset
if [[ -z "${TARGET_V5_TSV}" && -n "${TARGET_ANALYSIS_DIR}" ]]; then
    TARGET_V5_TSV="${TARGET_ANALYSIS_DIR}/Target.v5.breakpoints_50bp.tsv"
    if [[ -z "${PRIMER_226_TSV}" && -f "${TARGET_ANALYSIS_DIR}/HPV16_226.all.events.tsv" ]]; then
        PRIMER_226_TSV="${TARGET_ANALYSIS_DIR}/HPV16_226.all.events.tsv"
    fi
    if [[ -z "${PRIMER_SUMMARY_TSV}" && -f "${TARGET_ANALYSIS_DIR}/HPV16_226.sample_summary.tsv" ]]; then
        PRIMER_SUMMARY_TSV="${TARGET_ANALYSIS_DIR}/HPV16_226.sample_summary.tsv"
    fi
fi
if [[ -z "${RNA_TSV}" && -n "${RNA_ANALYSIS_DIR}" ]]; then
    RNA_TSV="${RNA_ANALYSIS_DIR}/RNAseq.breakpoints_50bp.tsv"
fi

if [[ -z "${TARGET_V5_TSV}" || ! -f "${TARGET_V5_TSV}" ]]; then
    echo "[ERROR] TARGET_V5_TSV missing: ${TARGET_V5_TSV:-<unset>}" >&2
    echo "        Set TARGET_ANALYSIS_DIR=/path/to/Target/3.Analysis_out or TARGET_V5_TSV=/path/to/Target.v5.breakpoints_50bp.tsv" >&2
    exit 1
fi
if [[ -z "${RNA_TSV}" || ! -f "${RNA_TSV}" ]]; then
    echo "[ERROR] RNA_TSV missing: ${RNA_TSV:-<unset>}" >&2
    echo "        Set RNA_ANALYSIS_DIR=/path/to/RNAseq/2.Analysis_out or RNA_TSV=/path/to/RNAseq.breakpoints_50bp.tsv" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
RUN_TS="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${OUT_DIR}/run_compare_${RUN_TS}.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

echo "============================================================"
echo "Compare: Target vs RNA-seq Cross-platform Comparison"
echo "Start time         : $(date '+%F %T')"
echo "TARGET_V5_TSV      : ${TARGET_V5_TSV}"
echo "PRIMER_226_TSV     : ${PRIMER_226_TSV:-<none>}"
echo "PRIMER_SUMMARY_TSV : ${PRIMER_SUMMARY_TSV:-<none>}"
echo "RNA_TSV            : ${RNA_TSV}"
echo "OUT_DIR            : ${OUT_DIR}"
echo "============================================================"

compare_args=(
    --target "${TARGET_V5_TSV}"
    --rna "${RNA_TSV}"
    --out "${OUT_DIR}"
    --target-scope "${TARGET_SCOPE}"
    --tolerance "${TOLERANCE:-1}"
)
if [[ -n "${PRIMER_226_TSV}" && -f "${PRIMER_226_TSV}" ]]; then
    compare_args+=(--primer "${PRIMER_226_TSV}")
fi
if [[ -n "${PRIMER_SUMMARY_TSV}" && -f "${PRIMER_SUMMARY_TSV}" ]]; then
    compare_args+=(--primer-summary "${PRIMER_SUMMARY_TSV}")
fi

python3 "${SCRIPT_DIR}/compare_and_render.py" "${compare_args[@]}"

echo "============================================================"
echo "All done."
echo "HTML Report     : ${OUT_DIR}/index.html"
echo "Comparison MAIN : ${OUT_DIR}/Comparison.MAIN.tsv"
echo "  - v5 vs RNA   : ${OUT_DIR}/Comparison.v5_vs_RNA.MAIN.tsv"
echo "  - 226 vs RNA  : ${OUT_DIR}/Comparison.226_vs_RNA.MAIN.tsv"
echo "Comparison 50bp : ${OUT_DIR}/Comparison.50bp.tsv"
echo "Summary JSON    : ${OUT_DIR}/comparison_summary.json"
echo "============================================================"
