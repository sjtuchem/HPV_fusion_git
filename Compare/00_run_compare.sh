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

purify_input() {
    local directory="$1"
    if [[ -f "${directory}/Target.MAIN.umi_contamination.tsv" ]]; then
        printf '%s\n' "${directory}/Target.MAIN.umi_contamination.tsv"
    else
        printf '%s\n' "${directory}/Target.MAIN.purified.tsv"
    fi
}

compare_args=(--out "${OUT_DIR}" --tolerance "${TOLERANCE:-1}")
if [[ -n "${TARGET_PURIFIED_TSV:-}" ]]; then
    compare_args+=(--purified "${TARGET_PURIFIED_TSV}")
elif [[ -n "${TARGET_V5_TSV:-}" || -n "${TARGET_ANALYSIS_DIR:-}" ]]; then
    if [[ -z "${TARGET_V5_TSV:-}" ]]; then
        TARGET_V5_TSV="${TARGET_ANALYSIS_DIR}/Target.v5.breakpoints_50bp.tsv"
        if [[ -z "${PRIMER_226_TSV:-}" && -f "${TARGET_ANALYSIS_DIR}/HPV16_226.all.events.tsv" ]]; then
            PRIMER_226_TSV="${TARGET_ANALYSIS_DIR}/HPV16_226.all.events.tsv"
        fi
        if [[ -z "${PRIMER_SUMMARY_TSV:-}" && -f "${TARGET_ANALYSIS_DIR}/HPV16_226.sample_summary.tsv" ]]; then
            PRIMER_SUMMARY_TSV="${TARGET_ANALYSIS_DIR}/HPV16_226.sample_summary.tsv"
        fi
    fi
    compare_args+=(--target "${TARGET_V5_TSV}")
    if [[ -n "${PRIMER_226_TSV:-}" ]]; then
        compare_args+=(--primer "${PRIMER_226_TSV}")
    fi
    if [[ -n "${PRIMER_SUMMARY_TSV:-}" ]]; then
        compare_args+=(--primer-summary "${PRIMER_SUMMARY_TSV}")
    fi
else
    compare_args+=(--purified "$(purify_input "${TARGET_PURIFY_DIR:?Set TARGET_PURIFY_DIR or TARGET_PURIFIED_TSV}")")
fi

if [[ -n "${METHOD2_PURIFIED_TSV:-}" ]]; then
    compare_args+=(--right-purified "${METHOD2_PURIFIED_TSV}")
elif [[ -n "${METHOD2_PURIFY_DIR:-}" ]]; then
    compare_args+=(--right-purified "$(purify_input "${METHOD2_PURIFY_DIR}")")
else
    compare_args+=(--rna "${RNA_TSV:-${RNA_ANALYSIS_DIR}/RNAseq.breakpoints_50bp.tsv}")
    if [[ -n "${RNA_RESULT_DIR:-}" ]]; then
        compare_args+=(--rna-result-dir "${RNA_RESULT_DIR}")
    fi
fi
if [[ -n "${TARGET_PURIFY_PRIMER_TSV:-}" ]]; then
    compare_args+=(--purified-primer "${TARGET_PURIFY_PRIMER_TSV}")
fi
if [[ -n "${METHOD2_PURIFY_PRIMER_TSV:-}" ]]; then
    compare_args+=(--right-purified-primer "${METHOD2_PURIFY_PRIMER_TSV}")
fi
if [[ -n "${METHOD1_SAMPLES_TSV:-}" ]]; then
    compare_args+=(--method1-samples "${METHOD1_SAMPLES_TSV}")
fi
if [[ -n "${METHOD2_SAMPLES_TSV:-}" ]]; then
    compare_args+=(--method2-samples "${METHOD2_SAMPLES_TSV}")
fi
if [[ -n "${METHOD1_LABEL:-}" ]]; then
    compare_args+=(--method1-label "${METHOD1_LABEL}")
fi
if [[ -n "${METHOD2_LABEL:-}" ]]; then
    compare_args+=(--method2-label "${METHOD2_LABEL}")
fi
if [[ -n "${TARGET_SCOPE:-}" ]]; then
    compare_args+=(--target-scope "${TARGET_SCOPE}")
fi

mkdir -p "${OUT_DIR}"
RUN_TS="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${OUT_DIR}/run_compare_${RUN_TS}.log"
exec > >(tee -a "${LOG_FILE}") 2>&1

python3 "${SCRIPT_DIR}/compare_and_render.py" "${compare_args[@]}"

echo "Sample pairing  : ${OUT_DIR}/Comparison.sample_pairing.tsv"
echo "Comparison MAIN : ${OUT_DIR}/Comparison.MAIN.tsv"
echo "HTML Report     : ${OUT_DIR}/index.html"
