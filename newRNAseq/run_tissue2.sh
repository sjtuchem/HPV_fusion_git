#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CONFIG_FILE="${CONFIG_FILE:-${script_dir}/config.sh}"
source "${CONFIG_FILE}"

if [[ "$#" -gt 1 || ( "$#" -eq 1 && "$1" != --check ) ]]; then
    echo "Usage: bash run_tissue2.sh [--check]" >&2
    exit 2
fi

sample="${TISSUE2_SAMPLE:-Tissue2_RNAseq}"
if [[ -n "${TISSUE2_FASTQ:-}" ]]; then
    fastq="${TISSUE2_FASTQ}"
else
    fastq="$(awk -F '\t' '$1 == "2" {sub(/\r$/, "", $2); print $2; count++}
        END {if (count != 1) exit 1}' "${SAMPLE_LIST}")" || {
        echo "[ERROR] Need one sample 2 in ${SAMPLE_LIST}, or supply TISSUE2_FASTQ" >&2
        exit 1
    }
fi

printf 'Sample: %s\nMerged FASTQ: %s\nResults: %s\n' "${sample}" "${fastq}" "${RESULT_DIR}/${sample}"
for program in python3 bwa STAR samtools gzip; do
    if ! command -v "${program}"; then
        echo "[ERROR] Required command not found: ${program}" >&2
        exit 1
    fi
done
for file in "${fastq}" "${HPV_TYPE_MAP}" "${HPV_REF}" "${HPV_REF}".{amb,ann,bwt,pac,sa} \
    "${STAR_INDEX}"/{Genome,SA,SAindex} "${GENE_BED}"; do
    if [[ ! -r "${file}" || ! -s "${file}" ]]; then
        echo "[ERROR] File missing, empty or unreadable: ${file}" >&2
        exit 1
    fi
done
if [[ "${1:-}" == --check ]]; then
    echo "[PASS] Tools and readable input paths found. No analysis was started."
    exit 0
fi

exec bash "${CODE_DIR}/00_run_one_logged.sh" "${sample}" "${fastq}"
