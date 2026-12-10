#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-${SCRIPT_DIR}/config.sh}"
if [[ ! -s "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config missing or empty: ${CONFIG_FILE}" >&2
    exit 1
fi
# shellcheck disable=SC1090
ENTRY_DIR="${SCRIPT_DIR}"
source "${CONFIG_FILE}"
SCRIPT_DIR="${ENTRY_DIR}"
source "${SCRIPT_DIR}/run_paths.sh"
if [[ "$#" -ne 1 && "$#" -ne 4 && "$#" -ne 6 ]]; then
    echo "Usage: bash 00_run_one_logged.sh SAMPLE MERGED_FASTQ RAW_R1_A RAW_R2_A [RAW_R1_B RAW_R2_B]" >&2
    exit 2
fi
SAMPLE_NAME="$1"
if [[ -z "${SAMPLE_NAME}" || "${SAMPLE_NAME}" == */* ]]; then
    echo "[ERROR] Unsafe sample name: ${SAMPLE_NAME}" >&2
    exit 2
fi

# Batch mode passes only the ASCII sample name through GNU parallel. This keeps
# Chinese filesystem paths out of GNU parallel's command template, which is
# required by older Perl/parallel builds that replace non-ASCII bytes with �.
if [[ "$#" -eq 1 ]]; then
    if [[ -z "${VALIDATED_JOBS_FILE:-}" || ! -s "${VALIDATED_JOBS_FILE}" ]]; then
        echo "[ERROR] VALIDATED_JOBS_FILE is required when only a sample name is supplied" >&2
        exit 2
    fi
    JOB_LINE="$(awk -F '\t' -v wanted="${SAMPLE_NAME}" '
        $1 == wanted { print; found=1; exit }
        END { if (!found) exit 1 }
    ' "${VALIDATED_JOBS_FILE}")" || {
        echo "[ERROR] Sample ${SAMPLE_NAME} is absent from ${VALIDATED_JOBS_FILE}" >&2
        exit 2
    }
    IFS=$'\t' read -r SAMPLE_NAME MERGED_FASTQ RAW_R1_A RAW_R2_A RAW_R1_B RAW_R2_B <<< "${JOB_LINE}"
    set -- "${SAMPLE_NAME}" "${MERGED_FASTQ}" "${RAW_R1_A}" "${RAW_R2_A}" "${RAW_R1_B}" "${RAW_R2_B}"
fi

check_result_root "${SAMPLE_NAME}"
SAMPLE_LOG_DIR="${RESULT_DIR}/${SAMPLE_NAME}/logs"
mkdir -p "${SAMPLE_LOG_DIR}"

REQUIRE_PAIRED_INPUT="${REQUIRE_PAIRED_INPUT:-1}"
if [[ "${REQUIRE_PAIRED_INPUT}" != "0" && "${REQUIRE_PAIRED_INPUT}" != "1" ]]; then
    echo "[ERROR] REQUIRE_PAIRED_INPUT must be 0 or 1: ${REQUIRE_PAIRED_INPUT}" >&2
    exit 2
fi

merged_input="$2"
primer_input=(--merged "$merged_input")
if [[ -n "${PAIRED_INPUT_ROOT}" ]]; then
    paired_dir="${PAIRED_INPUT_ROOT}/${SAMPLE_NAME}.paired_input"
    merged_input="${paired_dir}/${SAMPLE_NAME}.paired.fastq.gz"
    export PAIRED_PROVENANCE="${paired_dir}/${SAMPLE_NAME}.paired_provenance.tsv.gz"
elif [[ -z "${PAIRED_PROVENANCE:-}" ]]; then
    sibling_provenance="$(dirname "$merged_input")/${SAMPLE_NAME}.paired_provenance.tsv.gz"
    if [[ -s "${sibling_provenance}" ]]; then
        export PAIRED_PROVENANCE="${sibling_provenance}"
    fi
fi
if [[ "${REQUIRE_PAIRED_INPUT}" == "1" && -z "${PAIRED_PROVENANCE:-}" ]]; then
    echo "[ERROR] REQUIRE_PAIRED_INPUT=1 requires paired FASTQ (assembled + unassembled R1/R2) with ${SAMPLE_NAME}.paired_provenance.tsv.gz; set PAIRED_INPUT_ROOT, pass <sample>.paired.fastq.gz from 08_prepare_paired_input.py, or set REQUIRE_PAIRED_INPUT=0 for legacy input" >&2
    exit 2
fi
if [[ -n "${PAIRED_PROVENANCE:-}" ]]; then
    if [[ ! -s "$merged_input" || ! -s "${PAIRED_PROVENANCE}" ]]; then
        echo "[ERROR] Missing paired FASTQ or provenance for ${SAMPLE_NAME}" >&2
        exit 2
    fi
    primer_input=(--paired-fastq "$merged_input")
fi
raw_pairs=(--raw-pair A "$3" "$4")
if [[ "$#" -eq 6 && "$5" != "." ]]; then
    raw_pairs+=(--raw-pair B "$5" "$6")
fi

bash "${CODE_DIR}/01_run_one_sample.sh" "$1" "$merged_input" "${@:3}" \
    2>&1 | tee -a "${SAMPLE_LOG_DIR}/${SAMPLE_NAME}.pipeline.log"

primer_dir="${RESULT_DIR}/${SAMPLE_NAME}/hpv16_226"
mkdir -p "$primer_dir"
primer_manifest="${primer_dir}/hpv16_226.run_manifest.json"
primer_manifest_current="${primer_dir}/.hpv16_226.run_manifest.current.$$.json"
primer_complete="${primer_dir}/.hpv16_226.complete"

primer_manifest_args=(
    --sample "${SAMPLE_NAME}"
    --pipeline-version "${PIPELINE_VERSION}-hpv16_226"
    --input "merged_fastq=${merged_input}"
    --input "raw_r1_a=$3"
    --input "raw_r2_a=$4"
    --reference "hpv_ref=${HPV_REF}"
    --reference "star_genome=${STAR_INDEX}/Genome"
    --reference "star_sa=${STAR_INDEX}/SA"
    --reference "star_saindex=${STAR_INDEX}/SAindex"
    --script "06_run_primer_anchored.py=${CODE_DIR}/06_run_primer_anchored.py"
    --script "primer_panel.py=${CODE_DIR}/primer_panel.py"
    --script "primer_anchors.tsv=${CODE_DIR}/primer_anchors.tsv"
    --script "fragment_umi.py=${CODE_DIR}/fragment_umi.py"
    --script "fusion_common.py=${CODE_DIR}/fusion_common.py"
    --parameter "min_human_exact=${PRIMER_226_MIN_HUMAN_EXACT}"
    --parameter "primer_input_mode=${primer_input[0]}"
)
if [[ "$#" -eq 6 && "$5" != "." ]]; then
    primer_manifest_args+=(--input "raw_r1_b=$5" --input "raw_r2_b=$6")
fi
if [[ -s "${STAR_INDEX}/genomeParameters.txt" ]]; then
    primer_manifest_args+=(--checksum-reference "star_genome_parameters=${STAR_INDEX}/genomeParameters.txt")
fi
primer_signature="$(python3 "${CODE_DIR}/00_build_run_manifest.py" \
    "${primer_manifest_args[@]}" --output "${primer_manifest_current}")"
primer_prev_complete=""
if [[ -s "${primer_complete}" ]]; then
    primer_prev_complete="$(sed -n 's/^signature=//p' "${primer_complete}" | head -n 1)"
fi

primer_outputs_ready() {
    [[ -s "${primer_dir}/fusion_events.primer_anchored.tsv" &&
       -s "${primer_dir}/fusion_evidence.primer_anchored.tsv.gz" &&
       -s "${primer_dir}/fusion_summary.primer_anchored.json" ]] || return 1
    gzip -t "${primer_dir}/fusion_evidence.primer_anchored.tsv.gz" >/dev/null 2>&1 || return 1
    python3 -c 'import json,sys; json.load(open(sys.argv[1], encoding="utf-8"))' \
        "${primer_dir}/fusion_summary.primer_anchored.json" >/dev/null 2>&1 || return 1
}

if [[ "${FORCE:-0}" != "1" && -n "${primer_prev_complete}" && \
      "${primer_prev_complete}" == "${primer_signature}" ]] && primer_outputs_ready; then
    rm -f "${primer_manifest_current}"
    echo "[SKIP HPV16:226] ${SAMPLE_NAME}: validated HPV16:226 results already exist and signature matches"
    echo "[HPV16:226 DONE] ${primer_dir}/fusion_events.primer_anchored.tsv"
    exit 0
fi

rm -f "${primer_complete}"
stage="$(mktemp -d "${primer_dir}/.stage.XXXXXXXX")"
trap 'rm -rf -- "$stage" "$primer_manifest_current"' EXIT
echo "[HPV16:226] Searching raw mates and the supplied assembled input"
python3 "${CODE_DIR}/06_run_primer_anchored.py" \
    --sample "${SAMPLE_NAME}" --hpv-reference "${HPV_REF}" --star-index "${STAR_INDEX}" \
    --threads "${THREADS_PER_SAMPLE}" --min-human-exact "${PRIMER_226_MIN_HUMAN_EXACT}" \
    "${raw_pairs[@]}" "${primer_input[@]}" --out-dir "${stage}/result" \
    2>&1 | tee -a "${SAMPLE_LOG_DIR}/${SAMPLE_NAME}.hpv16_226.log"
for output in fusion_events.primer_anchored.tsv fusion_evidence.primer_anchored.tsv.gz fusion_summary.primer_anchored.json; do
    mv "${stage}/result/${output}" "${primer_dir}/${output}"
done
if [[ -d "${stage}/result/star_work" ]]; then
    rm -rf "${primer_dir}/star_work"
    mv "${stage}/result/star_work" "${primer_dir}/star_work"
fi
mv "${primer_manifest_current}" "${primer_manifest}"
primer_complete_tmp="${primer_complete}.tmp.$$"
{
    printf 'status=PASS\n'
    printf 'signature=%s\n' "${primer_signature}"
    printf 'completed_at=%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')"
} > "${primer_complete_tmp}"
mv "${primer_complete_tmp}" "${primer_complete}"
echo "[HPV16:226 DONE] ${primer_dir}/fusion_events.primer_anchored.tsv"
