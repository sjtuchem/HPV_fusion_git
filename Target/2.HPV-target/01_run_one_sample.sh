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

# Permit existing local overrides that predate these options.
HPV_ALIGNMENT_MODE="${HPV_ALIGNMENT_MODE:-all_qualified}"
HPV_MAX_AS_DELTA="${HPV_MAX_AS_DELTA:-5}"
HPV_MAPQ_FILTER_MODE="${HPV_MAPQ_FILTER_MODE:-annotate}"
MIN_HPV_MAPQ="${MIN_HPV_MAPQ:-0}"
STRICT_HPV_MIN_MAPQ="${STRICT_HPV_MIN_MAPQ:-20}"

ALIGNMENT_LENGTH_MODE="${ALIGNMENT_LENGTH_MODE:-exact_match}"
HPV_MIN_IDENTITY="${HPV_MIN_IDENTITY:-0.98}"
HUMAN_MIN_IDENTITY="${HUMAN_MIN_IDENTITY:-0.98}"
ENABLE_JUNCTION_ANCHOR_FILTER="${ENABLE_JUNCTION_ANCHOR_FILTER:-0}"
MIN_JUNCTION_EXACT_ANCHOR="${MIN_JUNCTION_EXACT_ANCHOR:-10}"
QUALITY_ARGS=(
    --alignment-length-mode "${ALIGNMENT_LENGTH_MODE}"
    --hpv-min-identity "${HPV_MIN_IDENTITY}"
    --human-min-identity "${HUMAN_MIN_IDENTITY}"
    --enable-junction-anchor-filter "${ENABLE_JUNCTION_ANCHOR_FILTER}"
    --min-junction-exact-anchor "${MIN_JUNCTION_EXACT_ANCHOR}"
)

# Preserve the 60-bp default. "auto" derives the candidate length from the
# lowest configured two-arm length threshold.
if [[ "${RESCUE_MIN_TRIMMED_LENGTH}" == auto ]]; then
    RESCUE_MIN_TRIMMED_LENGTH="$(python3 -c 'import sys; print(2 * min(int(t) for t in sys.argv[1].split(",") if t.strip()))' "${THRESHOLDS}")"
fi
if ! [[ "${RESCUE_MIN_TRIMMED_LENGTH}" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] RESCUE_MIN_TRIMMED_LENGTH must be auto or a positive integer" >&2
    exit 2
fi

case "${ALIGNMENT_LENGTH_MODE}" in
    legacy_aligned|exact_match) ;;
    *) echo "[ERROR] Invalid ALIGNMENT_LENGTH_MODE: ${ALIGNMENT_LENGTH_MODE}" >&2; exit 2 ;;
esac
if [[ "${ENABLE_JUNCTION_ANCHOR_FILTER}" != 0 && "${ENABLE_JUNCTION_ANCHOR_FILTER}" != 1 ]]; then
    echo "[ERROR] ENABLE_JUNCTION_ANCHOR_FILTER must be 0 or 1" >&2
    exit 2
fi
case "${HPV_ALIGNMENT_MODE}" in
    all_qualified|best_score_ties|near_best|legacy_primary_only) ;;
    *) echo "[ERROR] Invalid HPV_ALIGNMENT_MODE: ${HPV_ALIGNMENT_MODE}" >&2; exit 2 ;;
esac
case "${HPV_MAPQ_FILTER_MODE}" in
    annotate|strict) ;;
    *) echo "[ERROR] Invalid HPV_MAPQ_FILTER_MODE: ${HPV_MAPQ_FILTER_MODE}" >&2; exit 2 ;;
esac
for value in "${HPV_MAX_AS_DELTA}" "${MIN_HPV_MAPQ}" "${STRICT_HPV_MIN_MAPQ}"; do
    if ! [[ "${value}" =~ ^[0-9]+$ ]]; then
        echo "[ERROR] HPV AS delta and MAPQ thresholds must be nonnegative integers" >&2
        exit 2
    fi
done

if [[ "${VERIFY_RAW_MD5}" != "auto" && "${VERIFY_RAW_MD5}" != "0" && "${VERIFY_RAW_MD5}" != "1" ]]; then
    echo "[ERROR] VERIFY_RAW_MD5 must be auto, 0 or 1: ${VERIFY_RAW_MD5}" >&2
    exit 2
fi
if [[ "${FORCE}" != "0" && "${FORCE}" != "1" ]]; then
    echo "[ERROR] FORCE must be 0 or 1: ${FORCE}" >&2
    exit 2
fi
if [[ "${REQUIRE_UMI}" != "0" && "${REQUIRE_UMI}" != "1" ]]; then
    echo "[ERROR] REQUIRE_UMI must be 0 or 1: ${REQUIRE_UMI}" >&2
    exit 2
fi
REQUIRE_PAIRED_INPUT="${REQUIRE_PAIRED_INPUT:-1}"
if [[ "${REQUIRE_PAIRED_INPUT}" != "0" && "${REQUIRE_PAIRED_INPUT}" != "1" ]]; then
    echo "[ERROR] REQUIRE_PAIRED_INPUT must be 0 or 1: ${REQUIRE_PAIRED_INPUT}" >&2
    exit 2
fi

if [[ "$#" -ne 4 && "$#" -ne 6 ]]; then
    echo "Usage: bash 01_run_one_sample.sh SAMPLE MERGED_FASTQ RAW_R1_A RAW_R2_A [RAW_R1_B RAW_R2_B]" >&2
    exit 2
fi
SAMPLE="$1"
MERGED_FASTQ="$2"
R1_A="$3"
R2_A="$4"
R1_B="${5:-}"
R2_B="${6:-}"
[[ "${R1_B}" == "." ]] && R1_B=""
[[ "${R2_B}" == "." ]] && R2_B=""
if [[ -z "${SAMPLE}" || "${SAMPLE}" == "." || "${SAMPLE}" == ".." || "${SAMPLE}" == */* ]]; then
    echo "[ERROR] Unsafe sample name: ${SAMPLE}" >&2
    exit 2
fi
if { [[ -z "${R1_B}" ]] && [[ -n "${R2_B}" ]]; } || \
   { [[ -n "${R1_B}" ]] && [[ -z "${R2_B}" ]]; }; then
    echo "[ERROR] RAW_R1_B and RAW_R2_B must both be supplied or both be omitted" >&2
    exit 2
fi
if [[ "${REQUIRE_UMI}" == "1" && -z "${R1_B}" ]]; then
    echo "[ERROR] This targeted UMI release requires both raw tube A and raw tube B" >&2
    exit 2
fi

HPV_CIRCULAR_MANIFEST="${HPV_CIRCULAR_MANIFEST:-}"
HPV_ROTATE_REFERENCE="${HPV_ROTATE_REFERENCE:-1}"
if [[ "${HPV_ROTATE_REFERENCE}" != 0 && "${HPV_ROTATE_REFERENCE}" != 1 ]]; then
    echo "[ERROR] HPV_ROTATE_REFERENCE must be 0 or 1" >&2
    exit 2
fi
HPV_CIRCULAR_ARGS=()
if [[ -n "${HPV_CIRCULAR_MANIFEST}" ]]; then
    python3 -c 'import hashlib,json,sys; data=json.load(open(sys.argv[1])); actual=hashlib.sha256(open(sys.argv[2],"rb").read()).hexdigest(); sys.exit(0 if actual==data["padded_sha256"] else "[ERROR] Padded HPV FASTA checksum mismatch")' "${HPV_CIRCULAR_MANIFEST}" "${HPV_REF}"
    HPV_CIRCULAR_ARGS+=(--circular-reference-manifest "${HPV_CIRCULAR_MANIFEST}")
    HPV_ROTATE_REFERENCE=0
elif [[ "${HPV_ROTATE_REFERENCE}" == 1 ]]; then
    HPV_CIRCULAR_ARGS+=(--rotated-first)
fi
PAIRED_PROVENANCE="${PAIRED_PROVENANCE:-}"
if [[ -z "${PAIRED_PROVENANCE}" ]]; then
    sibling_provenance="$(dirname "${MERGED_FASTQ}")/${SAMPLE}.paired_provenance.tsv.gz"
    if [[ -s "${sibling_provenance}" ]]; then
        PAIRED_PROVENANCE="${sibling_provenance}"
    fi
fi
if [[ "${REQUIRE_PAIRED_INPUT}" == "1" && -z "${PAIRED_PROVENANCE}" ]]; then
    echo "[ERROR] REQUIRE_PAIRED_INPUT=1 requires paired FASTQ (assembled + unassembled R1/R2) with ${SAMPLE}.paired_provenance.tsv.gz from 08_prepare_paired_input.py (set REQUIRE_PAIRED_INPUT=0 for legacy input)" >&2
    exit 2
fi
if [[ -n "${PAIRED_PROVENANCE}" && ! -s "${PAIRED_PROVENANCE}" ]]; then
    echo "[ERROR] Missing paired provenance: ${PAIRED_PROVENANCE}" >&2
    exit 2
fi
check_result_root "${SAMPLE}"
printf '[CODE] %s\n[RESULT] %s\n[SAMPLE LIST] %s\n[HPV REF] %s\n[HPV TYPE MAP] %s\n[STAR INDEX] %s\n[GENE ANNOTATION] %s\n' \
    "${CODE_DIR}" "${RESULT_DIR}" "${SAMPLE_LIST}" "${HPV_REF}" "${HPV_TYPE_MAP}" "${STAR_INDEX}" "${GENE_BED}"
CODE_COMMIT=unavailable
if [[ -e "${CODE_DIR}/.git" ]] && command -v git >/dev/null 2>&1; then
    CODE_COMMIT="$(git -C "${CODE_DIR}" rev-parse HEAD 2>/dev/null || printf unavailable)"
fi
THREADS="${THREADS_PER_SAMPLE}"
SAMPLE_ROOT="${RESULT_DIR}/${SAMPLE}"
WORK_DIR="${SAMPLE_ROOT}/work"
FINAL_DIR="${SAMPLE_ROOT}/final"
AUDIT_DIR="${SAMPLE_ROOT}/audit"
LOG_DIR="${SAMPLE_ROOT}/logs"
STATE_DIR="${LOG_DIR}/state"
case "${ENABLE_TECHNICAL_RESCUE}" in
    1) RESCUE_TIMING="before_alignment"; CALL_DIR="${AUDIT_DIR}/early_trim" ;;
    0) RESCUE_TIMING="disabled"; CALL_DIR="${AUDIT_DIR}/strict" ;;
    *) echo "[ERROR] ENABLE_TECHNICAL_RESCUE must be 0 or 1" >&2; exit 2 ;;
esac
EARLY_FASTA="${WORK_DIR}/${SAMPLE}.analysis_sequences.fa"
EARLY_METADATA="${WORK_DIR}/${SAMPLE}.analysis_sequences.tsv.gz"
EARLY_MEMBERS="${WORK_DIR}/${SAMPLE}.analysis_sequence_members.tsv.gz"
EARLY_MAP="${WORK_DIR}/${SAMPLE}.early_trim_map.tsv"
EARLY_SUMMARY="${WORK_DIR}/${SAMPLE}.early_trim_summary.json"
CALL_EVIDENCE="${CALL_DIR}/${SAMPLE}.fusion_evidence.tsv.gz"
mkdir -p \
    "${WORK_DIR}" "${FINAL_DIR}" "${AUDIT_DIR}" "${LOG_DIR}" "${STATE_DIR}" \
    "${WORK_DIR}/star" "${CALL_DIR}"

if command -v flock >/dev/null 2>&1; then
    exec 9> "${SAMPLE_ROOT}/.pipeline.lock"
    if ! flock -n 9; then
        echo "[ERROR] Sample ${SAMPLE} is already running (lock: ${SAMPLE_ROOT}/.pipeline.lock)" >&2
        exit 1
    fi
fi

TIMING_FILE="${LOG_DIR}/${SAMPLE}.runtime_metrics.tsv"
RUN_CONFIG_FILE="${LOG_DIR}/${SAMPLE}.run_config.txt"
RUN_MANIFEST="${LOG_DIR}/${SAMPLE}.run_manifest.json"
CURRENT_MANIFEST="${LOG_DIR}/.${SAMPLE}.run_manifest.current.$$.json"
COMPLETION_FILE="${LOG_DIR}/${SAMPLE}.complete"
FINAL_EVENTS="${FINAL_DIR}/${SAMPLE}.fusion_events.final.tsv"
FINAL_SUMMARY="${FINAL_DIR}/${SAMPLE}.fusion_summary.final.json"

record_timing() {
    local stage_name="$1"
    local stage_status="$2"
    local stage_start="$3"
    local stage_end
    stage_end="$(date +%s)"
    printf '%s\t%s\t%d\n' "${stage_name}" "${stage_status}" "$((stage_end - stage_start))" >> "${TIMING_FILE}"
}

stage_ready() {
    local marker="$1"
    shift
    [[ "${FORCE}" != "1" && -f "${marker}" ]] || return 1
    local value
    for value in "$@"; do
        [[ -s "${value}" ]] || return 1
    done
}

mark_complete() {
    local marker="$1"
    printf 'completed_at=%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')" > "${marker}"
}

strict_outputs_ready() {
    [[ "${HPV_MAPQ_FILTER_MODE}" == strict ]] || return 0
    local -a strict_thresholds
    local threshold
    IFS=',' read -r -a strict_thresholds <<< "${THRESHOLDS}"
    for threshold in "${strict_thresholds[@]}"; do
        threshold="${threshold//[[:space:]]/}"
        [[ -n "${threshold}" ]] || continue
        [[ "${threshold}" =~ ^[0-9]+$ ]] || return 1
        [[ -s "${FINAL_DIR}/${SAMPLE}.fusion_events.hpv_mapq_strict_$((10#${threshold}))bp.tsv" ]] || return 1
    done
}

length_reports_ready() {
    local report
    for report in legacy_aligned exact_match length_method_comparison hpv_grouped.legacy_aligned hpv_grouped.exact_match; do
        [[ -s "${FINAL_DIR}/${SAMPLE}.fusion_events.${report}.tsv" ]] || return 1
    done
}

final_ready() {
    local required
    local final_outputs=(
        "${FINAL_DIR}/${SAMPLE}.fusion_events.final.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.hpv_specific.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.hpv_grouped.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_event_original_support.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.hpv_rescue_alignment_changes.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.main.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.candidate.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.review.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_loci.final.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_loci.main.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_loci.candidate.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_loci.review.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_evidence.final.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_unique_sequences.final.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_sequence_members.final.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.exact.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.final.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.corrected.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_filter_summary.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_summary.final.json"
        "${LOG_DIR}/11_validate_results.log"
    )
    strict_outputs_ready && length_reports_ready || return 1
    if [[ "${ENABLE_TECHNICAL_RESCUE}" == 1 ]]; then
        [[ -f "${EARLY_FASTA}" && -s "${EARLY_METADATA}" && -s "${EARLY_MEMBERS}" &&
           -s "${EARLY_MAP}" && -s "${EARLY_SUMMARY}" && -s "${CALL_EVIDENCE}" ]] || return 1
    fi
    for required in "${final_outputs[@]}"; do
        [[ -s "${required}" ]] || return 1
    done
    grep -q '"status": "PASS"' "${LOG_DIR}/11_validate_results.log"
}

for command_name in python3; do
    command -v "${command_name}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${command_name}" >&2
        exit 1
    }
done

required_files=(
    "${CODE_DIR}/00_build_run_manifest.py"
    "${CODE_DIR}/00_verify_md5.py"
    "${CODE_DIR}/00_validate_umi_summary.py"
    "${CODE_DIR}/fragment_umi.py"
    "${CODE_DIR}/fusion_common.py"
    "${CODE_DIR}/hpv_multialign.py"
    "${CODE_DIR}/01_prepare_unique_sequences.py"
    "${CODE_DIR}/02_select_hpv_candidates.py"
    "${CODE_DIR}/02_rotate_hpv_reference.py"
    "${CODE_DIR}/03_call_and_aggregate_fusions.py"
    "${CODE_DIR}/04_prepare_technical_rescue.py"
    "${CODE_DIR}/junction_display.py" \
    "${CODE_DIR}/05_finalize_fusion_results.py"
    "${CODE_DIR}/98_validate_results.py"
    "${MERGED_FASTQ}" "${R1_A}" "${R2_A}"
    "${HPV_REF}" "${GENE_BED}" "${HPV_TYPE_MAP}"
)
if [[ -n "${R1_B}" ]]; then
    required_files+=("${R1_B}" "${R2_B}")
fi
for required_file in "${required_files[@]}"; do
    if [[ ! -s "${required_file}" ]]; then
        echo "[ERROR] Required file missing or empty: ${required_file}" >&2
        exit 1
    fi
done

manifest_args=(
    --sample "${SAMPLE}" --pipeline-version "${PIPELINE_VERSION}" --git-commit "${CODE_COMMIT}"
    --parameter "threads=${THREADS}" --parameter "verify_raw_md5=${VERIFY_RAW_MD5}"
    --checksum-reference "hpv_fasta=${HPV_REF}"
    --input "merged_fastq=${MERGED_FASTQ}"
    --input "raw_r1_a=${R1_A}" --input "raw_r2_a=${R2_A}"
    --reference "hpv_ref=${HPV_REF}"
    --reference "gene_bed=${GENE_BED}"
    --reference "hpv_type_map=${HPV_TYPE_MAP}"
    --parameter "prefilter_min_hpv=${PREFILTER_MIN_HPV}"
    --parameter "prefilter_min_flank=${PREFILTER_MIN_FLANK}"
    --parameter "thresholds=${THRESHOLDS}"
    --parameter "primary_threshold=${PRIMARY_THRESHOLD}"
    --parameter "min_human_mapq=${MIN_HUMAN_MAPQ}"
    --parameter "min_hpv_mapq=${MIN_HPV_MAPQ}"
    --parameter "alignment_length_mode=${ALIGNMENT_LENGTH_MODE}"
    --parameter "hpv_min_identity=${HPV_MIN_IDENTITY}"
    --parameter "human_min_identity=${HUMAN_MIN_IDENTITY}"
    --parameter "enable_junction_anchor_filter=${ENABLE_JUNCTION_ANCHOR_FILTER}"
    --parameter "min_junction_exact_anchor=${MIN_JUNCTION_EXACT_ANCHOR}"
    --parameter "strict_hpv_min_mapq=${STRICT_HPV_MIN_MAPQ}"
    --parameter "hpv_alignment_mode=${HPV_ALIGNMENT_MODE}"
    --parameter "hpv_rotate_reference=${HPV_ROTATE_REFERENCE}"
    --parameter "hpv_max_as_delta=${HPV_MAX_AS_DELTA}"
    --parameter "hpv_mapq_filter_mode=${HPV_MAPQ_FILTER_MODE}"
    --parameter "max_junction_gap=${MAX_JUNCTION_GAP}"
    --parameter "full_human_fraction=${FULL_HUMAN_FRACTION}"
    --parameter "max_missing_raw_id_rate=${MAX_MISSING_RAW_ID_RATE}"
    --parameter "main_min_raw_reads=${MAIN_MIN_RAW_READS}"
    --parameter "main_min_umi_families=${MAIN_MIN_UMI_FAMILIES}"
    --parameter "candidate_min_raw_reads=${CANDIDATE_MIN_RAW_READS}"
    --parameter "candidate_min_umi_families=${CANDIDATE_MIN_UMI_FAMILIES}"
    --parameter "enable_technical_rescue=${ENABLE_TECHNICAL_RESCUE}"
    --parameter "rescue_timing=${RESCUE_TIMING}"
    --parameter "rescue_terminal_slack=${RESCUE_TERMINAL_SLACK}"
    --parameter "rescue_min_trimmed_length=${RESCUE_MIN_TRIMMED_LENGTH}"
    --parameter "locus_human_window=${LOCUS_HUMAN_WINDOW}"
    --parameter "locus_hpv_window=${LOCUS_HPV_WINDOW}"
    --parameter "umi_correction_distance=${UMI_CORRECTION_DISTANCE}"
    --parameter "require_umi=${REQUIRE_UMI}"
    --parameter "require_paired_input=${REQUIRE_PAIRED_INPUT}"
)
if [[ -n "${HPV_CIRCULAR_MANIFEST}" ]]; then
    manifest_args+=(--checksum-reference "hpv_circular_manifest=${HPV_CIRCULAR_MANIFEST}")
fi
if [[ -n "${PAIRED_PROVENANCE}" ]]; then
    manifest_args+=(--input "paired_provenance=${PAIRED_PROVENANCE}")
fi
if [[ -n "${R1_B}" ]]; then
    manifest_args+=(--input "raw_r1_b=${R1_B}" --input "raw_r2_b=${R2_B}")
fi
for reference_file in \
    "${HPV_REF}.amb" "${HPV_REF}.ann" "${HPV_REF}.bwt" "${HPV_REF}.pac" "${HPV_REF}.sa" \
    "${STAR_INDEX}/Genome" "${STAR_INDEX}/SA" "${STAR_INDEX}/SAindex"; do
    manifest_args+=(--reference "reference_$(basename "${reference_file}")=${reference_file}")
done
if [[ -s "${STAR_INDEX}/genomeParameters.txt" ]]; then
    manifest_args+=(--checksum-reference "star_genome_parameters=${STAR_INDEX}/genomeParameters.txt")
fi
for script_file in \
    "${CONFIG_FILE}" "${CODE_DIR}/run_paths.sh" "${CODE_DIR}/00_guard_result_root.py" "${CODE_DIR}/full_human.py" \
    "${CODE_DIR}/00_build_run_manifest.py" "${CODE_DIR}/00_verify_md5.py" \
    "${CODE_DIR}/00_validate_umi_summary.py" "${CODE_DIR}/fragment_umi.py" "${CODE_DIR}/fusion_common.py" "${CODE_DIR}/hpv_multialign.py" \
    "${CODE_DIR}/01_prepare_unique_sequences.py" "${CODE_DIR}/02_select_hpv_candidates.py" \
    "${CODE_DIR}/02_rotate_hpv_reference.py" \
    "${CODE_DIR}/03_call_and_aggregate_fusions.py" "${CODE_DIR}/04_prepare_technical_rescue.py" \
    "${CODE_DIR}/junction_display.py" \
    "${CODE_DIR}/05_finalize_fusion_results.py" "${CODE_DIR}/98_validate_results.py" \
    "${CODE_DIR}/01_run_one_sample.sh"; do
    manifest_args+=(--script "$(basename "${script_file}")=${script_file}")
done
CURRENT_SIGNATURE="$(python3 "${CODE_DIR}/00_build_run_manifest.py" \
    "${manifest_args[@]}" --output "${CURRENT_MANIFEST}")"

PREVIOUS_SIGNATURE=""
if [[ -s "${RUN_MANIFEST}" ]]; then
    PREVIOUS_SIGNATURE="$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["signature"])' "${RUN_MANIFEST}")"
fi
COMPLETE_SIGNATURE=""
if [[ -s "${COMPLETION_FILE}" ]]; then
    COMPLETE_SIGNATURE="$(sed -n 's/^signature=//p' "${COMPLETION_FILE}" | head -n 1)"
fi
if [[ "${FORCE}" != "1" && -n "${COMPLETE_SIGNATURE}" && \
      "${COMPLETE_SIGNATURE}" == "${CURRENT_SIGNATURE}" ]] && final_ready; then
    rm -f "${CURRENT_MANIFEST}"
    echo "[SKIP COMPLETE] ${SAMPLE}: validated results already exist and the run signature matches"
    echo "[FINAL] ${FINAL_DIR}"
    exit 0
fi
if [[ "${FORCE}" != "1" && -n "${PREVIOUS_SIGNATURE}" && \
      "${PREVIOUS_SIGNATURE}" != "${CURRENT_SIGNATURE}" ]]; then
    rm -f "${CURRENT_MANIFEST}"
    echo "[ERROR] Existing ${SAMPLE} intermediates were created from different inputs, code, references, or thresholds." >&2
    echo "[ERROR] Use a new sample name/result directory, or rerun intentionally with FORCE=1." >&2
    exit 1
fi
mv "${CURRENT_MANIFEST}" "${RUN_MANIFEST}"
rm -f "${COMPLETION_FILE}"

for command_name in bwa STAR samtools gzip; do
    command -v "${command_name}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${command_name}" >&2
        exit 1
    }
done
for bwa_suffix in amb ann bwt pac sa; do
    if [[ ! -s "${HPV_REF}.${bwa_suffix}" ]]; then
        echo "[ERROR] BWA index file missing: ${HPV_REF}.${bwa_suffix}" >&2
        exit 1
    fi
done
for star_file in Genome SA SAindex; do
    if [[ ! -s "${STAR_INDEX}/${star_file}" ]]; then
        echo "[ERROR] STAR index file missing: ${STAR_INDEX}/${star_file}" >&2
        exit 1
    fi
done

BWA_VERSION="$({ bwa 2>&1 || true; } | awk '/^Version:/ && !found {print $2; found=1}')"
BWA_VERSION="${BWA_VERSION:-unreported}"
PIPELINE_START_EPOCH="$(date +%s)"
printf 'stage\tstatus\tduration_seconds\n' > "${TIMING_FILE}"
cat > "${RUN_CONFIG_FILE}" <<EOF
pipeline=HPV-human fusion batch supplied-merged run
pipeline_version=${PIPELINE_VERSION}
git_commit=${CODE_COMMIT}
started_at=$(date '+%Y-%m-%dT%H:%M:%S%z')
config_file=${CONFIG_FILE}
sample=${SAMPLE}
merged_fastq=${MERGED_FASTQ}
r1_a=${R1_A}
r2_a=${R2_A}
r1_b=${R1_B}
r2_b=${R2_B}
hpv_ref=${HPV_REF}
hpv_rotate_reference=${HPV_ROTATE_REFERENCE}
star_index=${STAR_INDEX}
gene_bed=${GENE_BED}
hpv_type_map=${HPV_TYPE_MAP}
threads=${THREADS}
thresholds=${THRESHOLDS}
bwa_version=${BWA_VERSION}
bwa_args=mem -a -Y -t ${THREADS}
hpv_alignment_mode=${HPV_ALIGNMENT_MODE}
hpv_max_as_delta=${HPV_MAX_AS_DELTA}
hpv_mapq_filter_mode=${HPV_MAPQ_FILTER_MODE}
min_hpv_mapq=${MIN_HPV_MAPQ}
strict_hpv_min_mapq=${STRICT_HPV_MIN_MAPQ}
rescue_timing=${RESCUE_TIMING}
rescue_terminal_slack=${RESCUE_TERMINAL_SLACK}
rescue_min_trimmed_length=${RESCUE_MIN_TRIMMED_LENGTH}
alignment_length_mode=${ALIGNMENT_LENGTH_MODE}
hpv_min_identity=${HPV_MIN_IDENTITY}
human_min_identity=${HUMAN_MIN_IDENTITY}
enable_junction_anchor_filter=${ENABLE_JUNCTION_ANCHOR_FILTER}
min_junction_exact_anchor=${MIN_JUNCTION_EXACT_ANCHOR}
primary_threshold=${PRIMARY_THRESHOLD}
force=${FORCE}
require_umi=${REQUIRE_UMI}
require_paired_input=${REQUIRE_PAIRED_INPUT}
EOF

echo "============================================================"
echo "[PIPELINE]     HPV-human fusion supplied-merged run ${PIPELINE_VERSION}"
echo "[SAMPLE]       ${SAMPLE}"
echo "[MERGED FASTQ] ${MERGED_FASTQ} (supplied input; no merge is performed)"
echo "[RAW A]        ${R1_A} | ${R2_A}"
echo "[RAW B]        ${R1_B:-.} | ${R2_B:-.}"
echo "[FINAL]        ${FINAL_DIR}"
echo "[REUSE POLICY] current formal result directory only"
echo "============================================================"

STEP_START="$(date +%s)"
INPUT_MARKER="${STATE_DIR}/01_input_validation.done"
raw_fastqs=("${R1_A}" "${R2_A}")
if [[ -n "${R1_B}" ]]; then
    raw_fastqs+=("${R1_B}" "${R2_B}")
fi
if stage_ready "${INPUT_MARKER}" "${MERGED_FASTQ}" "${raw_fastqs[@]}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 1/8] Input FASTQ validation already passed"
else
    STEP_STATUS="RUN"
    rm -f "${INPUT_MARKER}"
    echo "[STEP 1/8] Validate supplied merged FASTQ and corresponding raw FASTQ"
    gzip -t "${MERGED_FASTQ}"
    gzip -t "${raw_fastqs[@]}"
    if [[ "${VERIFY_RAW_MD5}" != "0" ]]; then
        md5_args=()
        missing_md5=0
        for raw_fastq in "${raw_fastqs[@]}"; do
            md5_file=""
            for candidate in "${raw_fastq}.md5" "${raw_fastq}.md5sum" "$(dirname "${raw_fastq}")/MD5.txt"; do
                if [[ -s "${candidate}" ]]; then
                    md5_file="${candidate}"
                    break
                fi
            done
            if [[ -n "${md5_file}" ]]; then
                md5_args+=(--pair "${raw_fastq}" "${md5_file}")
            else
                missing_md5=$((missing_md5 + 1))
                echo "[WARN] No MD5 sidecar/MD5.txt found for ${raw_fastq}; gzip integrity was checked"
            fi
        done
        if [[ "${VERIFY_RAW_MD5}" == "1" && "${missing_md5}" -gt 0 ]]; then
            echo "[ERROR] VERIFY_RAW_MD5=1 but ${missing_md5} raw FASTQ files have no MD5 entry" >&2
            exit 1
        fi
        if [[ "${#md5_args[@]}" -gt 0 ]]; then
            python3 "${CODE_DIR}/00_verify_md5.py" "${md5_args[@]}" \
                | tee "${LOG_DIR}/01_raw_md5.json"
        else
            printf '{"status":"UNAVAILABLE","reason":"no MD5 sidecars; gzip integrity PASS"}\n' \
                > "${LOG_DIR}/01_raw_md5.json"
        fi
    else
        printf '{"status":"DISABLED","reason":"VERIFY_RAW_MD5=0"}\n' \
            > "${LOG_DIR}/01_raw_md5.json"
    fi
    mark_complete "${INPUT_MARKER}"
fi
record_timing "01_input_validation" "${STEP_STATUS}" "${STEP_START}"

UNIQUE_FASTA="${WORK_DIR}/${SAMPLE}.unique_sequences.fa"
UNIQUE_METADATA="${WORK_DIR}/${SAMPLE}.unique_sequences.tsv.gz"
PREPARE_SUMMARY="${WORK_DIR}/${SAMPLE}.prepare_summary.json"
STEP_START="$(date +%s)"
PREPARE_MARKER="${STATE_DIR}/02_prepare_unique_sequences.done"
if stage_ready "${PREPARE_MARKER}" "${UNIQUE_FASTA}" "${UNIQUE_METADATA}" "${PREPARE_SUMMARY}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 2/8] Reuse exact unique sequences and UMI metadata from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${PREPARE_MARKER}"
    echo "[STEP 2/8] Extract paired-read UMI and collapse identical merged sequences"
    prepare_args=(
        --sample "${SAMPLE}" \
        --merged-fastq "${MERGED_FASTQ}" \
        --r1-a "${R1_A}" --r2-a "${R2_A}" \
        --out-dir "${WORK_DIR}" \
        --max-missing-raw-id-rate "${MAX_MISSING_RAW_ID_RATE}"
    )
    if [[ -n "${R1_B}" ]]; then
        prepare_args+=(--r1-b "${R1_B}" --r2-b "${R2_B}")
    fi
    if [[ -n "${PAIRED_PROVENANCE}" ]]; then
        prepare_args+=(--tagged-pairs)
    fi
    if [[ "${REQUIRE_PAIRED_INPUT}" == "1" ]]; then
        prepare_args+=(--require-paired-input)
    fi
    python3 "${CODE_DIR}/01_prepare_unique_sequences.py" "${prepare_args[@]}" \
        2>&1 | tee "${LOG_DIR}/02_prepare_unique_sequences.log"
    gzip -t "${UNIQUE_METADATA}"
    mark_complete "${PREPARE_MARKER}"
fi
record_timing "02_prepare_unique_sequences" "${STEP_STATUS}" "${STEP_START}"

if [[ "${REQUIRE_UMI}" == "1" ]]; then
    echo "[CHECK 2/8] Require UMI-positive raw tube A, raw tube B and merged reads"
    python3 "${CODE_DIR}/00_validate_umi_summary.py" \
        --summary "${PREPARE_SUMMARY}" \
        --required-tube A --required-tube B \
        | tee "${LOG_DIR}/02_umi_requirement.json"
fi

ANALYSIS_FASTA="${UNIQUE_FASTA}"
ANALYSIS_METADATA="${UNIQUE_METADATA}"
STEP_START="$(date +%s)"
EARLY_MARKER="${STATE_DIR}/02b_prepare_analysis.done"
if [[ "${ENABLE_TECHNICAL_RESCUE}" == 1 ]]; then
    ANALYSIS_FASTA="${EARLY_FASTA}"
    ANALYSIS_METADATA="${EARLY_METADATA}"
    if [[ -f "${EARLY_FASTA}" ]] &&
        stage_ready "${EARLY_MARKER}" "${EARLY_METADATA}" "${EARLY_MEMBERS}" "${EARLY_MAP}" "${EARLY_SUMMARY}"; then
        STEP_STATUS="REUSE"
        echo "[SKIP 3/8] Reuse early-normalized analysis sequences"
    else
        STEP_STATUS="RUN"
        rm -f "${EARLY_MARKER}"
        echo "[STEP 3/8] Separate UMI-confirmed terminal technical cassettes before alignment"
        python3 "${CODE_DIR}/04_prepare_technical_rescue.py" --early \
            --sequence-metadata "${UNIQUE_METADATA}" \
            --out-fasta "${EARLY_FASTA}" --out-metadata "${EARLY_METADATA}" \
            --out-map "${EARLY_MAP}" --all-members "${EARLY_MEMBERS}" --summary "${EARLY_SUMMARY}" \
            --terminal-slack "${RESCUE_TERMINAL_SLACK}" --min-trimmed-length "${RESCUE_MIN_TRIMMED_LENGTH}" \
            2>&1 | tee "${LOG_DIR}/02b_prepare_analysis_sequences.log"
        gzip -t "${EARLY_METADATA}" "${EARLY_MEMBERS}"
        mark_complete "${EARLY_MARKER}"
    fi
else
    STEP_STATUS="DISABLED"
    echo "[SKIP 3/8] Early terminal trimming disabled"
fi
record_timing "02b_prepare_analysis" "${STEP_STATUS}" "${STEP_START}"

HPV_ALIGNMENTS="${WORK_DIR}/${SAMPLE}.hpv_candidates.tsv"
STAR_QUERIES="${WORK_DIR}/${SAMPLE}.star_queries.fa"
HPV_SUMMARY="${WORK_DIR}/${SAMPLE}.hpv_candidate_summary.json"
HPV_ALL="${WORK_DIR}/${SAMPLE}.hpv_all_alignments.tsv.gz"
HPV_STAR_MAP="${WORK_DIR}/${SAMPLE}.hpv_star_query_map.tsv.gz"
HPV_BAM="${WORK_DIR}/${SAMPLE}.hpv_all_alignments.bam"

write_hpv_bam() {
    local query_fasta="$1" output="$2" bwa_log="$3"
    bwa mem -a -Y -t "${THREADS}" "${HPV_REF}" "${query_fasta}" 2> "${bwa_log}" |
        samtools view -b -o "${output}.tmp" -
    samtools quickcheck -v "${output}.tmp"
    mv "${output}.tmp" "${output}"
}

stream_hpv_alignments() (
    if [[ "${HPV_ROTATE_REFERENCE}" == 1 ]]; then
        rotated_dir="${WORK_DIR}/hpv_rotated_ref"
        mkdir -p "${rotated_dir}"
        rotated_ref="${rotated_dir}/rotated.fa"
        python3 "${CODE_DIR}/02_rotate_hpv_reference.py" "${HPV_REF}" > "${rotated_ref}" || exit
        bwa index "${rotated_ref}" > "${LOG_DIR}/03_bwa_rotated_index.log" 2>&1 || exit
        bwa mem -a -Y -t "${THREADS}" "${rotated_ref}" "${ANALYSIS_FASTA}" \
            2> "${LOG_DIR}/03_bwa_rotated_hpv.stderr.log" || exit
        printf '@CO\tHPV_ORIGINAL_REFERENCE\n'
    fi
    samtools view -h "${HPV_BAM}"
)
STEP_START="$(date +%s)"
HPV_MARKER="${STATE_DIR}/03_hpv_candidate_alignment.done"
if [[ -f "${STAR_QUERIES}" ]] && stage_ready "${HPV_MARKER}" "${HPV_ALIGNMENTS}" "${HPV_SUMMARY}" "${HPV_ALL}" "${HPV_STAR_MAP}" "${HPV_BAM}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 4/8] Reuse HPV candidate alignment from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${HPV_MARKER}"
    echo "[STEP 4/8] Align analysis sequences to HPV (midpoint rotation: ${HPV_ROTATE_REFERENCE})"
    write_hpv_bam "${ANALYSIS_FASTA}" "${HPV_BAM}" "${LOG_DIR}/03_bwa_hpv.stderr.log"
    stream_hpv_alignments \
        | python3 "${CODE_DIR}/02_select_hpv_candidates.py" \
            --sam - ${HPV_CIRCULAR_ARGS[@]+"${HPV_CIRCULAR_ARGS[@]}"} \
            --unique-fasta "${ANALYSIS_FASTA}" \
            --out-alignments "${HPV_ALIGNMENTS}" \
            --out-all-alignments "${HPV_ALL}" --out-star-map "${HPV_STAR_MAP}" \
            --hpv-type-map "${HPV_TYPE_MAP}" --hpv-alignment-mode "${HPV_ALIGNMENT_MODE}" \
            --hpv-max-as-delta "${HPV_MAX_AS_DELTA}" \
        --hpv-min-identity "${HPV_MIN_IDENTITY}" --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}" \
            --out-star-fasta "${STAR_QUERIES}" \
            --summary "${HPV_SUMMARY}" \
            --prefilter-min-hpv "${PREFILTER_MIN_HPV}" \
            --prefilter-min-flank "${PREFILTER_MIN_FLANK}" \
        2>&1 | tee "${LOG_DIR}/03_select_hpv_candidates.log"
    mark_complete "${HPV_MARKER}"
fi
record_timing "03_hpv_candidate_alignment" "${STEP_STATUS}" "${STEP_START}"
NO_HPV_CANDIDATES=0
if [[ ! -s "${STAR_QUERIES}" ]]; then
    NO_HPV_CANDIDATES=1
    echo "[INFO] No HPV partial-alignment candidates; a valid zero-event result will be produced"
fi

STAR_PREFIX="${WORK_DIR}/star/${SAMPLE}."
STAR_BAM="${STAR_PREFIX}Aligned.out.bam"
STEP_START="$(date +%s)"
STAR_MARKER="${STATE_DIR}/04_human_star_alignment.done"
if [[ "${NO_HPV_CANDIDATES}" == "1" ]]; then
    STEP_STATUS="NO_INPUT"
    echo "[SKIP 5/8] No HPV candidates; human STAR alignment is unnecessary"
    mark_complete "${STAR_MARKER}"
elif stage_ready "${STAR_MARKER}" "${STAR_BAM}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 5/8] Reuse human STAR BAM from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${STAR_MARKER}"
    echo "[STEP 5/8] Align complete HPV candidates and non-HPV flanks to human"
    STAR \
        --genomeDir "${STAR_INDEX}" \
        --readFilesIn "${STAR_QUERIES}" \
        --runThreadN "${THREADS}" \
        --outTmpDir "${WORK_DIR}/star/${SAMPLE}.STARtmp.${PIPELINE_START_EPOCH}.$$" \
        --alignEndsType Local \
        --chimSegmentMin 10 \
        --chimOutType WithinBAM HardClip \
        --chimMultimapNmax 10 \
        --outFilterMultimapNmax 10 \
        --outSAMmultNmax 10 \
        --outSAMmapqUnique 60 \
        --outSAMprimaryFlag OneBestScore \
        --outSAMattributes NH HI AS nM NM MD \
        --outSAMtype BAM Unsorted \
        --outSAMunmapped Within \
        --outFileNamePrefix "${STAR_PREFIX}" \
        > "${LOG_DIR}/04_star.stdout.log" \
        2> "${LOG_DIR}/04_star.stderr.log"
    samtools quickcheck -v "${STAR_BAM}"
    mark_complete "${STAR_MARKER}"
fi
record_timing "04_human_star_alignment" "${STEP_STATUS}" "${STEP_START}"

CALL_SUMMARY="${CALL_DIR}/${SAMPLE}.fusion_summary.json"
STEP_START="$(date +%s)"
CALL_MARKER="${STATE_DIR}/05_breakpoint_evidence.done"
if stage_ready "${CALL_MARKER}" "${CALL_EVIDENCE}" "${CALL_SUMMARY}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 6/8] Reuse breakpoint evidence from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${CALL_MARKER}"
    echo "[STEP 6/8] Build breakpoint evidence audit"
    call_args=(
            --sample "${SAMPLE}" \
            --hpv-alignments "${HPV_ALIGNMENTS}" \
            --sequence-metadata "${ANALYSIS_METADATA}" \
            --hpv-type-map "${HPV_TYPE_MAP}" \
            --gene-bed "${GENE_BED}" \
            --out-dir "${CALL_DIR}" \
            --thresholds "${THRESHOLDS}" \
            --min-human-mapq "${MIN_HUMAN_MAPQ}" \
            --min-hpv-mapq "${MIN_HPV_MAPQ}" --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}" \
            --max-junction-gap "${MAX_JUNCTION_GAP}" \
            --full-human-fraction "${FULL_HUMAN_FRACTION}" \
            "${QUALITY_ARGS[@]}" --audit-only
    )
    if [[ "${NO_HPV_CANDIDATES}" == "1" ]]; then
        python3 "${CODE_DIR}/03_call_and_aggregate_fusions.py" \
            --human-sam /dev/null "${call_args[@]}" \
            2>&1 | tee "${LOG_DIR}/05_breakpoint_evidence.log"
    else
        samtools view -h "${STAR_BAM}" \
            | python3 "${CODE_DIR}/03_call_and_aggregate_fusions.py" \
                --human-sam - "${call_args[@]}" \
            2>&1 | tee "${LOG_DIR}/05_breakpoint_evidence.log"
    fi
    gzip -t "${CALL_EVIDENCE}"
    mark_complete "${CALL_MARKER}"
fi
record_timing "05_breakpoint_evidence" "${STEP_STATUS}" "${STEP_START}"

STEP_START="$(date +%s)"
FINAL_MARKER="${STATE_DIR}/10_finalize_results.done"
if strict_outputs_ready && length_reports_ready && stage_ready "${FINAL_MARKER}" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.hpv_specific.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.hpv_grouped.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_event_original_support.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.hpv_rescue_alignment_changes.tsv.gz" \
    "${FINAL_EVENTS}" "${FINAL_SUMMARY}" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.main.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.candidate.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.review.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_loci.final.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_loci.main.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_loci.candidate.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_loci.review.tsv" \
    "${FINAL_DIR}/${SAMPLE}.fusion_evidence.final.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_unique_sequences.final.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_sequence_members.final.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.exact.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.final.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_umi_families.corrected.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_filter_summary.tsv"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 7/8] Reuse compact final results from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${FINAL_MARKER}"
    echo "[STEP 7/8] Build compact event, locus, sequence, read and UMI tables"
    finalize_args=(
        --sample "${SAMPLE}"
        --sequence-metadata "${UNIQUE_METADATA}"
        --out-dir "${FINAL_DIR}"
        --thresholds "${THRESHOLDS}"
        --primary-threshold "${PRIMARY_THRESHOLD}"
        --min-human-mapq "${MIN_HUMAN_MAPQ}"
        --min-hpv-mapq "${MIN_HPV_MAPQ}"
        --main-min-raw-reads "${MAIN_MIN_RAW_READS}"
        --main-min-umi-families "${MAIN_MIN_UMI_FAMILIES}"
        --candidate-min-raw-reads "${CANDIDATE_MIN_RAW_READS}"
        --candidate-min-umi-families "${CANDIDATE_MIN_UMI_FAMILIES}"
        --locus-human-window "${LOCUS_HUMAN_WINDOW}"
        --locus-hpv-window "${LOCUS_HPV_WINDOW}"
        --umi-correction-distance "${UMI_CORRECTION_DISTANCE}"
        --pipeline-version "${PIPELINE_VERSION}"
        --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}"
        --hpv-mapq-filter-mode "${HPV_MAPQ_FILTER_MODE}"
        --hpv-alignment-mode "${HPV_ALIGNMENT_MODE}"
        --hpv-max-as-delta "${HPV_MAX_AS_DELTA}"
        "${QUALITY_ARGS[@]}"
        --bwa-version "${BWA_VERSION}"
        --bwa-threads "${THREADS}"
    )
    if [[ "${ENABLE_TECHNICAL_RESCUE}" == 1 ]]; then
        finalize_args+=(--early-evidence "${CALL_EVIDENCE}" --early-members "${EARLY_MEMBERS}"
                         --rescue-map "${EARLY_MAP}" --early-trim-summary "${EARLY_SUMMARY}"
                         --hpv-after "${HPV_ALIGNMENTS}")
    else
        finalize_args+=(--strict-evidence "${CALL_EVIDENCE}")
    fi
    python3 "${CODE_DIR}/05_finalize_fusion_results.py" "${finalize_args[@]}" \
        2>&1 | tee "${LOG_DIR}/10_finalize.log"
    mark_complete "${FINAL_MARKER}"
fi
record_timing "10_finalize_results" "${STEP_STATUS}" "${STEP_START}"

echo "[STEP 8/8] Independently validate IDs, coordinates, read/UMI aggregation and tiers"
STEP_START="$(date +%s)"
python3 "${CODE_DIR}/98_validate_results.py" \
    --sample "${SAMPLE}" \
    --final-dir "${FINAL_DIR}" \
    --primary-threshold "${PRIMARY_THRESHOLD}" \
    --main-min-raw-reads "${MAIN_MIN_RAW_READS}" \
    --main-min-umi-families "${MAIN_MIN_UMI_FAMILIES}" \
    --candidate-min-raw-reads "${CANDIDATE_MIN_RAW_READS}" \
    --candidate-min-umi-families "${CANDIDATE_MIN_UMI_FAMILIES}" \
    2>&1 | tee "${LOG_DIR}/11_validate_results.log"
record_timing "11_validate_results" "RUN" "${STEP_START}"
printf 'TOTAL\tRUN\t%d\n' "$(( $(date +%s) - PIPELINE_START_EPOCH ))" >> "${TIMING_FILE}"
COMPLETION_TMP="${COMPLETION_FILE}.tmp.$$"
{
    printf 'status=PASS\n'
    printf 'signature=%s\n' "${CURRENT_SIGNATURE}"
    printf 'completed_at=%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')"
} > "${COMPLETION_TMP}"
mv "${COMPLETION_TMP}" "${COMPLETION_FILE}"

echo "[DONE] ${SAMPLE} supplied-merged run completed and validated"
if [[ -n "${PAIRED_PROVENANCE}" ]]; then
    echo "[PAIRED] Base tables retain read-end counts. Use 09_report_thresholds.py with paired provenance for fragment tiers."
fi
echo "[MAIN]      ${FINAL_DIR}/${SAMPLE}.fusion_events.main.tsv"
echo "[CANDIDATE] ${FINAL_DIR}/${SAMPLE}.fusion_events.candidate.tsv"
echo "[REVIEW]    ${FINAL_DIR}/${SAMPLE}.fusion_events.review.tsv"
echo "[ALL 30BP]  ${FINAL_EVENTS}"
echo "[LOCI]      ${FINAL_DIR}/${SAMPLE}.fusion_loci.final.tsv"
echo "[SEQUENCES] ${FINAL_DIR}/${SAMPLE}.fusion_unique_sequences.final.tsv.gz"
echo "[UMI EXACT] ${FINAL_DIR}/${SAMPLE}.fusion_umi_families.exact.tsv.gz"
echo "[UMI CORR.] ${FINAL_DIR}/${SAMPLE}.fusion_umi_families.corrected.tsv.gz"
echo "[SUMMARY]   ${FINAL_SUMMARY}"
echo "[TIMING]    ${TIMING_FILE}"
