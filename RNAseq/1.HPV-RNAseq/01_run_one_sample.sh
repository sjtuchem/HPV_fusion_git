#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${CONFIG_FILE:-${SCRIPT_DIR}/config.sh}"
if [[ ! -s "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config missing or empty: ${CONFIG_FILE}" >&2
    exit 1
fi
# shellcheck disable=SC1090
source "${CONFIG_FILE}"
HPV_ALIGNMENT_MODE="${HPV_ALIGNMENT_MODE:-all_qualified}"
HPV_MAX_AS_DELTA="${HPV_MAX_AS_DELTA:-5}"
HPV_MIN_IDENTITY="${HPV_MIN_IDENTITY:-0.98}"
HUMAN_MIN_IDENTITY="${HUMAN_MIN_IDENTITY:-0.98}"

STRICT_HPV_MIN_MAPQ="${STRICT_HPV_MIN_MAPQ:-20}"
ENABLE_JUNCTION_ANCHOR_FILTER="${ENABLE_JUNCTION_ANCHOR_FILTER:-0}"
MIN_JUNCTION_EXACT_ANCHOR="${MIN_JUNCTION_EXACT_ANCHOR:-10}"
ENABLE_FULL_HUMAN_UNION_FILTER="${ENABLE_FULL_HUMAN_UNION_FILTER:-0}"

if [[ "${FORCE}" != "0" && "${FORCE}" != "1" ]]; then
    echo "[ERROR] FORCE must be 0 or 1: ${FORCE}" >&2
    exit 2
fi
if [[ "$#" -ne 2 ]]; then
    echo "Usage: bash 01_run_one_sample.sh SAMPLE MERGED_FASTQ" >&2
    exit 2
fi
SAMPLE="$1"
MERGED_FASTQ="$2"
if [[ -z "${SAMPLE}" || "${SAMPLE}" == "." || "${SAMPLE}" == ".." || "${SAMPLE}" == */* ]]; then
    echo "[ERROR] Unsafe sample name: ${SAMPLE}" >&2
    exit 2
fi

PIPELINE_VERSION="5.2.0-RNA-circular"
THREADS="${THREADS_PER_SAMPLE}"
SAMPLE_ROOT="${RESULT_DIR}/${SAMPLE}"
WORK_DIR="${SAMPLE_ROOT}/work"
FINAL_DIR="${SAMPLE_ROOT}/final"
AUDIT_DIR="${SAMPLE_ROOT}/audit"
LOG_DIR="${SAMPLE_ROOT}/logs"
STATE_DIR="${LOG_DIR}/state"
STRICT_CALL_DIR="${AUDIT_DIR}/strict"
mkdir -p \
    "${WORK_DIR}" "${FINAL_DIR}" "${AUDIT_DIR}" "${LOG_DIR}" "${STATE_DIR}" \
    "${WORK_DIR}/star" "${STRICT_CALL_DIR}"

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

final_ready() {
    local required
    local final_outputs=(
        "${FINAL_DIR}/${SAMPLE}.fusion_events.final.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_events.breakpoint_merged.tsv"
        "${FINAL_DIR}/${SAMPLE}.finalize_metrics.json"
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
        "${FINAL_DIR}/${SAMPLE}.fusion_fragments.final.tsv.gz"
        "${FINAL_DIR}/${SAMPLE}.fusion_filter_summary.tsv"
        "${FINAL_DIR}/${SAMPLE}.fusion_summary.final.json"
        "${LOG_DIR}/07_validate_results.log"
    )
    for required in "${final_outputs[@]}"; do
        [[ -s "${required}" ]] || return 1
    done
    grep -q '"status": "PASS"' "${LOG_DIR}/07_validate_results.log"
}

for command_name in python3; do
    command -v "${command_name}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${command_name}" >&2
        exit 1
    }
done

required_files=(
    "${CODE_DIR}/00_build_run_manifest.py"
    "${CODE_DIR}/fusion_common.py"
    "${CODE_DIR}/01_prepare_unique_sequences.py"
    "${CODE_DIR}/02_select_hpv_candidates.py"
    "${CODE_DIR}/02_rotate_hpv_reference.py"
    "${CODE_DIR}/03_call_and_aggregate_fusions.py"
    "${CODE_DIR}/full_human.py" "${CODE_DIR}/06_merge_breakpoint_results.py"
    "${CODE_DIR}/junction_display.py" \
    "${CODE_DIR}/05_finalize_fusion_results.py"
    "${CODE_DIR}/98_validate_results.py"
    "${MERGED_FASTQ}"
    "${HPV_REF}" "${GENE_BED}" "${HPV_TYPE_MAP}"
)
for required_file in "${required_files[@]}"; do
    if [[ ! -s "${required_file}" ]]; then
        echo "[ERROR] Required file missing or empty: ${required_file}" >&2
        exit 1
    fi
done

manifest_args=(
    --sample "${SAMPLE}" --pipeline-version "${PIPELINE_VERSION}"
    --input "merged_fastq=${MERGED_FASTQ}"
    --reference "hpv_ref=${HPV_REF}" --checksum-reference "hpv_fasta=${HPV_REF}"
    --reference "gene_bed=${GENE_BED}"
    --reference "hpv_type_map=${HPV_TYPE_MAP}"
    --parameter "hpv_reference_view=original_and_midpoint_rotated_origin"
    --parameter "hpv_alignment_mode=${HPV_ALIGNMENT_MODE}"
    --parameter "hpv_max_as_delta=${HPV_MAX_AS_DELTA}"
    --parameter "hpv_min_identity=${HPV_MIN_IDENTITY}"
    --parameter "human_min_identity=${HUMAN_MIN_IDENTITY}"
    --parameter "alignment_length_mode=exact_match"
    --parameter "prefilter_min_hpv=${PREFILTER_MIN_HPV}"
    --parameter "prefilter_min_flank=${PREFILTER_MIN_FLANK}"
    --parameter "thresholds=${THRESHOLDS}"
    --parameter "primary_threshold=${PRIMARY_THRESHOLD}"
    --parameter "min_human_mapq=${MIN_HUMAN_MAPQ}"
    --parameter "min_hpv_mapq=${MIN_HPV_MAPQ}"
    --parameter "strict_hpv_min_mapq=${STRICT_HPV_MIN_MAPQ}"
    --parameter "enable_junction_anchor_filter=${ENABLE_JUNCTION_ANCHOR_FILTER}"
    --parameter "min_junction_exact_anchor=${MIN_JUNCTION_EXACT_ANCHOR}"
    --parameter "enable_full_human_union_filter=${ENABLE_FULL_HUMAN_UNION_FILTER}"
    --parameter "max_junction_gap=${MAX_JUNCTION_GAP}"
    --parameter "full_human_fraction=${FULL_HUMAN_FRACTION}"
    --parameter "sequence_preparation=merged_fastq_exact_sequence_collapse"
    --parameter "support_mode=MERGED_READ_SUPPORT"
    --parameter "fragment_deduplication=cluster_id"
    --parameter "main_min_raw_reads=${MAIN_MIN_RAW_READS}"
    --parameter "main_min_unique_sequences=${MAIN_MIN_UNIQUE_SEQUENCES}"
    --parameter "candidate_min_raw_reads=${CANDIDATE_MIN_RAW_READS}"
    --parameter "candidate_min_unique_sequences=${CANDIDATE_MIN_UNIQUE_SEQUENCES}"
    --parameter "locus_human_window=${LOCUS_HUMAN_WINDOW}"
    --parameter "locus_hpv_window=${LOCUS_HPV_WINDOW}"
)
for reference_file in \
    "${HPV_REF}.amb" "${HPV_REF}.ann" "${HPV_REF}.bwt" "${HPV_REF}.pac" "${HPV_REF}.sa" \
    "${STAR_INDEX}/Genome" "${STAR_INDEX}/SA" "${STAR_INDEX}/SAindex"; do
    manifest_args+=(--reference "reference_$(basename "${reference_file}")=${reference_file}")
done
if [[ -s "${STAR_INDEX}/genomeParameters.txt" ]]; then
    manifest_args+=(--checksum-reference "star_genome_parameters=${STAR_INDEX}/genomeParameters.txt")
fi
for script_file in \
    "${CODE_DIR}/00_build_run_manifest.py" "${CODE_DIR}/fusion_common.py" \
    "${CODE_DIR}/01_prepare_unique_sequences.py" "${CODE_DIR}/02_select_hpv_candidates.py" \
    "${CODE_DIR}/03_call_and_aggregate_fusions.py" "${CODE_DIR}/02_rotate_hpv_reference.py" \
    "${CODE_DIR}/full_human.py" "${CODE_DIR}/06_merge_breakpoint_results.py" \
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
    echo "[ERROR] Existing ${SAMPLE} results were produced with different inputs, code or parameters." >&2
    echo "[ERROR] Use FORCE=1 only when you intentionally want a complete replacement run." >&2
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

PIPELINE_START_EPOCH="$(date +%s)"
printf 'stage\tstatus\tduration_seconds\n' > "${TIMING_FILE}"
cat > "${RUN_CONFIG_FILE}" <<EOF
pipeline=HPV-human fusion batch supplied-merged run
pipeline_version=${PIPELINE_VERSION}
started_at=$(date '+%Y-%m-%dT%H:%M:%S%z')
config_file=${CONFIG_FILE}
sample=${SAMPLE}
merged_fastq=${MERGED_FASTQ}
hpv_ref=${HPV_REF}
star_index=${STAR_INDEX}
gene_bed=${GENE_BED}
hpv_type_map=${HPV_TYPE_MAP}
threads=${THREADS}
thresholds=${THRESHOLDS}
hpv_alignment_mode=${HPV_ALIGNMENT_MODE}
hpv_max_as_delta=${HPV_MAX_AS_DELTA}
hpv_min_identity=${HPV_MIN_IDENTITY}
human_min_identity=${HUMAN_MIN_IDENTITY}
min_hpv_mapq=${MIN_HPV_MAPQ}
primary_threshold=${PRIMARY_THRESHOLD}
support_mode=MERGED_READ_SUPPORT
main_min_raw_reads=${MAIN_MIN_RAW_READS}
main_min_unique_sequences=${MAIN_MIN_UNIQUE_SEQUENCES}
candidate_min_raw_reads=${CANDIDATE_MIN_RAW_READS}
candidate_min_unique_sequences=${CANDIDATE_MIN_UNIQUE_SEQUENCES}
force=${FORCE}
EOF

echo "============================================================"
echo "[PIPELINE]     HPV-human fusion supplied-merged run ${PIPELINE_VERSION}"
echo "[SAMPLE]       ${SAMPLE}"
echo "[MERGED FASTQ] ${MERGED_FASTQ} (supplied input; no merge is performed)"
echo "[FINAL]        ${FINAL_DIR}"
echo "[SUPPORT MODE] MERGED_READ_SUPPORT"
echo "[RAW FASTQ]    NOT USED"
echo "[REUSE POLICY] skip only when the V5 signature and independent validation both match"
echo "============================================================"

STEP_START="$(date +%s)"
INPUT_MARKER="${STATE_DIR}/01_input_validation.done"
if stage_ready "${INPUT_MARKER}" "${MERGED_FASTQ}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 1/7] Input FASTQ validation already passed"
else
    STEP_STATUS="RUN"
    rm -f "${INPUT_MARKER}"
    echo "[STEP 1/7] Validate supplied merged FASTQ"
    gzip -t "${MERGED_FASTQ}"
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
    echo "[SKIP 2/7] Reuse exact unique sequences and raw-read metadata from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${PREPARE_MARKER}"
    echo "[STEP 2/7] Collapse identical merged sequences and count merged reads (no UMI)"
    prepare_args=(
        --sample "${SAMPLE}" \
        --merged-fastq "${MERGED_FASTQ}" \
        --out-dir "${WORK_DIR}"
    )
    python3 "${CODE_DIR}/01_prepare_unique_sequences.py" "${prepare_args[@]}" \
        2>&1 | tee "${LOG_DIR}/02_prepare_unique_sequences.log"
    gzip -t "${UNIQUE_METADATA}"
    mark_complete "${PREPARE_MARKER}"
fi
record_timing "02_prepare_unique_sequences" "${STEP_STATUS}" "${STEP_START}"

HPV_ALIGNMENTS="${WORK_DIR}/${SAMPLE}.hpv_candidates.tsv"
STAR_QUERIES="${WORK_DIR}/${SAMPLE}.star_queries.fa"
HPV_SUMMARY="${WORK_DIR}/${SAMPLE}.hpv_candidate_summary.json"
STEP_START="$(date +%s)"
HPV_MARKER="${STATE_DIR}/03_hpv_candidate_alignment.done"
if stage_ready "${HPV_MARKER}" "${HPV_ALIGNMENTS}" "${HPV_SUMMARY}" \
    "${AUDIT_DIR}/${SAMPLE}.hpv_alignments.all.tsv.gz" && [[ -f "${STAR_QUERIES}" ]]; then
    STEP_STATUS="REUSE"
    echo "[SKIP 3/7] Reuse HPV candidate alignment from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${HPV_MARKER}"
    echo "[STEP 3/7] Align unique sequences to original and midpoint-rotated HPV references"
    ROTATED_HPV_DIR="${WORK_DIR}/hpv_rotated_ref"
    mkdir -p "${ROTATED_HPV_DIR}"
    ROTATED_HPV_REF="${ROTATED_HPV_DIR}/rotated.fa"
    python3 "${CODE_DIR}/02_rotate_hpv_reference.py" "${HPV_REF}" > "${ROTATED_HPV_REF}"
    bwa index "${ROTATED_HPV_REF}" > "${LOG_DIR}/03_bwa_rotated_index.log" 2>&1
    (
        bwa mem -a -Y -t "${THREADS}" "${ROTATED_HPV_REF}" "${UNIQUE_FASTA}" &&
            printf '@CO\tHPV_ORIGINAL_REFERENCE\n' &&
            bwa mem -a -Y -t "${THREADS}" "${HPV_REF}" "${UNIQUE_FASTA}"
    ) 2> "${LOG_DIR}/03_bwa_hpv.stderr.log" \
        | python3 "${CODE_DIR}/02_select_hpv_candidates.py" \
            --sam - --rotated-first \
            --hpv-alignment-mode "${HPV_ALIGNMENT_MODE}" \
            --hpv-max-as-delta "${HPV_MAX_AS_DELTA}" \
            --hpv-type-map "${HPV_TYPE_MAP}" --hpv-min-identity "${HPV_MIN_IDENTITY}" \
            --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}" \
            --out-all-alignments "${AUDIT_DIR}/${SAMPLE}.hpv_alignments.all.tsv.gz" \
            --unique-fasta "${UNIQUE_FASTA}" \
            --out-alignments "${HPV_ALIGNMENTS}" \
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
    echo "[SKIP 4/7] No HPV candidates; human STAR alignment is unnecessary"
    mark_complete "${STAR_MARKER}"
elif stage_ready "${STAR_MARKER}" "${STAR_BAM}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 4/7] Reuse human STAR BAM from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${STAR_MARKER}"
    echo "[STEP 4/7] Align complete HPV candidates and non-HPV flanks to human"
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

STRICT_EVIDENCE="${STRICT_CALL_DIR}/${SAMPLE}.fusion_evidence.tsv.gz"
STRICT_SUMMARY="${STRICT_CALL_DIR}/${SAMPLE}.fusion_summary.json"
STEP_START="$(date +%s)"
STRICT_MARKER="${STATE_DIR}/05_strict_evidence.done"
if stage_ready "${STRICT_MARKER}" "${STRICT_EVIDENCE}" "${STRICT_SUMMARY}"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 5/7] Reuse complete strict evidence from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${STRICT_MARKER}"
    echo "[STEP 5/7] Build complete strict evidence audit"
    strict_args=(
            --sample "${SAMPLE}" \
            --hpv-alignments "${HPV_ALIGNMENTS}" \
            --sequence-metadata "${UNIQUE_METADATA}" \
            --hpv-type-map "${HPV_TYPE_MAP}" \
            --gene-bed "${GENE_BED}" \
            --out-dir "${STRICT_CALL_DIR}" \
            --thresholds "${THRESHOLDS}" \
            --hpv-min-identity "${HPV_MIN_IDENTITY}" \
            --human-min-identity "${HUMAN_MIN_IDENTITY}" \
            --min-human-mapq "${MIN_HUMAN_MAPQ}" \
            --min-hpv-mapq "${MIN_HPV_MAPQ}" \
            --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}" \
            --enable-junction-anchor-filter "${ENABLE_JUNCTION_ANCHOR_FILTER}" \
            --min-junction-exact-anchor "${MIN_JUNCTION_EXACT_ANCHOR}" \
            --enable-full-human-union-filter "${ENABLE_FULL_HUMAN_UNION_FILTER}" \
            --max-junction-gap "${MAX_JUNCTION_GAP}" \
            --full-human-fraction "${FULL_HUMAN_FRACTION}" \
            --audit-only
    )
    if [[ "${NO_HPV_CANDIDATES}" == "1" ]]; then
        python3 "${CODE_DIR}/03_call_and_aggregate_fusions.py" \
            --human-sam /dev/null "${strict_args[@]}" \
            2>&1 | tee "${LOG_DIR}/05_strict_evidence.log"
    else
        samtools view -h "${STAR_BAM}" \
            | python3 "${CODE_DIR}/03_call_and_aggregate_fusions.py" \
                --human-sam - "${strict_args[@]}" \
            2>&1 | tee "${LOG_DIR}/05_strict_evidence.log"
    fi
    gzip -t "${STRICT_EVIDENCE}"
    mark_complete "${STRICT_MARKER}"
fi
record_timing "05_strict_evidence" "${STEP_STATUS}" "${STEP_START}"

STEP_START="$(date +%s)"
FINAL_MARKER="${STATE_DIR}/06_finalize_results.done"
if stage_ready "${FINAL_MARKER}" \
    "${FINAL_EVENTS}" "${FINAL_SUMMARY}" \
    "${FINAL_DIR}/${SAMPLE}.fusion_events.breakpoint_merged.tsv" \
    "${FINAL_DIR}/${SAMPLE}.finalize_metrics.json" \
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
    "${FINAL_DIR}/${SAMPLE}.fusion_fragments.final.tsv.gz" \
    "${FINAL_DIR}/${SAMPLE}.fusion_filter_summary.tsv"; then
    STEP_STATUS="REUSE"
    echo "[SKIP 6/7] Reuse compact final results from this formal run"
else
    STEP_STATUS="RUN"
    rm -f "${FINAL_MARKER}"
    echo "[STEP 6/7] Build compact no-UMI event, locus, sequence and read-support tables"
    finalize_args=(
        --sample "${SAMPLE}"
        --strict-evidence "${STRICT_EVIDENCE}"
        --sequence-metadata "${UNIQUE_METADATA}"
        --merged-fastq "${MERGED_FASTQ}"
        --out-dir "${FINAL_DIR}"
        --thresholds "${THRESHOLDS}"
        --primary-threshold "${PRIMARY_THRESHOLD}"
        --min-human-mapq "${MIN_HUMAN_MAPQ}"
        --min-hpv-mapq "${MIN_HPV_MAPQ}"
        --strict-hpv-min-mapq "${STRICT_HPV_MIN_MAPQ}"
        --enable-junction-anchor-filter "${ENABLE_JUNCTION_ANCHOR_FILTER}"
        --enable-full-human-union-filter "${ENABLE_FULL_HUMAN_UNION_FILTER}"
        --main-min-raw-reads "${MAIN_MIN_RAW_READS}"
        --main-min-unique-sequences "${MAIN_MIN_UNIQUE_SEQUENCES}"
        --candidate-min-raw-reads "${CANDIDATE_MIN_RAW_READS}"
        --candidate-min-unique-sequences "${CANDIDATE_MIN_UNIQUE_SEQUENCES}"
        --locus-human-window "${LOCUS_HUMAN_WINDOW}"
        --locus-hpv-window "${LOCUS_HPV_WINDOW}"
        --pipeline-version "${PIPELINE_VERSION}"
    )
    python3 "${CODE_DIR}/05_finalize_fusion_results.py" "${finalize_args[@]}" \
        2>&1 | tee "${LOG_DIR}/06_finalize.log"
    mark_complete "${FINAL_MARKER}"
fi
record_timing "06_finalize_results" "${STEP_STATUS}" "${STEP_START}"

echo "[STEP 7/7] Independently validate IDs, coordinates, read aggregation and no-UMI tiers"
STEP_START="$(date +%s)"
python3 "${CODE_DIR}/98_validate_results.py" \
    --sample "${SAMPLE}" \
    --final-dir "${FINAL_DIR}" \
    --primary-threshold "${PRIMARY_THRESHOLD}" \
    --main-min-raw-reads "${MAIN_MIN_RAW_READS}" \
    --main-min-unique-sequences "${MAIN_MIN_UNIQUE_SEQUENCES}" \
    --candidate-min-raw-reads "${CANDIDATE_MIN_RAW_READS}" \
    --candidate-min-unique-sequences "${CANDIDATE_MIN_UNIQUE_SEQUENCES}" \
    2>&1 | tee "${LOG_DIR}/07_validate_results.log"
record_timing "07_validate_results" "RUN" "${STEP_START}"
printf 'TOTAL\tRUN\t%d\n' "$(( $(date +%s) - PIPELINE_START_EPOCH ))" >> "${TIMING_FILE}"
COMPLETION_TMP="${COMPLETION_FILE}.tmp.$$"
{
    printf 'status=PASS\n'
    printf 'signature=%s\n' "${CURRENT_SIGNATURE}"
    printf 'completed_at=%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')"
} > "${COMPLETION_TMP}"
mv "${COMPLETION_TMP}" "${COMPLETION_FILE}"

echo "[DONE] ${SAMPLE} supplied-merged run completed and validated"
echo "[MERGED BREAKPOINTS] ${FINAL_DIR}/${SAMPLE}.fusion_events.breakpoint_merged.tsv"
echo "[MAIN]      ${FINAL_DIR}/${SAMPLE}.fusion_events.main.tsv"
echo "[CANDIDATE] ${FINAL_DIR}/${SAMPLE}.fusion_events.candidate.tsv"
echo "[REVIEW]    ${FINAL_DIR}/${SAMPLE}.fusion_events.review.tsv"
echo "[ALL 30BP]  ${FINAL_EVENTS}"
echo "[LOCI]      ${FINAL_DIR}/${SAMPLE}.fusion_loci.final.tsv"
echo "[SEQUENCES] ${FINAL_DIR}/${SAMPLE}.fusion_unique_sequences.final.tsv.gz"
echo "[SUMMARY]   ${FINAL_SUMMARY}"
echo "[TIMING]    ${TIMING_FILE}"
