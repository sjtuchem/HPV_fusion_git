#!/usr/bin/env bash
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
CONFIG_FILE="${CONFIG_FILE:-$here/config.sh}"
CONFIG_FILE="$(cd "$(dirname "$CONFIG_FILE")" && pwd -P)/$(basename "$CONFIG_FILE")"
source "$CONFIG_FILE"

if [[ "${1:-}" == --worker ]]; then
    sample="$2"
    row="$(awk -F '\t' -v s="$sample" '$1==s {print; found=1; exit} END {if (!found) exit 1}' "$JOBS_FILE")"
    IFS=$'\t' read -r _ _ r1a r2a r1b r2b <<< "$row"
    raw_pairs=(--raw-pair A "$r1a" "$r2a")
    tubes=(A)
    if [[ "$r1b" != "." ]]; then
        raw_pairs+=(--raw-pair B "$r1b" "$r2b")
        tubes+=(B)
    fi
    for file in "$r1a" "$r2a" "$r1b" "$r2b"; do
        if [[ "$file" != "." && ( ! -s "$file" || ! -r "$file" ) ]]; then
            echo "[ERROR] Missing or unreadable raw FASTQ: $file" >&2
            exit 1
        fi
    done

    output="$RESULT_DIR/$sample"
    if [[ -e "$output" || -L "$output" ]]; then
        echo "[ERROR] Existing result directory: $output" >&2
        exit 1
    fi
    stage="$(mktemp -d "$RESULT_DIR/.$sample.stage.XXXXXXXX")"
    trap 'rm -rf -- "$stage"' EXIT
    cached="$PAIRED_INPUT_ROOT/$sample.paired_input/$sample.paired.fastq.gz"
    if [[ -n "$PAIRED_INPUT_ROOT" && -r "$cached" && -s "$cached" ]]; then
        echo "[CACHE] $cached"
        paired="$cached"
    else
        : "${PEAR_ROOT:?Set PEAR_ROOT to the existing Lindf 01_pear directory}"
        command -v fastp >/dev/null || { echo "[ERROR] Missing tool: fastp" >&2; exit 1; }
        pear_args=()
        for tube in "${tubes[@]}"; do
            pear_args+=(--pear-prefix "$tube" "$PEAR_ROOT/$sample/$tube/${sample}_$tube")
        done
        echo "[REUSE PEAR] $PEAR_ROOT/$sample"
        python3 "$here/08_prepare_paired_input.py" --sample "$sample" \
            "${raw_pairs[@]}" "${pear_args[@]}" --threads "$THREADS_PER_SAMPLE" \
            --out-dir "$stage/paired"
        paired="$stage/paired/$sample.paired.fastq.gz"
    fi
    python3 "$here/06_run_primer_anchored.py" --sample "$sample" \
        --hpv-reference "$HPV_REF" --star-index "$STAR_INDEX" \
        --paired-fastq "$paired" "${raw_pairs[@]}" \
        --min-human-exact "$PRIMER_226_MIN_HUMAN_EXACT" --threads "$THREADS_PER_SAMPLE" \
        --out-dir "$stage/result"
    python3 -c 'import os,sys; os.rename(sys.argv[1],sys.argv[2])' "$stage/result" "$output"
    echo "[DONE] $output/fusion_events.primer_anchored.tsv"
    exit 0
fi

if [[ "$#" -ne 1 ]]; then
    echo "Usage: bash 00_run_226_batch.sh SAMPLE_LIST" >&2
    exit 2
fi
if [[ ! "$PARALLEL_JOBS" =~ ^[1-9][0-9]*$ || ! "$THREADS_PER_SAMPLE" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] PARALLEL_JOBS and THREADS_PER_SAMPLE must be positive integers" >&2
    exit 2
fi
if [[ -z "$PAIRED_INPUT_ROOT" && -z "${PEAR_ROOT:-}" ]]; then
    echo "[ERROR] Set PAIRED_INPUT_ROOT or PEAR_ROOT" >&2
    exit 2
fi
for tool in python3 parallel STAR; do
    command -v "$tool" >/dev/null || { echo "[ERROR] Missing tool: $tool" >&2; exit 1; }
done
if [[ ! -s "$HPV_REF" || ! -s "$STAR_INDEX/Genome" ]]; then
    echo "[ERROR] Missing HPV reference or STAR index" >&2
    exit 1
fi

# Resolve source paths before changing into the package for GNU Parallel.
[[ -z "$PAIRED_INPUT_ROOT" ]] || PAIRED_INPUT_ROOT="$(cd "$PAIRED_INPUT_ROOT" && pwd -P)"
[[ -z "${PEAR_ROOT:-}" ]] || PEAR_ROOT="$(cd "$PEAR_ROOT" && pwd -P)"
mkdir -p "$RESULT_DIR"
RESULT_DIR="$(cd "$RESULT_DIR" && pwd -P)"
batch="$(mktemp -d "$RESULT_DIR/_batch.XXXXXXXX")"
JOBS_FILE="$batch/jobs.tsv"
python3 "$here/00_validate_sample_list.py" --sample-list "$1" \
    --paired-input-root "${PAIRED_INPUT_ROOT:-$batch}" --no-check-files \
    --output "$JOBS_FILE" --report "$batch/sample_validation.json"
cut -f1 "$JOBS_FILE" > "$batch/samples.txt"
export CONFIG_FILE JOBS_FILE RESULT_DIR PAIRED_INPUT_ROOT PEAR_ROOT HPV_REF STAR_INDEX
export THREADS_PER_SAMPLE PRIMER_226_MIN_HUMAN_EXACT
echo "[BATCH LOG] $batch/batch.log"
(
    cd "$here"
    parallel --jobs "$PARALLEL_JOBS" --line-buffer --tag --joblog "$batch/parallel.joblog" \
        bash ./00_run_226_batch.sh --worker {} :::: "$batch/samples.txt"
) 2>&1 | tee "$batch/batch.log"
