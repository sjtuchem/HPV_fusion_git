#!/usr/bin/env bash
set -euo pipefail

# RNAseq 0.Prepare 批量 PEAR 预处理入口：
# 校验 samples.tsv -> 批量调用 step1_hpvFusion_alignment.sh -> 生成 rnaseq.sample.list

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENTRY_DIR="${SCRIPT_DIR}"
CONFIG_FILE="${1:-${CONFIG_FILE:-${ENTRY_DIR}/config.sh}}"

if [[ ! -s "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config missing or empty: ${CONFIG_FILE}" >&2
    exit 1
fi

# shellcheck disable=SC1090
source "${CONFIG_FILE}"
SCRIPT_DIR="${ENTRY_DIR}"

SAMPLES_TABLE="${SAMPLES_TABLE:-${SCRIPT_DIR}/samples.tsv}"
DATA_LOC="${DATA_LOC:-/data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue}"
OUT_LOC_ALL="${OUT_LOC_ALL:-$(cd "${SCRIPT_DIR}/.." && pwd)/result/step1_pear}"
SAMPLE_LIST_OUT="${SAMPLE_LIST_OUT:-${OUT_LOC_ALL}/rnaseq.sample.list}"
PARALLEL_JOBS="${PARALLEL_JOBS:-2}"
THREADS="${THREADS:-16}"
FORCE_RERUN_PEAR="${FORCE_RERUN_PEAR:-0}"
KEEP_PEAR_RAW=1

STEP1_SCRIPT="${SCRIPT_DIR}/step1_hpvFusion_alignment.sh"
if [[ ! -s "${STEP1_SCRIPT}" ]]; then
    echo "[ERROR] step1 script missing or empty: ${STEP1_SCRIPT}" >&2
    exit 1
fi

if ! [[ "${PARALLEL_JOBS}" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] PARALLEL_JOBS must be a positive integer: ${PARALLEL_JOBS}" >&2
    exit 1
fi
if ! [[ "${THREADS}" =~ ^[1-9][0-9]*$ ]]; then
    echo "[ERROR] THREADS must be a positive integer: ${THREADS}" >&2
    exit 1
fi

for cmd in python3 pear gzip; do
    command -v "${cmd}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${cmd}" >&2
        exit 1
    }
done
if [[ "${PARALLEL_JOBS}" -gt 1 ]]; then
    command -v parallel >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found for PARALLEL_JOBS=${PARALLEL_JOBS}: parallel" >&2
        exit 1
    }
fi

if [[ ! -s "${SAMPLES_TABLE}" ]]; then
    echo "[ERROR] samples.tsv missing or empty: ${SAMPLES_TABLE}" >&2
    exit 1
fi

BATCH_ID="$(date '+%Y%m%d_%H%M%S')_$$"
BATCH_DIR="${OUT_LOC_ALL}/_batch_logs/${BATCH_ID}"
mkdir -p "${BATCH_DIR}"
mkdir -p "$(dirname "${SAMPLE_LIST_OUT}")"

RESOLVED_JOBS="${BATCH_DIR}/resolved_step1_jobs.tsv"
SAMPLE_IDS_FILE="${BATCH_DIR}/sample_ids.txt"
JOBLOG="${BATCH_DIR}/parallel.joblog"

python3 - "${SAMPLES_TABLE}" "${DATA_LOC}" "${RESOLVED_JOBS}" "${SAMPLE_IDS_FILE}" <<'PY'
import csv
import re
import sys
from pathlib import Path

table_path = Path(sys.argv[1])
data_loc = Path(sys.argv[2])
resolved_out = Path(sys.argv[3])
ids_out = Path(sys.argv[4])

SAFE_SAMPLE = re.compile(r"^[A-Za-z0-9._@+-]+$")
EXPECTED_HEADER = ("sample_id", "raw_r1", "raw_r2", "enabled")


def meaningful_lines(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for line_no, raw in enumerate(handle, start=1):
            stripped = raw.strip()
            if not stripped or stripped.startswith("#"):
                continue
            yield line_no, raw


def is_enabled(val: str) -> bool:
    return val.strip().lower() in {"1", "true", "yes", "y"}


def resolve_pair_in_dir(sample_dir: Path, sample_id: str):
    if not sample_dir.is_dir():
        raise FileNotFoundError(
            f"Raw directory missing for {sample_id} (raw_r1/raw_r2 set to '.'): {sample_dir}"
        )
    files = sorted(p for p in sample_dir.iterdir() if p.is_file() and p.stat().st_size > 0)
    patterns = [
        ("_1.fq.gz", "_2.fq.gz"),
        ("_1.fastq.gz", "_2.fastq.gz"),
        ("_R1.fq.gz", "_R2.fq.gz"),
        ("_R1.fastq.gz", "_R2.fastq.gz"),
        ("_1.fq", "_2.fq"),
        ("_1.fastq", "_2.fastq"),
        ("_R1.fq", "_R2.fq"),
        ("_R1.fastq", "_R2.fastq"),
    ]
    for suf1, suf2 in patterns:
        r1_cands = [p for p in files if p.name.endswith(suf1)]
        r2_cands = [p for p in files if p.name.endswith(suf2)]
        if r1_cands and r2_cands:
            if len(r1_cands) == 1 and len(r2_cands) == 1:
                prefix1 = r1_cands[0].name[: -len(suf1)]
                prefix2 = r2_cands[0].name[: -len(suf2)]
                if prefix1 == prefix2:
                    return r1_cands[0], r2_cands[0]
            raise ValueError(
                f"Ambiguous FASTQ candidates for {sample_id} in {sample_dir}: "
                f"R1={[p.name for p in r1_cands]}, R2={[p.name for p in r2_cands]}"
            )
    raise FileNotFoundError(
        f"Could not find unique R1/R2 FASTQ pair for {sample_id} in {sample_dir}; "
        f"please fill raw_r1 and raw_r2 explicitly in {table_path}"
    )


lines = list(meaningful_lines(table_path))
if not lines:
    raise ValueError(f"samples.tsv has no header or rows: {table_path}")

header_line_no, header_raw = lines[0]
header = [c.strip() for c in next(csv.reader([header_raw], delimiter="\t"))]
if tuple(header) != EXPECTED_HEADER:
    raise ValueError(
        f"samples.tsv line {header_line_no}: expected header {EXPECTED_HEADER}, got {tuple(header)}"
    )

seen_enabled = set()
resolved = []
for line_no, raw in lines[1:]:
    cols = next(csv.reader([raw], delimiter="\t"))
    if len(cols) != 4:
        raise ValueError(
            f"samples.tsv line {line_no}: expected 4 tab-separated columns, got {len(cols)}"
        )
    sample_id, raw_r1, raw_r2, enabled_raw = [c.strip() for c in cols]
    if not sample_id or sample_id in (".", "..") or not SAFE_SAMPLE.fullmatch(sample_id):
        raise ValueError(
            f"samples.tsv line {line_no}: unsafe sample_id {sample_id!r}; allowed: A-Za-z0-9._@+-"
        )
    if not is_enabled(enabled_raw):
        continue
    if sample_id in seen_enabled:
        raise ValueError(f"Duplicate enabled sample_id in {table_path}: {sample_id}")
    seen_enabled.add(sample_id)

    use_auto_r1 = raw_r1 in ("", ".")
    use_auto_r2 = raw_r2 in ("", ".")
    if use_auto_r1 != use_auto_r2:
        raise ValueError(
            f"samples.tsv line {line_no} ({sample_id}): raw_r1 and raw_r2 must both be '.' or both be explicit paths"
        )
    if use_auto_r1:
        r1_path, r2_path = resolve_pair_in_dir(data_loc / sample_id, sample_id)
    else:
        r1_path = Path(raw_r1)
        r2_path = Path(raw_r2)
        if not r1_path.is_file() or r1_path.stat().st_size == 0:
            raise FileNotFoundError(f"samples.tsv line {line_no} ({sample_id}): raw_r1 missing or empty: {r1_path}")
        if not r2_path.is_file() or r2_path.stat().st_size == 0:
            raise FileNotFoundError(f"samples.tsv line {line_no} ({sample_id}): raw_r2 missing or empty: {r2_path}")
        if r1_path.resolve() == r2_path.resolve():
            raise ValueError(f"samples.tsv line {line_no} ({sample_id}): raw_r1 and raw_r2 point to the same file")

    resolved.append((sample_id, str(r1_path), str(r2_path)))

if not resolved:
    raise ValueError(f"No enabled samples (enabled=1) found in {table_path}")

with resolved_out.open("w", encoding="utf-8", newline="") as handle:
    for sid, r1, r2 in resolved:
        handle.write(f"{sid}\t{r1}\t{r2}\n")

with ids_out.open("w", encoding="utf-8", newline="") as handle:
    for sid, _, _ in resolved:
        handle.write(f"{sid}\n")
PY

SAMPLE_COUNT="$(wc -l < "${SAMPLE_IDS_FILE}" | tr -d ' ')"
echo "============================================================"
echo "[PIPELINE]           RNAseq 0.Prepare PEAR batch preprocessing"
echo "[SAMPLES TABLE]      ${SAMPLES_TABLE}"
echo "[DATA_LOC]           ${DATA_LOC}"
echo "[OUT_LOC_ALL]        ${OUT_LOC_ALL}"
echo "[SAMPLE_LIST_OUT]    ${SAMPLE_LIST_OUT}"
echo "[SAMPLES]            ${SAMPLE_COUNT}"
echo "[PARALLEL_JOBS]      ${PARALLEL_JOBS}"
echo "[THREADS / SAMPLE]   ${THREADS}"
echo "[FORCE_RERUN_PEAR]   ${FORCE_RERUN_PEAR}"
echo "[KEEP_PEAR_RAW]      ${KEEP_PEAR_RAW} (forced)"
echo "[BATCH LOG]          ${BATCH_DIR}"
echo "============================================================"

run_one_step1() {
    local sid="$1"
    local pair r1 r2
    pair="$(awk -F '\t' -v wanted="${sid}" '$1 == wanted { print $2 "\t" $3; exit }' "${RESOLVED_JOBS}")"
    if [[ -z "${pair}" ]]; then
        echo "[ERROR] Sample missing from resolved jobs: ${sid}" >&2
        return 1
    fi
    IFS=$'\t' read -r r1 r2 <<< "${pair}"
    OUT_LOC_ALL="${OUT_LOC_ALL}" \
    DATA_LOC="${DATA_LOC}" \
    THREADS="${THREADS}" \
    FORCE_RERUN_PEAR="${FORCE_RERUN_PEAR}" \
    KEEP_PEAR_RAW=1 \
    RAW_R1="${r1}" \
    RAW_R2="${r2}" \
    bash "${STEP1_SCRIPT}" "${sid}"
}
export -f run_one_step1
export STEP1_SCRIPT OUT_LOC_ALL DATA_LOC THREADS FORCE_RERUN_PEAR KEEP_PEAR_RAW RESOLVED_JOBS

if [[ "${PARALLEL_JOBS}" -eq 1 ]]; then
    while IFS= read -r sid; do
        [[ -z "${sid}" ]] && continue
        echo "[${sid}] Starting PEAR preprocessing"
        run_one_step1 "${sid}"
    done < "${SAMPLE_IDS_FILE}"
else
    export SHELL=/bin/bash
    parallel \
        --will-cite \
        -j "${PARALLEL_JOBS}" \
        --halt soon,fail=1 \
        --tagstring '[{}]' \
        --joblog "${JOBLOG}" \
        run_one_step1 {} < "${SAMPLE_IDS_FILE}"
fi

SAMPLE_LIST_TMP="${SAMPLE_LIST_OUT}.tmp.$$"
trap 'rm -f "${SAMPLE_LIST_TMP}"' EXIT
printf 'sample\tmerged_fastq\n' > "${SAMPLE_LIST_TMP}"
while IFS= read -r sid; do
    [[ -z "${sid}" ]] && continue
    merged_path="${OUT_LOC_ALL}/${sid}/merged_fastq/lib${sid}_merged.fastq.gz"
    if [[ ! -s "${merged_path}" ]]; then
        echo "[ERROR] Expected merged FASTQ missing or empty for ${sid}: ${merged_path}" >&2
        exit 1
    fi
    printf '%s\t%s\n' "${sid}" "${merged_path}" >> "${SAMPLE_LIST_TMP}"
done < "${SAMPLE_IDS_FILE}"
mv "${SAMPLE_LIST_TMP}" "${SAMPLE_LIST_OUT}"

echo "============================================================"
echo "[DONE] PEAR batch preprocessing finished (${SAMPLE_COUNT} sample(s))."
echo "[OUT]  Sample list: ${SAMPLE_LIST_OUT}"
echo "[NEXT] Run RNAseq fusion calling:"
echo "       cd \"$(cd "${SCRIPT_DIR}/../1.HPV-RNAseq" && pwd)\" && bash 00_run_batch.sh \"${SAMPLE_LIST_OUT}\""
echo "============================================================"
