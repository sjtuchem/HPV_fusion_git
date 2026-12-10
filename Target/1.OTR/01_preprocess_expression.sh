#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${1:-${SCRIPT_DIR}/config.sh}"

if [[ ! -f "${CONFIG_FILE}" ]]; then
    echo "[ERROR] Config file not found: ${CONFIG_FILE}" >&2
    exit 1
fi
# shellcheck disable=SC1090
source "${CONFIG_FILE}"

# 强制保留所有原始 PEAR 过程文件（不自动清理）
KEEP_PEAR_RAW=1

FORCE_PAIRED=0
if [[ "${FORCE_RERUN_PAIRED:-0}" == "1" || "${FORCE_RERUN_FASTP:-0}" == "1" || "${FORCE_RERUN_MERGE:-0}" == "1" ]]; then
    FORCE_PAIRED=1
fi

PEAR_OUT_DIR="${RESULT_DIR}/01_pear"
PAIRED_OUT_DIR="${RESULT_DIR}/02_paired_input"
LOG_DIR="${RESULT_DIR}/logs"
mkdir -p "${PEAR_OUT_DIR}" "${PAIRED_OUT_DIR}" "${LOG_DIR}"

for cmd in pear fastp parallel gzip python3; do
    command -v "${cmd}" >/dev/null 2>&1 || {
        echo "[ERROR] ${cmd} not found in PATH" >&2
        exit 1
    }
done

if [[ ! -s "${SAMPLE_TABLE}" ]]; then
    echo "[ERROR] SAMPLE_TABLE missing or empty: ${SAMPLE_TABLE}" >&2
    exit 1
fi

# 输出启用样本（跳过表头、空行和#注释）
get_enabled_samples() {
    awk -F '\t' '
        NR==1 && $1=="sample_id" {next}
        /^[[:space:]]*#/ {next}
        NF==0 {next}
        $4=="1" || tolower($4)=="true" || tolower($4)=="yes" {print $1"\t"$2"\t"$3}
    ' "${SAMPLE_TABLE}"
}

find_one_fastq() {
    local sample_dir="$1"
    local mate="$2"
    local -a files=()
    local item

    while IFS= read -r item; do
        [[ -n "${item}" ]] && files+=("${item}")
    done < <(
        find "${sample_dir}" -maxdepth 1 -type f \
            -name "*_R${mate}.fastq.gz" \
            ! -name "*.md5" \
            -print | sort
    )

    if [[ "${#files[@]}" -ne 1 ]]; then
        echo "[ERROR] Expected exactly 1 R${mate} FASTQ in: ${sample_dir}" >&2
        echo "[ERROR] Found ${#files[@]} file(s):" >&2
        printf '  %s\n' "${files[@]:-}" >&2
        return 1
    fi

    printf '%s\n' "${files[0]}"
}

pear_core_ready() {
    local prefix="$1"
    [[ -s "${prefix}.assembled.fastq.gz" && \
       -s "${prefix}.unassembled.forward.fastq.gz" && \
       -s "${prefix}.unassembled.reverse.fastq.gz" ]]
}

paired_outputs_ready() {
    local sample_id="$1"
    local paired_dir="${PAIRED_OUT_DIR}/${sample_id}.paired_input"
    [[ -s "${paired_dir}/${sample_id}.paired.fastq.gz" && \
       -s "${paired_dir}/${sample_id}.paired_provenance.tsv.gz" && \
       -s "${paired_dir}/${sample_id}.paired_qc.json" ]]
}

run_pear_tube() {
    local sample_id="$1"
    local tube="$2"
    local r1="$3"
    local r2="$4"

    local out_dir="${PEAR_OUT_DIR}/${sample_id}/${tube}"
    mkdir -p "${out_dir}"
    local prefix="${out_dir}/${sample_id}_${tube}"

    echo "------------------------------------------------------------"
    echo "[PEAR] Sample=${sample_id} Tube=${tube}"
    echo "[PEAR] R1=${r1}"
    echo "[PEAR] R2=${r2}"
    echo "------------------------------------------------------------"

    local sig_file="${out_dir}/${sample_id}_${tube}_pear.signature.json"
    local pear_log="${out_dir}/${sample_id}_${tube}_pear.log"
    local current_sig
    current_sig="$(python3 - "${r1}" "${r2}" \
        "${PEAR_MIN_OVERLAP:-30}" "${PEAR_MAX_ASSEMBLY_LENGTH:-604}" "${PEAR_MIN_ASSEMBLY_LENGTH:-30}" \
        "${PEAR_QUALITY_THRESHOLD:-20}" "${PEAR_TRIM_LENGTH:-30}" "${PEAR_P_VALUE:-0.01}" <<'PY'
import json, sys
from pathlib import Path

r1, r2 = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
st1, st2 = r1.stat(), r2.stat()
sig = {
    "raw_r1": {"path": str(r1), "size": st1.st_size, "mtime_ns": st1.st_mtime_ns},
    "raw_r2": {"path": str(r2), "size": st2.st_size, "mtime_ns": st2.st_mtime_ns},
    "pear_params": {
        "min_overlap": int(sys.argv[3]),
        "max_assembly_length": int(sys.argv[4]),
        "min_assembly_length": int(sys.argv[5]),
        "quality_threshold": int(sys.argv[6]),
        "trim_length": int(sys.argv[7]),
        "p_value": str(sys.argv[8]),
    },
}
print(json.dumps(sig, sort_keys=True, ensure_ascii=False))
PY
    )"

    if [[ "${FORCE_RERUN_PEAR:-0}" == "0" ]] && pear_core_ready "${prefix}"; then
        local sig_check_status=0
        python3 - "${sig_file}" "${pear_log}" "${current_sig}" "${r1}" "${r2}" <<'PY' || sig_check_status=$?
import json, sys
from pathlib import Path

sig_file, pear_log = Path(sys.argv[1]), Path(sys.argv[2])
current = json.loads(sys.argv[3])
r1_real, r2_real = str(Path(sys.argv[4]).resolve()), str(Path(sys.argv[5]).resolve())

if sig_file.is_file():
    try:
        old = json.loads(sig_file.read_text(encoding="utf-8"))
    except Exception:
        sys.exit(2)
    sys.exit(0 if old == current else 2)

# Legacy output without signature file: verify raw R1/R2 paths in *_pear.log
if pear_log.is_file():
    fwd = rev = ""
    for line in pear_log.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("Forward reads file"):
            fwd = line.split(":", 1)[1].strip()
        elif line.startswith("Reverse reads file"):
            rev = line.split(":", 1)[1].strip()
    if fwd and rev and str(Path(fwd).resolve()) == r1_real and str(Path(rev).resolve()) == r2_real:
        sys.exit(0)
sys.exit(2)
PY
        if [[ "${sig_check_status}" -eq 0 ]]; then
            echo "[SKIP] PEAR core files already exist and input signature matches: ${sample_id} ${tube}"
            return 0
        else
            echo "[ERROR] Existing PEAR files for ${sample_id} ${tube} were created from different raw FASTQ or PEAR parameters." >&2
            echo "[ERROR] Refusing to silently reuse stale PEAR output: ${out_dir}" >&2
            echo "[ERROR] Use a new RESULT_DIR or rerun intentionally with FORCE_RERUN_PEAR=1 (and FORCE_RERUN_PAIRED=1)." >&2
            return 1
        fi
    fi

    rm -f "${sig_file}" \
        "${prefix}.assembled.fastq" "${prefix}.assembled.fastq.gz" \
        "${prefix}.unassembled.forward.fastq" "${prefix}.unassembled.forward.fastq.gz" \
        "${prefix}.unassembled.reverse.fastq" "${prefix}.unassembled.reverse.fastq.gz" \
        "${prefix}.discarded.fastq" "${prefix}.discarded.fastq.gz"

    pear \
        -f "${r1}" \
        -r "${r2}" \
        -o "${prefix}" \
        -v "${PEAR_MIN_OVERLAP:-30}" \
        -m "${PEAR_MAX_ASSEMBLY_LENGTH:-604}" \
        -n "${PEAR_MIN_ASSEMBLY_LENGTH:-30}" \
        -q "${PEAR_QUALITY_THRESHOLD:-20}" \
        -t "${PEAR_TRIM_LENGTH:-30}" \
        -u "${PEAR_P_VALUE:-0.01}" \
        -j "${THREADS:-20}" \
        2>&1 | tee "${out_dir}/${sample_id}_${tube}_pear.log"

    local req
    for req in \
        "${prefix}.assembled.fastq" \
        "${prefix}.unassembled.forward.fastq" \
        "${prefix}.unassembled.reverse.fastq"; do
        if [[ ! -e "${req}" ]]; then
            echo "[ERROR] PEAR output missing: ${req}" >&2
            return 1
        fi
    done

    local f
    for f in \
        "${prefix}.assembled.fastq" \
        "${prefix}.unassembled.forward.fastq" \
        "${prefix}.unassembled.reverse.fastq" \
        "${prefix}.discarded.fastq"; do
        if [[ -e "${f}" ]]; then
            gzip -f "${f}"
        fi
    done

    printf '%s\n' "${current_sig}" > "${sig_file}.tmp.$$"
    mv "${sig_file}.tmp.$$" "${sig_file}"
    echo "[DONE] PEAR ${sample_id} ${tube}: ${out_dir}"
}

process_one_sample() {
    local sample_id="$1"
    local a_rel_dir="$2"
    local b_rel_dir="$3"

    local a_dir="${RAW_DIR}/${a_rel_dir}"
    local b_dir="${RAW_DIR}/${b_rel_dir}"
    for d in "${a_dir}" "${b_dir}"; do
        if [[ ! -d "${d}" ]]; then
            echo "[ERROR] Sample directory not found: ${d}" >&2
            return 1
        fi
    done

    local r1_a r2_a r1_b r2_b
    r1_a="$(find_one_fastq "${a_dir}" 1)"
    r2_a="$(find_one_fastq "${a_dir}" 2)"
    r1_b="$(find_one_fastq "${b_dir}" 1)"
    r2_b="$(find_one_fastq "${b_dir}" 2)"

    echo "============================================================"
    echo "[SAMPLE] ${sample_id}"
    echo "[A_DIR]  ${a_rel_dir}"
    echo "[B_DIR]  ${b_rel_dir}"
    echo "============================================================"

    if [[ "${KEEP_PEAR_RAW}" == "0" && "${FORCE_RERUN_PEAR:-0}" == "0" && "${FORCE_PAIRED}" == "0" ]] && paired_outputs_ready "${sample_id}"; then
        echo "[SKIP] Paired input already exists (KEEP_PEAR_RAW=0): ${sample_id}"
        return 0
    fi

    run_pear_tube "${sample_id}" "A" "${r1_a}" "${r2_a}"
    run_pear_tube "${sample_id}" "B" "${r1_b}" "${r2_b}"

    local paired_dir="${PAIRED_OUT_DIR}/${sample_id}.paired_input"
    local a_prefix="${PEAR_OUT_DIR}/${sample_id}/A/${sample_id}_A"
    local b_prefix="${PEAR_OUT_DIR}/${sample_id}/B/${sample_id}_B"

    local -a force_arg=()
    if [[ "${FORCE_PAIRED}" == "1" || "${FORCE_RERUN_PEAR:-0}" == "1" ]]; then
        force_arg=(--force)
    fi

    python3 "${SCRIPT_DIR}/01b_build_paired_input.py" \
        --sample "${sample_id}" \
        --raw-pair A "${r1_a}" "${r2_a}" \
        --raw-pair B "${r1_b}" "${r2_b}" \
        --pear-prefix A "${a_prefix}" \
        --pear-prefix B "${b_prefix}" \
        --out-dir "${paired_dir}" \
        --threads "${THREADS:-20}" \
        --qualified-quality-phred "${FASTP_QUALIFIED_QUALITY_PHRED:-20}" \
        --unqualified-percent-limit "${FASTP_UNQUALIFIED_PERCENT_LIMIT:-20}" \
        --length-required "${FASTP_LENGTH_REQUIRED:-30}" \
        --length-limit "${FASTP_LENGTH_LIMIT:-604}" \
        ${force_arg[@]+"${force_arg[@]}"}

    # 强制保留 01_pear 原始拆分 FASTQ，不执行清理

    echo "[DONE] Sample complete: ${sample_id}"
}

export -f find_one_fastq pear_core_ready paired_outputs_ready run_pear_tube process_one_sample
export SCRIPT_DIR RAW_DIR RESULT_DIR PEAR_OUT_DIR PAIRED_OUT_DIR
export THREADS KEEP_PEAR_RAW FORCE_RERUN_PEAR FORCE_PAIRED
export PEAR_MIN_OVERLAP PEAR_MAX_ASSEMBLY_LENGTH PEAR_MIN_ASSEMBLY_LENGTH
export PEAR_QUALITY_THRESHOLD PEAR_TRIM_LENGTH PEAR_P_VALUE
export FASTP_QUALIFIED_QUALITY_PHRED FASTP_UNQUALIFIED_PERCENT_LIMIT
export FASTP_LENGTH_REQUIRED FASTP_LENGTH_LIMIT
export SHELL=/bin/bash

# 启动并发前严格校验 samples.tsv：拦截空字段、非法样本名以及重复 sample_id（防止 GNU parallel 并发写冲突）
python3 - "${SAMPLE_TABLE}" <<'PY'
import csv, re, sys
from pathlib import Path

table = Path(sys.argv[1])
safe = re.compile(r"^[A-Za-z0-9._@+-]+$")
seen = set()
dups = []
enabled_count = 0

with table.open("r", encoding="utf-8-sig", newline="") as fh:
    filtered = (line for line in fh if line.strip() and not line.lstrip().startswith("#"))
    reader = csv.DictReader(filtered, delimiter="\t")
    required = {"sample_id", "A_dir", "B_dir", "enabled"}
    if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
        sys.exit(f"[ERROR] {table} must contain tab-separated columns: {sorted(required)}")
    for idx, row in enumerate(reader, start=2):
        en = str(row.get("enabled", "")).strip().lower()
        if en not in {"1", "true", "yes"}:
            continue
        enabled_count += 1
        sid = str(row.get("sample_id", "")).strip()
        a_dir = str(row.get("A_dir", "")).strip()
        b_dir = str(row.get("B_dir", "")).strip()
        if not sid or sid in {".", ".."} or not safe.fullmatch(sid):
            sys.exit(f"[ERROR] {table}: unsafe or empty sample_id {sid!r}")
        if not a_dir or not b_dir:
            sys.exit(f"[ERROR] {table}: sample {sid} has empty A_dir or B_dir")
        if sid in seen:
            dups.append(sid)
        seen.add(sid)

if dups:
    sys.exit(f"[ERROR] Duplicate enabled sample_id in {table}: {sorted(set(dups))}")
if enabled_count == 0:
    sys.exit(f"[ERROR] No enabled samples found in {table}")
PY

ENABLED_COUNT="$(get_enabled_samples | awk 'END{print NR+0}')"
if [[ "${ENABLED_COUNT}" -eq 0 ]]; then
    echo "[ERROR] No enabled samples found in ${SAMPLE_TABLE}" >&2
    exit 1
fi

echo "============================================================"
echo "Preprocessing enabled samples: ${ENABLED_COUNT}"
echo "GNU parallel jobs=${PARALLEL_JOBS:-5}, PEAR/fastp threads=${THREADS:-20}, KEEP_PEAR_RAW=${KEEP_PEAR_RAW}"
echo "============================================================"

get_enabled_samples | \
    parallel --colsep '\t' --halt now,fail=1 \
        -j "${PARALLEL_JOBS:-5}" \
        --joblog "${LOG_DIR}/preprocess_parallel.joblog" \
        process_one_sample {1} {2} {3}

# 自动生成可直接传给 2.HPV-target/00_run_batch.sh 的 6 列绝对路径 sample.list
HPV_TARGET_LIST="${RESULT_DIR}/hpv_target.sample.list"
python3 - "${SAMPLE_TABLE}" "${RAW_DIR}" "${PAIRED_OUT_DIR}" "${HPV_TARGET_LIST}" <<'PY'
import csv
import os
import sys
from pathlib import Path

sample_table, raw_dir, paired_root, out_path = [Path(p) for p in sys.argv[1:5]]


def find_one_fastq(sample_dir: Path, mate: int) -> Path:
    matches = sorted(
        p for p in sample_dir.iterdir()
        if p.is_file() and p.name.endswith(f"_R{mate}.fastq.gz") and not p.name.endswith(".md5")
    )
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected 1 R{mate} FASTQ in {sample_dir}, found {len(matches)}")
    return matches[0].resolve()


rows = []
with sample_table.open("r", encoding="utf-8-sig", newline="") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        enabled = str(row.get("enabled", "")).strip().lower()
        if enabled not in {"1", "true", "yes"}:
            continue
        sid = str(row["sample_id"]).strip()
        a_dir = raw_dir / str(row["A_dir"]).strip()
        b_dir = raw_dir / str(row["B_dir"]).strip()
        paired_fq = (paired_root / f"{sid}.paired_input" / f"{sid}.paired.fastq.gz").resolve()
        if not paired_fq.is_file() or paired_fq.stat().st_size == 0:
            raise FileNotFoundError(f"Missing paired FASTQ for {sid}: {paired_fq}")
        rows.append({
            "sample": sid,
            "merged_fastq": str(paired_fq),
            "raw_r1_a": str(find_one_fastq(a_dir, 1)),
            "raw_r2_a": str(find_one_fastq(a_dir, 2)),
            "raw_r1_b": str(find_one_fastq(b_dir, 1)),
            "raw_r2_b": str(find_one_fastq(b_dir, 2)),
        })

tmp = out_path.with_name(out_path.name + ".tmp")
with tmp.open("w", encoding="utf-8", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=("sample", "merged_fastq", "raw_r1_a", "raw_r2_a", "raw_r1_b", "raw_r2_b"),
        delimiter="\t",
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
os.replace(tmp, out_path)
print(f"[DONE] Generated 2.HPV-target sample.list ({len(rows)} samples): {out_path}")
PY

echo "============================================================"
echo "Preprocessing done."
echo "PEAR           : ${PEAR_OUT_DIR}"
echo "PAIRED INPUT   : ${PAIRED_OUT_DIR}"
echo "HPV-TARGET LIST: ${HPV_TARGET_LIST}"
echo "============================================================"
