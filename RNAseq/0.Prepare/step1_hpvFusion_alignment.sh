#!/usr/bin/env bash
set -euo pipefail

# RNA-seq PEAR 预处理脚本（专供 newRNAseq 使用）：
# 1) 使用与历史流程一致的 PEAR 参数拼接 R1/R2；
# 2) 同时保留 assembled、unassembled.forward (R1) 和 unassembled.reverse (R2)；
# 3) 为每条记录打上来源后缀（|RNA_ASSEMBLED / |RNA_UNASSEMBLED_R1 / |RNA_UNASSEMBLED_R2），
#    供 newRNAseq 下游按原始片段（cluster ID）去重计数，防止同一片段的 R1/R2 被重复记作 2 个独立片段。

if [[ "$#" -lt 1 || -z "${1:-}" ]]; then
    echo "Usage: bash step1_hpvFusion_alignment.sh <SAMPLE_ID>" >&2
    exit 2
fi

input="$1"
echo "processing sample: ${input}"

out_loc_all="${OUT_LOC_ALL:-/data2/lindf/project/HPV_project/20260317_测试集_国妇婴组织RNAseq数据/step1_HPV_alignment}"
data_loc="${DATA_LOC:-/data2/lindf/1_rawdata_fastq/HPV_fusion_lib/NovogeneCompany_RNAseq_Rawdata/Library_Tissue}"
threads="${THREADS:-20}"
# 强制保留所有原始 PEAR 过程文件（不自动删除）
keep_pear_raw=1

fileR1="${RAW_R1:-${data_loc}/${input}/${input}_1.fq.gz}"
fileR2="${RAW_R2:-${data_loc}/${input}/${input}_2.fq.gz}"

for cmd in pear python3 gzip; do
    command -v "${cmd}" >/dev/null 2>&1 || {
        echo "[ERROR] Required command not found: ${cmd}" >&2
        exit 1
    }
done

for f in "${fileR1}" "${fileR2}"; do
    if [[ ! -s "${f}" ]]; then
        echo "[ERROR] Input FASTQ missing or empty: ${f}" >&2
        exit 1
    fi
done

out_loc="${out_loc_all}/${input}"
merged_dir="${out_loc}/merged_fastq"
mkdir -p "${merged_dir}"

pear_prefix="${merged_dir}/lib${input}"
merged_out="${merged_dir}/lib${input}_merged.fastq.gz"
merged_tmp="${merged_out}.tmp.$$"
summary_out="${merged_dir}/lib${input}_merge_summary.json"
summary_tmp="${summary_out}.tmp.$$"
pear_log="${merged_dir}/lib${input}_pear.log"
force_rerun_pear="${FORCE_RERUN_PEAR:-0}"
trap 'rm -f "${merged_tmp}" "${summary_tmp}"' EXIT

if [[ "${force_rerun_pear}" != "1" && -s "${merged_out}" && -s "${summary_out}" ]]; then
    sig_status=0
    python3 - "${summary_out}" "${fileR1}" "${fileR2}" <<'PY' || sig_status=$?
import json, sys
from pathlib import Path

summary_path = Path(sys.argv[1])
r1, r2 = Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
st1, st2 = r1.stat(), r2.stat()
try:
    old = json.loads(summary_path.read_text(encoding="utf-8"))
except Exception:
    sys.exit(2)

if old.get("raw_r1") != str(r1) or old.get("raw_r2") != str(r2):
    sys.exit(2)
# When size/mtime metadata are recorded, verify them strictly too
if "raw_r1_size" in old and (
    old.get("raw_r1_size") != st1.st_size
    or old.get("raw_r1_mtime_ns") != st1.st_mtime_ns
    or old.get("raw_r2_size") != st2.st_size
    or old.get("raw_r2_mtime_ns") != st2.st_mtime_ns
):
    sys.exit(2)
sys.exit(0)
PY
    if [[ "${sig_status}" -eq 0 ]]; then
        echo "[SKIP] Existing RNA-seq PEAR merged FASTQ matches current raw R1/R2 signature: ${merged_out}"
        echo "[DONE] ${merged_out}"
        echo "[SUMMARY] ${summary_out}"
        exit 0
    else
        echo "[ERROR] Existing RNA-seq merged FASTQ for ${input} was built from different raw R1/R2 inputs: ${merged_out}" >&2
        echo "[ERROR] Refusing to silently reuse stale PEAR output; use a new OUT_LOC_ALL or set FORCE_RERUN_PEAR=1." >&2
        exit 1
    fi
fi

rm -f \
    "${merged_tmp}" \
    "${summary_tmp}" \
    "${pear_prefix}.assembled.fastq" \
    "${pear_prefix}.unassembled.forward.fastq" \
    "${pear_prefix}.unassembled.reverse.fastq" \
    "${pear_prefix}.discarded.fastq"

#### merge R1 and R2 with PEAR (default orientation without -k: PEAR already reverse-complements unassembled R2)
pear \
    -f "${fileR1}" \
    -r "${fileR2}" \
    -o "${pear_prefix}" \
    -v 30 \
    -m 604 \
    -n 30 \
    -q 20 \
    -t 30 \
    -u 0.01 \
    -j "${threads}" \
    2>&1 | tee "${pear_log}"

python3 - "${input}" "${pear_prefix}" "${merged_tmp}" "${summary_tmp}" "${fileR1}" "${fileR2}" <<'PY'
import gzip
import json
import os
import re
import sys
from itertools import zip_longest
from pathlib import Path

sample, prefix, out_tmp, summary_path, raw_r1, raw_r2 = sys.argv[1:7]


def normalize_id(header: str) -> str:
    rid = header.strip().split()[0]
    if rid.startswith("@"):
        rid = rid[1:]
    return re.sub(r"/[12]$", "", rid)


def iter_fastq(path: Path):
    with path.open("r", encoding="ascii", errors="strict") as handle:
        rec_no = 0
        while True:
            header = handle.readline()
            if not header:
                break
            rec_no += 1
            seq = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            qual = handle.readline().rstrip("\r\n")
            if not seq or not plus or not qual:
                raise ValueError(f"Incomplete FASTQ record {rec_no} in {path}")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record {rec_no} in {path}")
            if len(seq) != len(qual):
                raise ValueError(f"Length mismatch at record {rec_no} in {path}")
            yield normalize_id(header), seq, qual


def count_fastq(path: Path) -> int:
    if not path.is_file():
        return 0
    return sum(1 for _ in iter_fastq(path))


assembled_path = Path(f"{prefix}.assembled.fastq")
fwd_path = Path(f"{prefix}.unassembled.forward.fastq")
rev_path = Path(f"{prefix}.unassembled.reverse.fastq")
discarded_path = Path(f"{prefix}.discarded.fastq")

for required in (assembled_path, fwd_path, rev_path):
    if not required.is_file():
        raise FileNotFoundError(f"Expected PEAR output missing: {required}")

assembled_count = 0
unassembled_pairs = 0

with gzip.open(out_tmp, "wt", encoding="ascii") as out:
    for rid, seq, qual in iter_fastq(assembled_path):
        out.write(f"@{rid}|RNA_ASSEMBLED\n{seq}\n+\n{qual}\n")
        assembled_count += 1

    for idx, (left, right) in enumerate(
        zip_longest(iter_fastq(fwd_path), iter_fastq(rev_path)), start=1
    ):
        if left is None or right is None or left[0] != right[0]:
            raise ValueError(
                f"Unassembled R1/R2 count or ID mismatch at pair {idx}: "
                f"{left and left[0]} vs {right and right[0]}"
            )
        out.write(f"@{left[0]}|RNA_UNASSEMBLED_R1\n{left[1]}\n+\n{left[2]}\n")
        out.write(f"@{right[0]}|RNA_UNASSEMBLED_R2\n{right[1]}\n+\n{right[2]}\n")
        unassembled_pairs += 1

if assembled_count == 0 and unassembled_pairs == 0:
    raise ValueError("PEAR produced zero assembled and zero unassembled reads")

discarded_count = count_fastq(discarded_path)
r1_path, r2_path = Path(raw_r1).resolve(), Path(raw_r2).resolve()
st1, st2 = r1_path.stat(), r2_path.stat()
summary = {
    "sample": sample,
    "raw_r1": str(r1_path),
    "raw_r1_size": st1.st_size,
    "raw_r1_mtime_ns": st1.st_mtime_ns,
    "raw_r2": str(r2_path),
    "raw_r2_size": st2.st_size,
    "raw_r2_mtime_ns": st2.st_mtime_ns,
    "pear_params": {
        "min_overlap": 30,
        "max_assembly_length": 604,
        "min_assembly_length": 30,
        "quality_threshold": 20,
        "min_trim_length": 30,
        "max_uncalled_base": 0.01,
    },
    "assembled_reads": assembled_count,
    "unassembled_pairs": unassembled_pairs,
    "unassembled_r1_reads": unassembled_pairs,
    "unassembled_r2_reads": unassembled_pairs,
    "discarded_reads": discarded_count,
    "unique_fragments": assembled_count + unassembled_pairs,
    "total_output_records": assembled_count + 2 * unassembled_pairs,
    "r2_orientation": "pear_default_reverse_complemented",
}
Path(summary_path).write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(
    f"[OK] sample={sample} assembled={assembled_count} unassembled_pairs={unassembled_pairs} "
    f"discarded={discarded_count} total_records={assembled_count + 2 * unassembled_pairs}"
)
PY

gzip -t "${merged_tmp}"
mv "${merged_tmp}" "${merged_out}"
mv "${summary_tmp}" "${summary_out}"

# 强制保留 4 份原始 PEAR 拆分 FASTQ（gzip 压缩保存，不清理）
for pear_raw in \
    "${pear_prefix}.assembled.fastq" \
    "${pear_prefix}.unassembled.forward.fastq" \
    "${pear_prefix}.unassembled.reverse.fastq" \
    "${pear_prefix}.discarded.fastq"; do
    if [[ -e "${pear_raw}" ]]; then
        gzip -f "${pear_raw}"
    fi
done

echo "[DONE] ${merged_out}"
echo "[SUMMARY] ${summary_out}"
