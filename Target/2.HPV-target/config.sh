#!/usr/bin/env bash
# HPV-human fusion targeted-library batch configuration (V5.0.0-early-rescue-dev).
# Analysis inputs are read from sample.list; values here may be overridden at launch.

CFG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TARGET_ROOT="$(cd "${CFG_DIR}/.." && pwd)"
CODE_DIR="${CODE_DIR:-${CFG_DIR}}"
RESULT_DIR="${RESULT_DIR:-${TARGET_ROOT}/result/2.HPV-target/fusion}"
SAMPLE_LIST="${SAMPLE_LIST:-${TARGET_ROOT}/result/1.OTR/hpv_target.sample.list}"

# 1 (default): require paired PEAR+fastp input containing assembled + unassembled R1 + unassembled R2
#              (<sample>.paired.fastq.gz + <sample>.paired_provenance.tsv.gz from 08_prepare_paired_input.py).
# 0: allow legacy untagged merged_fastq (e.g. 1.OTR *_qc1.fastq.gz containing assembled + R1 only).
REQUIRE_PAIRED_INPUT="${REQUIRE_PAIRED_INPUT:-1}"
# Optional root of per-sample <sample>.paired_input directories from 08_prepare_paired_input.py.
# If unset while REQUIRE_PAIRED_INPUT=1, merged_fastq in sample.list must point directly to
# <sample>.paired.fastq.gz with sibling <sample>.paired_provenance.tsv.gz in the same directory.
PAIRED_INPUT_ROOT="${PAIRED_INPUT_ROOT:-}"
# Human-side threshold only. The HPV side uses the validated primer anchor.
PRIMER_226_MIN_HUMAN_EXACT="${PRIMER_226_MIN_HUMAN_EXACT:-50}"

# Eight samples run simultaneously. Two alignment threads per sample gives a
# default ceiling of about 16 alignment threads. Adjust only for the server's
# actual CPU and RAM capacity.
PARALLEL_JOBS="${PARALLEL_JOBS:-8}"
THREADS_PER_SAMPLE="${THREADS_PER_SAMPLE:-2}"

HPV_REF="${HPV_REF:-/data/lindf/4_ref_database/HPV_ref/hpv_allTypes_maskedByTRF.fasta}"
# Search the original reference and a midpoint-rotated view by default.
HPV_ROTATE_REFERENCE="${HPV_ROTATE_REFERENCE:-1}"
STAR_INDEX="${STAR_INDEX:-/data/lindf/4_ref_database/star_ref/genome_dna_fa_index}"
GENE_BED="${GENE_BED:-/data/public/SequencingData/xiuxh/ENSEMBL_GTFandFASTA/genes_position_chr.tab}"
HPV_TYPE_MAP="${HPV_TYPE_MAP:-${CODE_DIR}/hpv_GenBankID_fromIHPRC.csv}"

# auto: validate an MD5 file when found; always run gzip integrity checks.
# 1: require an MD5 entry for every raw FASTQ. 0: gzip integrity checks only.
VERIFY_RAW_MD5="${VERIFY_RAW_MD5:-auto}"

# This release is dedicated to targeted libraries carrying H15-X7 UMIs.
# Both raw tube A and tube B must yield UMI-eligible reads before alignment.
REQUIRE_UMI="${REQUIRE_UMI:-1}"

PREFILTER_MIN_HPV="${PREFILTER_MIN_HPV:-15}"
PREFILTER_MIN_FLANK="${PREFILTER_MIN_FLANK:-15}"
# Length convention applied to the selected report. Comparison tables always show both.
ALIGNMENT_LENGTH_MODE="${ALIGNMENT_LENGTH_MODE:-exact_match}"
HPV_MIN_IDENTITY="${HPV_MIN_IDENTITY:-0.98}"
HUMAN_MIN_IDENTITY="${HUMAN_MIN_IDENTITY:-0.98}"
ENABLE_JUNCTION_ANCHOR_FILTER="${ENABLE_JUNCTION_ANCHOR_FILTER:-0}"
MIN_JUNCTION_EXACT_ANCHOR="${MIN_JUNCTION_EXACT_ANCHOR:-10}"
THRESHOLDS="${THRESHOLDS:-20,30,40,50}"
PRIMARY_THRESHOLD="${PRIMARY_THRESHOLD:-30}"
MIN_HUMAN_MAPQ="${MIN_HUMAN_MAPQ:-20}"
# HPV MAPQ annotates ordinary results. Strict mode adds separate tables.
HPV_ALIGNMENT_MODE="${HPV_ALIGNMENT_MODE:-all_qualified}"
HPV_MAX_AS_DELTA="${HPV_MAX_AS_DELTA:-5}"
HPV_MAPQ_FILTER_MODE="${HPV_MAPQ_FILTER_MODE:-annotate}"
MIN_HPV_MAPQ="${MIN_HPV_MAPQ:-0}"
STRICT_HPV_MIN_MAPQ="${STRICT_HPV_MIN_MAPQ:-20}"
MAX_JUNCTION_GAP="${MAX_JUNCTION_GAP:-20}"
FULL_HUMAN_FRACTION="${FULL_HUMAN_FRACTION:-0.98}"
MAX_MISSING_RAW_ID_RATE="${MAX_MISSING_RAW_ID_RATE:-0.001}"

MAIN_MIN_RAW_READS="${MAIN_MIN_RAW_READS:-3}"
MAIN_MIN_UMI_FAMILIES="${MAIN_MIN_UMI_FAMILIES:-2}"
CANDIDATE_MIN_RAW_READS="${CANDIDATE_MIN_RAW_READS:-2}"
CANDIDATE_MIN_UMI_FAMILIES="${CANDIDATE_MIN_UMI_FAMILIES:-1}"

# 1: UMI-confirmed terminal trimming before the single alignment pass. 0: full-length queries.
ENABLE_TECHNICAL_RESCUE="${ENABLE_TECHNICAL_RESCUE:-1}"
RESCUE_TERMINAL_SLACK="${RESCUE_TERMINAL_SLACK:-10}"
# auto sets 2 × the smallest configured length threshold.
RESCUE_MIN_TRIMMED_LENGTH="${RESCUE_MIN_TRIMMED_LENGTH:-60}"
LOCUS_HUMAN_WINDOW="${LOCUS_HUMAN_WINDOW:-5}"
LOCUS_HPV_WINDOW="${LOCUS_HPV_WINDOW:-5}"
UMI_CORRECTION_DISTANCE="${UMI_CORRECTION_DISTANCE:-1}"

# 0: resume matching incomplete samples and skip matching PASS samples.
# 1: rerun every stage for listed samples and replace their outputs in place.
FORCE="${FORCE:-0}"
