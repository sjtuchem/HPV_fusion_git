#!/usr/bin/env bash
# Clean RNA-seq HPV-human fusion configuration: supplied merged FASTQ, no UMI.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIPELINE_ROOT="${PIPELINE_ROOT:-/data2/huangqh/HPV_all_version/runs/newRNAseq}"
CODE_DIR="${CODE_DIR:-${SCRIPT_DIR}}"
RESULT_DIR="${RESULT_DIR:-${PIPELINE_ROOT}/result}"
SAMPLE_LIST="${SAMPLE_LIST:-${CODE_DIR}/sample.list}"

# Eight samples run concurrently, two alignment threads per sample.
PARALLEL_JOBS="${PARALLEL_JOBS:-8}"
THREADS_PER_SAMPLE="${THREADS_PER_SAMPLE:-2}"

HPV_REF="${HPV_REF:-/data/lindf/4_ref_database/HPV_ref/hpv_allTypes_maskedByTRF.fasta}"
STAR_INDEX="${STAR_INDEX:-/data/lindf/4_ref_database/star_ref/genome_dna_fa_index}"
GENE_BED="${GENE_BED:-/data/public/SequencingData/xiuxh/ENSEMBL_GTFandFASTA/genes_position_chr.tab}"
HPV_TYPE_MAP="${HPV_TYPE_MAP:-${CODE_DIR}/hpv_GenBankID_fromIHPRC.csv}"

PREFILTER_MIN_HPV="${PREFILTER_MIN_HPV:-15}"
PREFILTER_MIN_FLANK="${PREFILTER_MIN_FLANK:-15}"
THRESHOLDS="${THRESHOLDS:-20,30,40,50}"
PRIMARY_THRESHOLD="${PRIMARY_THRESHOLD:-30}"
MIN_HUMAN_MAPQ="${MIN_HUMAN_MAPQ:-20}"
# MAPQ 0 is retained by default. A positive value excludes lower-MAPQ evidence from high-confidence counts.
MIN_HPV_MAPQ="${MIN_HPV_MAPQ:-0}"
HPV_ALIGNMENT_MODE="${HPV_ALIGNMENT_MODE:-all_qualified}"
HPV_MAX_AS_DELTA="${HPV_MAX_AS_DELTA:-5}"
HPV_MIN_IDENTITY="${HPV_MIN_IDENTITY:-0.98}"
HUMAN_MIN_IDENTITY="${HUMAN_MIN_IDENTITY:-0.98}"
MAX_JUNCTION_GAP="${MAX_JUNCTION_GAP:-20}"
FULL_HUMAN_FRACTION="${FULL_HUMAN_FRACTION:-0.98}"
STRICT_HPV_MIN_MAPQ="${STRICT_HPV_MIN_MAPQ:-20}"
ENABLE_JUNCTION_ANCHOR_FILTER="${ENABLE_JUNCTION_ANCHOR_FILTER:-0}"
MIN_JUNCTION_EXACT_ANCHOR="${MIN_JUNCTION_EXACT_ANCHOR:-10}"
ENABLE_FULL_HUMAN_UNION_FILTER="${ENABLE_FULL_HUMAN_UNION_FILTER:-0}"

# Event tiers use only merged-read support and distinct exact sequence support.
MAIN_MIN_RAW_READS="${MAIN_MIN_RAW_READS:-3}"
MAIN_MIN_UNIQUE_SEQUENCES="${MAIN_MIN_UNIQUE_SEQUENCES:-2}"
CANDIDATE_MIN_RAW_READS="${CANDIDATE_MIN_RAW_READS:-2}"
CANDIDATE_MIN_UNIQUE_SEQUENCES="${CANDIDATE_MIN_UNIQUE_SEQUENCES:-1}"

LOCUS_HUMAN_WINDOW="${LOCUS_HUMAN_WINDOW:-5}"
LOCUS_HPV_WINDOW="${LOCUS_HPV_WINDOW:-5}"

# 0 resumes matching incomplete samples and skips matching PASS samples.
# 1 reruns every stage for every listed sample.
FORCE="${FORCE:-0}"
