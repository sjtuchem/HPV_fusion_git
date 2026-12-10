#!/usr/bin/env python3
"""Build normalized exact-event and nearby-locus HPV-fusion result tables."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import resource
import sys
from time import perf_counter
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import DefaultDict, Dict, Iterable, List, Optional, Sequence, Set, Tuple


from fusion_common import (ARM_QUALITY_FIELDS, add_alignment_quality_arguments, alignment_quality_decisions,
                           arm_value_at_least, length_method,
                           validate_alignment_quality_arguments)
from hpv_multialign import (ALIGNMENT_MODES, DETAIL_COLUMNS, FLAGS, GROUP_COLUMNS, count_originals,
                            group_events, join_values, original_ids, rescue_alignment_changes, summarize_groups)


from fragment_umi import quality_aware_families
from junction_display import COLUMNS as JUNCTION_DISPLAY_COLUMNS, select_representatives

csv.field_size_limit(1024 * 1024 * 1024)


EVENT_BASE_COLUMNS = [
    "sample", "event_id", "hpv_type", "hpv_ref", "hpv_ref_length",
    "hpv_breakpoint_1based", "hpv_strand", "hpv_breakend_side", "human_chr",
    "human_breakpoint_1based", "human_breakpoint_start0", "human_breakpoint_end0",
    "human_strand", "human_breakend_side", "genes", "query_orientation",
    "max_junction_gap_bases",
]

FINAL_EVIDENCE_BASE_COLUMNS = [
    "sample", "event_id", "sequence_id", "evidence_sources", "normalization_types",
    "aligned_sequence_ids", "original_sequence_count", "strict_original_sequence_count",
    "rescued_original_sequence_count", "multi_event_sequence", "hpv_type", "hpv_ref",
    "hpv_ref_length", "hpv_breakpoint_1based", "hpv_strand", "hpv_breakend_side",
    "human_chr", "human_breakpoint_1based", "human_breakpoint_start0",
    "human_breakpoint_end0", "human_strand", "human_breakend_side", "genes",
    "query_orientation", "junction_gap_bases", "hpv_match_bases", "human_match_bases",
    "hpv_effective_match_bases", "human_effective_match_bases", "hpv_mapq",
    "human_mapq", "human_nh", "hpv_cigar", "human_cigar",
    "full_human_aligned_fraction", "raw_read_count", "umi_eligible_read_count",
    "exact_umi_family_count",
]

FINAL_SEQUENCE_COLUMNS = [
    "sample", "sequence_id", "event_ids", "event_count", "multi_event_sequence",
    "evidence_sources", "normalization_types", "original_sequence_count",
    "sequence_length", "raw_read_count", "umi_eligible_read_count", "unique_umi_count",
    "exact_umi_family_count", "tube_A_read_count", "tube_B_read_count",
    "unknown_tube_read_count", "missing_raw_id_count", "ambiguous_read_id_count",
    "technical_bases_removed_sum", "sequence",
]

MEMBER_COLUMNS = [
    "sample", "sequence_id", "original_sequence_id", "normalization_type",
    "evidence_sources", "trim_start0", "trim_end0", "original_length",
    "normalized_length", "removed_left_bases", "removed_right_bases", "raw_read_count",
    "umi_eligible_read_count", "exact_umi_family_count", "technical_intervals0",
    "technical_bases",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--strict-evidence")
    inputs.add_argument("--early-evidence", help="Evidence from the single early-normalized alignment pass")
    parser.add_argument("--early-members", help="Analysis query to original sequence membership TSV")
    parser.add_argument("--early-trim-summary")
    parser.add_argument("--rescue-evidence", default="")
    parser.add_argument("--rescue-map", default="")
    parser.add_argument("--sequence-metadata", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--thresholds", default="20,30,40,50")
    parser.add_argument("--primary-threshold", type=int, default=30)
    parser.add_argument("--min-human-mapq", type=int, default=20)
    parser.add_argument("--min-hpv-mapq", type=int, default=0)
    parser.add_argument("--strict-hpv-min-mapq", type=int, default=20)
    parser.add_argument("--hpv-mapq-filter-mode", choices=("annotate", "strict"), default="annotate")
    parser.add_argument("--hpv-alignment-mode", choices=ALIGNMENT_MODES, default="all_qualified")
    parser.add_argument("--hpv-max-as-delta", type=int, default=5)
    parser.add_argument("--bwa-version", default="unreported")
    parser.add_argument("--bwa-threads", type=int)
    parser.add_argument("--hpv-before")
    parser.add_argument("--hpv-after")
    parser.add_argument("--main-min-raw-reads", type=int, default=3)
    parser.add_argument("--main-min-umi-families", type=int, default=2)
    parser.add_argument("--candidate-min-raw-reads", type=int, default=2)
    parser.add_argument("--candidate-min-umi-families", type=int, default=1)
    parser.add_argument("--locus-human-window", type=int, default=5)
    parser.add_argument("--locus-hpv-window", type=int, default=5)
    parser.add_argument("--umi-correction-distance", type=int, default=1)
    parser.add_argument("--pipeline-version", default="3.0")
    add_alignment_quality_arguments(parser)
    return parser.parse_args()


def as_int(row: dict, key: str) -> int:
    return int(row.get(key, "0") or 0)


def parse_family_counts(value: str) -> Dict[str, int]:
    if not value or value == ".":
        return {}
    counts: Counter[str] = Counter()
    for item in value.split(";"):
        family, count = item.rsplit(":", 1)
        counts[family] += int(count)
    return dict(counts)


def open_tsv_auto(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, "r", encoding="utf-8", newline="")


def read_evidence(path: str) -> List[dict]:
    with open_tsv_auto(path) as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def split_early_evidence(rows, members_path, rescue_map):
    """Route shared alignments by original member without counting a mixed group twice."""
    wanted = {row["sequence_id"] for row in rows}
    members = defaultdict(dict)
    with open_tsv_auto(members_path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"analysis_sequence_id", "original_sequence_id", "normalization_type",
                    "raw_read_count", "umi_eligible_read_count"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("Early membership table is missing required columns")
        for row in reader:
            qid, sid = row["analysis_sequence_id"], row["original_sequence_id"]
            if qid not in wanted:
                continue
            if sid in members[qid]:
                raise ValueError("Duplicate early alignment member: %s" % sid)
            members[qid][sid] = row

    strict, rescued = [], []
    for evidence in rows:
        qid = evidence["sequence_id"]
        query_members = members[qid]
        full = [row for row in query_members.values() if row["normalization_type"] == "FULL_LENGTH"]
        trimmed = [row for row in query_members.values() if row["normalization_type"] == "TERMINAL_TRIMMED"]
        if not query_members or len(full) > 1 or len(full) + len(trimmed) != len(query_members):
            raise ValueError("Invalid early member partition for %s" % qid)
        expected_trimmed = {row["original_sequence_id"] for row in rescue_map.get(qid, ())}
        if {row["original_sequence_id"] for row in trimmed} != expected_trimmed:
            raise ValueError("Early membership and terminal trim maps disagree for %s" % qid)
        for field in ("raw_read_count", "umi_eligible_read_count"):
            if sum(as_int(row, field) for row in query_members.values()) != as_int(evidence, field):
                raise ValueError("Early query counts disagree with membership for %s" % qid)
        for subset, output in ((full, strict), (trimmed, rescued)):
            if not subset:
                continue
            row = dict(evidence)
            if output is strict:
                row["sequence_id"] = subset[0]["original_sequence_id"]
            for field in ("raw_read_count", "umi_eligible_read_count"):
                row[field] = sum(as_int(member, field) for member in subset)
            output.append(row)
    return strict, rescued


def load_rescue_map(path: str) -> Dict[str, List[dict]]:
    if not path:
        return {}
    grouped: DefaultDict[str, List[dict]] = defaultdict(list)
    seen: Set[Tuple[str, str]] = set()
    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "rescue_sequence_id", "normalized_sequence_id", "original_sequence_id",
            "trim_start0", "trim_end0", "original_length", "trimmed_length",
            "removed_left_bases", "removed_right_bases", "trim_reason", "source_event_ids",
        }
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise ValueError("V3 rescue map is missing required columns")
        for row in reader:
            key = (row["rescue_sequence_id"], row["original_sequence_id"])
            if key in seen:
                raise ValueError("Duplicate rescue/original map row: %s" % (key,))
            seen.add(key)
            grouped[row["rescue_sequence_id"]].append(row)
    for rescue_id, rows in grouped.items():
        normalized = {row["normalized_sequence_id"] for row in rows}
        if len(normalized) != 1:
            raise ValueError("Rescue group maps to multiple normalized sequences: %s" % rescue_id)
    return dict(grouped)


def load_original_metadata(path: str, needed: Set[str]) -> Dict[str, dict]:
    result: Dict[str, dict] = {}
    if not needed:
        return result
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "sample", "sequence_id", "sequence_length", "raw_read_count",
            "umi_eligible_read_count", "unique_umi_count", "unique_umi_family_count",
            "umi_family_counts", "tube_A_read_count", "tube_B_read_count",
            "unknown_tube_read_count", "missing_raw_id_count", "ambiguous_read_id_count",
            "technical_intervals0", "technical_bases", "sequence", "umi_quality_profiles",
        }
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise ValueError("Sequence metadata is missing required columns")
        for row in reader:
            if row["sequence_id"] not in needed:
                continue
            row["family_counts"] = parse_family_counts(row["umi_family_counts"])
            result[row["sequence_id"]] = row
    missing = needed - set(result)
    if missing:
        raise ValueError("%d required original sequences are absent from metadata; first=%s" % (
            len(missing), sorted(missing)[0]
        ))
    return result


def rejection_reason(row: dict, threshold: int, args: argparse.Namespace) -> str:
    if as_int(row, "pass_highconf_%dbp" % threshold):
        return "STRICT_PASS"
    if not as_int(row, "pass_length_%dbp" % threshold):
        return "EFFECTIVE_ARM_BELOW_%dBP" % threshold
    if as_int(row, "full_human_like"):
        return "FULL_LENGTH_HUMAN_LIKE"
    if as_int(row, "human_nh") != 1:
        return "HUMAN_MULTIMAP_NH_NOT_1"
    if as_int(row, "human_mapq") < args.min_human_mapq:
        return "HUMAN_MAPQ_BELOW_%d" % args.min_human_mapq
    if as_int(row, "hpv_technical_overlap_bases") or as_int(row, "human_technical_overlap_bases"):
        return "TERMINAL_TECHNICAL_OVERLAP_RESCUE_CANDIDATE"
    return "OTHER_MAPPING_FILTER"


def evidence_rank(row: dict, thresholds: Sequence[int], source: str) -> Tuple[int, int, int, int, int]:
    return (
        1 if source == "STRICT" else 0,
        sum(as_int(row, "pass_highconf_%dbp" % threshold) for threshold in thresholds),
        as_int(row, "human_mapq"),
        min(as_int(row, "hpv_effective_match_bases"), as_int(row, "human_effective_match_bases")),
        -as_int(row, "junction_gap_bases"),
    )


QUALITY_FLAGS = (
    "pass_length_legacy", "pass_exact_length", "pass_highconf_legacy", "pass_highconf_exact",
    "pass_highconf_legacy_hpv_mapq_strict", "pass_highconf_exact_hpv_mapq_strict",
)
LEGACY_FALLBACK = {"pass_length_legacy": "pass_length", "pass_highconf_legacy": "pass_highconf",
                   "pass_highconf_legacy_hpv_mapq_strict": "pass_highconf_hpv_mapq_strict"}


def quality_flag(row, name, threshold):
    key = "%s_%dbp" % (name, threshold)
    if key in row:
        return as_int(row, key)
    return as_int(row, "%s_%dbp" % (LEGACY_FALLBACK.get(name, name), threshold))


def refresh_exact_flags(rows, thresholds, args):
    """Rescore saved alignment-quality audit rows without requiring new BAMs."""
    for row in rows:
        if "hpv_alignment_metrics_status" not in row:
            continue
        arms = [{field: row.get(prefix + "_" + field) for field in ARM_QUALITY_FIELDS}
                for prefix in ("hpv", "human")]
        identity, anchor = alignment_quality_decisions(args, *arms)
        row["pass_identity"] = int(identity)
        row["pass_junction_anchor"] = int(anchor)
        strict_mapq_pass = args.strict_hpv_min_mapq <= as_int(row, "hpv_mapq") < 255
        row["pass_hpv_mapq_strict"] = int(strict_mapq_pass)
        row["hpv_mapq_pass"] = int(as_int(row, "hpv_mapq") >= args.min_hpv_mapq)
        for threshold in thresholds:
            exact_length = all(arm_value_at_least(arm["effective_exact_match_bases"], threshold) for arm in arms)
            exact_pass = exact_length and identity and bool(as_int(row, "mapping_confident")) and (
                not args.enable_junction_anchor_filter or anchor)
            row["pass_exact_length_%dbp" % threshold] = int(exact_length)
            row["pass_highconf_exact_%dbp" % threshold] = int(exact_pass)
            row["pass_highconf_exact_hpv_mapq_strict_%dbp" % threshold] = int(exact_pass and strict_mapq_pass)
            row["pass_highconf_legacy_hpv_mapq_strict_%dbp" % threshold] = int(
                quality_flag(row, "pass_highconf_legacy", threshold) and strict_mapq_pass)


def normalize_evidence(
    strict_rows: Sequence[dict],
    rescue_rows: Sequence[dict],
    rescue_map: Dict[str, List[dict]],
    thresholds: Sequence[int],
    primary_threshold: int,
    method: str = "legacy",
) -> Tuple[List[dict], Set[str]]:
    highconf = "pass_highconf_" + method
    grouped: Dict[Tuple[str, str], dict] = {}
    needed_originals: Set[str] = set()

    def consider(
        row: dict,
        source: str,
        normalized_id: str,
        original_ids: Set[str],
        normalization_type: str,
        offsets: Optional[Dict[str, int]] = None,
    ) -> None:
        if not quality_flag(row, highconf, primary_threshold):
            return
        needed_originals.update(original_ids)
        key = (row["event_id"], normalized_id)
        state = grouped.get(key)
        legacy_rank = evidence_rank(row, thresholds, source)
        rank = (sum(quality_flag(row, highconf, t) for t in thresholds), legacy_rank) if method == "exact" else legacy_rank
        if state is None:
            state = {
                "best": dict(row), "best_rank": rank, "sources": set(),
                "normalization_types": set(), "aligned_ids": set(),
                "original_ids": set(), "original_ids_by_source": defaultdict(set),
                "originals_by_threshold": defaultdict(set), "strict_originals_by_threshold": defaultdict(set),
                "intervals_by_original": defaultdict(set), "alignment_ids": set(),
                "quality_flags": defaultdict(int), "originals_by_threshold_source": defaultdict(set),
                "legacy_originals": defaultdict(set), "legacy_strict_originals": defaultdict(set),
            }
            grouped[key] = state
        elif rank > state["best_rank"]:
            state["best"] = dict(row)
            state["best_rank"] = rank
        state["sources"].add(source)
        state["normalization_types"].add(normalization_type)
        state["aligned_ids"].add(row["sequence_id"])
        state["original_ids"].update(original_ids)
        state["original_ids_by_source"][source].update(original_ids)
        if row.get("hpv_alignment_id"):
            state["alignment_ids"].add(row["hpv_alignment_id"])
        for sid in original_ids:
            if "hpv_query_end0" in row:
                offset = offsets.get(sid, 0) if offsets else 0
                state["intervals_by_original"][sid].add(
                    (as_int(row, "hpv_query_start0") + offset, as_int(row, "hpv_query_end0") + offset)
                )
        for threshold in thresholds:
            for flag in QUALITY_FLAGS:
                state["quality_flags"][flag, threshold] |= quality_flag(row, flag, threshold)
            if quality_flag(row, "pass_highconf_legacy", threshold):
                state["legacy_originals"][threshold].update(original_ids)
            if quality_flag(row, "pass_highconf_legacy_hpv_mapq_strict", threshold):
                state["legacy_strict_originals"][threshold].update(original_ids)
            if quality_flag(row, highconf, threshold):
                state["originals_by_threshold"][threshold].update(original_ids)
                state["originals_by_threshold_source"][threshold, source].update(original_ids)
            if quality_flag(row, highconf + "_hpv_mapq_strict", threshold):
                state["strict_originals_by_threshold"][threshold].update(original_ids)

    for row in strict_rows:
        consider(row, "STRICT", row["sequence_id"], {row["sequence_id"]}, "FULL_LENGTH")
    for row in rescue_rows:
        mappings = rescue_map.get(row["sequence_id"])
        if mappings is None:
            raise ValueError("Rescue evidence ID absent from V3 rescue map: %s" % row["sequence_id"])
        normalized_ids = {mapping["normalized_sequence_id"] for mapping in mappings}
        consider(
            row, "RESCUED_AFTER_TERMINAL_TRIM", next(iter(normalized_ids)),
            {mapping["original_sequence_id"] for mapping in mappings}, "TERMINAL_TRIMMED",
            {mapping["original_sequence_id"]: as_int(mapping, "trim_start0") for mapping in mappings},
        )

    output: List[dict] = []
    for (event_id, normalized_id), state in sorted(grouped.items()):
        out = dict(state["best"])
        out["event_id"] = event_id
        out["sequence_id"] = normalized_id
        out["evidence_sources"] = ";".join(sorted(state["sources"]))
        out["normalization_types"] = ";".join(sorted(state["normalization_types"]))
        out["aligned_sequence_ids"] = ";".join(sorted(state["aligned_ids"]))
        out["original_sequence_count"] = len(state["original_ids"])
        out["strict_original_sequence_count"] = len(state["original_ids_by_source"]["STRICT"])
        out["rescued_original_sequence_count"] = len(
            state["original_ids_by_source"]["RESCUED_AFTER_TERMINAL_TRIM"]
        )
        for threshold in thresholds:
            for flag in QUALITY_FLAGS:
                out["%s_%dbp" % (flag, threshold)] = state["quality_flags"][flag, threshold]
            out["pass_length_%dbp" % threshold] = out["pass_length_legacy_%dbp" % threshold]
            out["pass_highconf_%dbp" % threshold] = out["pass_highconf_legacy_%dbp" % threshold]
            out["pass_highconf_hpv_mapq_strict_%dbp" % threshold] = out[
                "pass_highconf_legacy_hpv_mapq_strict_%dbp" % threshold]
            out["pass_highconf_selected_%dbp" % threshold] = int(bool(state["originals_by_threshold"][threshold]))
            out["pass_highconf_selected_hpv_mapq_strict_%dbp" % threshold] = int(
                bool(state["strict_originals_by_threshold"][threshold]))
        out["_originals_by_threshold_source"] = state["originals_by_threshold_source"]
        out["_legacy_originals"] = state["legacy_originals"]
        out["_legacy_strict_originals"] = state["legacy_strict_originals"]
        out["_originals_by_threshold"] = state["originals_by_threshold"]
        out["_strict_originals_by_threshold"] = state["strict_originals_by_threshold"]
        out["_intervals_by_original"] = state["intervals_by_original"]
        out["_alignment_ids"] = state["alignment_ids"]
        out["hpv_alignment_ids"] = join_values(state["alignment_ids"])
        out["pass_hpv_mapq_strict"] = int(any(state["strict_originals_by_threshold"].values())
                                          or as_int(out, "pass_hpv_mapq_strict"))
        out["_original_ids"] = state["original_ids"]
        out["_original_ids_by_source"] = state["original_ids_by_source"]
        output.append(out)
    return output, needed_originals


def normalized_sequence_bases(
    sequence_id: str,
    rows: Sequence[dict],
    original_metadata: Dict[str, dict],
    rescue_map: Dict[str, List[dict]],
) -> str:
    candidates: Set[str] = set()
    for row in rows:
        for original_id in row["_original_ids_by_source"]["STRICT"]:
            candidates.add(original_metadata[original_id]["sequence"].upper())
        for aligned_id in row["aligned_sequence_ids"].split(";"):
            for mapping in rescue_map.get(aligned_id, []):
                original = original_metadata[mapping["original_sequence_id"]]["sequence"].upper()
                candidates.add(original[as_int(mapping, "trim_start0"):as_int(mapping, "trim_end0")])
    if len(candidates) != 1:
        raise ValueError("Normalized sequence ID resolves to %d different base strings: %s" % (
            len(candidates), sequence_id
        ))
    sequence = next(iter(candidates))
    expected_id = "SEQ_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()
    if expected_id != sequence_id:
        raise ValueError("Normalized sequence hash mismatch: %s != %s" % (sequence_id, expected_id))
    return sequence


def aggregate_metadata(original_ids: Set[str], metadata: Dict[str, dict], sequence: str) -> dict:
    families: Counter[str] = Counter()
    for original_id in original_ids:
        families.update(metadata[original_id]["family_counts"])
    unique_umis = {family.split("|", 1)[-1] for family in families}
    first = metadata[next(iter(original_ids))]
    return {
        "sample": first["sample"],
        "sequence_length": len(sequence),
        "raw_read_count": sum(as_int(metadata[item], "raw_read_count") for item in original_ids),
        "umi_eligible_read_count": sum(
            as_int(metadata[item], "umi_eligible_read_count") for item in original_ids
        ),
        "unique_umi_count": len(unique_umis),
        "exact_umi_family_count": len(families),
        "family_counts": dict(families),
        "tube_A_read_count": sum(as_int(metadata[item], "tube_A_read_count") for item in original_ids),
        "tube_B_read_count": sum(as_int(metadata[item], "tube_B_read_count") for item in original_ids),
        "unknown_tube_read_count": sum(
            as_int(metadata[item], "unknown_tube_read_count") for item in original_ids
        ),
        "missing_raw_id_count": sum(
            as_int(metadata[item], "missing_raw_id_count") for item in original_ids
        ),
        "ambiguous_read_id_count": sum(
            as_int(metadata[item], "ambiguous_read_id_count") for item in original_ids
        ),
        "sequence": sequence,
    }


def build_sequence_metadata(
    evidence: Sequence[dict],
    original_metadata: Dict[str, dict],
    rescue_map: Dict[str, List[dict]],
) -> Tuple[Dict[str, dict], List[dict]]:
    rows_by_sequence: DefaultDict[str, List[dict]] = defaultdict(list)
    for row in evidence:
        rows_by_sequence[row["sequence_id"]].append(row)
    normalized: Dict[str, dict] = {}
    member_rows: List[dict] = []
    map_by_pair: Dict[Tuple[str, str], dict] = {}
    for mappings in rescue_map.values():
        for mapping in mappings:
            map_by_pair[(mapping["normalized_sequence_id"], mapping["original_sequence_id"])] = mapping

    for sequence_id, rows in sorted(rows_by_sequence.items()):
        original_ids = set(item for row in rows for item in row["_original_ids"])
        sequence = normalized_sequence_bases(sequence_id, rows, original_metadata, rescue_map)
        meta = aggregate_metadata(original_ids, original_metadata, sequence)
        meta["sequence_id"] = sequence_id
        normalized[sequence_id] = meta
        sources_by_original: DefaultDict[str, Set[str]] = defaultdict(set)
        for row in rows:
            for source, ids in row["_original_ids_by_source"].items():
                for original_id in ids:
                    sources_by_original[original_id].add(source)
        for original_id in sorted(original_ids):
            original = original_metadata[original_id]
            mapping = map_by_pair.get((sequence_id, original_id))
            if mapping is None:
                trim_start0, trim_end0 = 0, len(original["sequence"])
                normalization_type = "FULL_LENGTH"
                removed_left = removed_right = 0
            else:
                trim_start0 = as_int(mapping, "trim_start0")
                trim_end0 = as_int(mapping, "trim_end0")
                normalization_type = "TERMINAL_TRIMMED"
                removed_left = as_int(mapping, "removed_left_bases")
                removed_right = as_int(mapping, "removed_right_bases")
            member_rows.append({
                "sample": original["sample"],
                "sequence_id": sequence_id,
                "original_sequence_id": original_id,
                "normalization_type": normalization_type,
                "evidence_sources": ";".join(sorted(sources_by_original[original_id])),
                "trim_start0": trim_start0,
                "trim_end0": trim_end0,
                "original_length": len(original["sequence"]),
                "normalized_length": len(sequence),
                "removed_left_bases": removed_left,
                "removed_right_bases": removed_right,
                "raw_read_count": original["raw_read_count"],
                "umi_eligible_read_count": original["umi_eligible_read_count"],
                "exact_umi_family_count": len(original["family_counts"]),
                "technical_intervals0": original["technical_intervals0"],
                "technical_bases": original["technical_bases"],
            })
    return normalized, member_rows


def hamming_distance(left: str, right: str, max_distance: int) -> int:
    if len(left) != len(right):
        return max_distance + 1
    distance = 0
    for a, b in zip(left, right):
        if a != b:
            distance += 1
            if distance > max_distance:
                break
    return distance


def directional_umi_assignments(counts: Dict[str, int], max_distance: int) -> Dict[str, str]:
    """Count-aware directional clustering; exact UMI counts remain the primary result."""
    if max_distance <= 0:
        return dict((umi, umi) for umi in counts)
    ordered = sorted(counts, key=lambda umi: (-counts[umi], umi))
    rank = {umi: index for index, umi in enumerate(ordered)}
    alphabets = defaultdict(set)
    if max_distance == 1:
        for umi in ordered:
            for offset, base in enumerate(umi):
                alphabets[len(umi), offset].add(base)
    assigned: Dict[str, str] = {}
    for root in ordered:
        if root in assigned:
            continue
        assigned[root] = root
        queue = deque([root])
        while queue:
            parent = queue.popleft()
            if max_distance == 1:
                neighbors = []
                for offset, original in enumerate(parent):
                    for base in alphabets[len(parent), offset] - {original}:
                        neighbor = parent[:offset] + base + parent[offset + 1:]
                        if neighbor in rank:
                            neighbors.append(neighbor)
                children = sorted(neighbors, key=rank.__getitem__)
            else:
                children = ordered
            for child in children:
                if child in assigned:
                    continue
                if counts[parent] < 2 * counts[child] - 1:
                    continue
                if max_distance == 1 or hamming_distance(parent, child, max_distance) <= max_distance:
                    assigned[child] = root
                    queue.append(child)
    return assigned


def corrected_family_count(family_counts: Dict[str, int], _max_distance: int) -> int:
    # Quality-passing roots remain separate. Attaching a low-quality child
    # adds supporting evidence without creating a new family.
    return len(family_counts)


def event_tier(raw_reads: int, exact_umi_families: int, args: argparse.Namespace) -> str:
    if raw_reads >= args.main_min_raw_reads and exact_umi_families >= args.main_min_umi_families:
        return "MAIN"
    if raw_reads >= args.candidate_min_raw_reads and exact_umi_families >= args.candidate_min_umi_families:
        return "CANDIDATE"
    if exact_umi_families == 0:
        return "REVIEW_UMI0"
    return "REVIEW_LOW_SUPPORT"


def support_band(max_threshold: int, primary: int) -> str:
    if max_threshold >= 50:
        return "50BP"
    if max_threshold >= 40:
        return "40BP_ONLY"
    return "%dBP_ONLY" % primary


def aggregate_events(
    evidence_rows: Sequence[dict],
    thresholds: Sequence[int],
    args: argparse.Namespace,
) -> Tuple[List[dict], List[dict], List[dict]]:
    grouped: DefaultDict[str, List[dict]] = defaultdict(list)
    events_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    for row in evidence_rows:
        grouped[row["event_id"]].append(row)
        events_by_sequence[row["sequence_id"]].add(row["event_id"])
    for row in evidence_rows:
        row["multi_event_sequence"] = int(len(events_by_sequence[row["sequence_id"]]) > 1)

    events: List[dict] = []
    exact_umi_rows: List[dict] = []
    corrected_umi_rows: List[dict] = []
    primary = args.primary_threshold
    for event_id, rows in grouped.items():
        first = rows[0]
        event = dict((key, first[key]) for key in EVENT_BASE_COLUMNS if key != "max_junction_gap_bases")
        genes = {gene for row in rows for gene in row["genes"].split("|") if gene}
        if len(genes) > 1:
            genes.discard("INTERGENIC")
        event["genes"] = "|".join(sorted(genes)) or "INTERGENIC"
        event["max_junction_gap_bases"] = max(as_int(row, "junction_gap_bases") for row in rows)
        sources = {source for row in rows for source in row["evidence_sources"].split(";") if source}
        event["evidence_sources"] = ";".join(sorted(sources))

        for threshold in thresholds:
            passing = [row for row in rows if as_int(row, "pass_highconf_selected_%dbp" % threshold)]
            raw, eligible, families = count_originals(
                original_ids(passing, threshold), rows[0]["_original_metadata"]
            )
            event["unique_sequences_%dbp" % threshold] = len(passing)
            event["raw_reads_%dbp" % threshold] = raw
            event["umi_eligible_reads_%dbp" % threshold] = eligible
            event["unique_umi_families_%dbp" % threshold] = len(families)
            event["corrected_umi_families_%dbp" % threshold] = corrected_family_count(
                families, args.umi_correction_distance
            )

        for source_name, source_value in (
            ("strict", "STRICT"), ("rescued", "RESCUED_AFTER_TERMINAL_TRIM")
        ):
            source_rows = [
                row for row in rows
                if row["_original_ids_by_source"][source_value]
                and as_int(row, "pass_highconf_selected_%dbp" % primary)
            ]
            source_originals = set(
                original_id for row in source_rows
                for original_id in row["_original_ids_by_source"][source_value]
            )
            source_raw, _, source_family_counts = count_originals(source_originals, first["_original_metadata"])
            event["%s_unique_sequences_%dbp" % (source_name, primary)] = len(source_rows)
            event["%s_original_sequences_%dbp" % (source_name, primary)] = len(source_originals)
            event["%s_raw_reads_%dbp" % (source_name, primary)] = source_raw
            event["%s_unique_umi_families_%dbp" % (source_name, primary)] = len(source_family_counts)

        max_supported = max(
            threshold for threshold in thresholds
            if as_int(event, "unique_sequences_%dbp" % threshold) > 0
        )
        event["max_supported_threshold"] = max_supported
        event["support_band"] = support_band(max_supported, primary)
        event["result_tier"] = event_tier(
            as_int(event, "raw_reads_%dbp" % primary),
            as_int(event, "unique_umi_families_%dbp" % primary), args,
        )
        event["report_class"] = "%s_%s" % (event["result_tier"], event["support_band"])
        event["ambiguous_sequence_count"] = sum(as_int(row, "_has_conflicting_events") for row in rows)
        event["requires_manual_review"] = int(
            event["result_tier"].startswith("REVIEW_")
            or event["support_band"] == "%dBP_ONLY" % primary
            or event["ambiguous_sequence_count"] > 0
        )
        events.append(event)

        family_support: DefaultDict[str, dict] = defaultdict(
            lambda: {"read_count": 0, "sequence_ids": set(), "sources": set()}
        )
        for row in rows:
            for source, originals in row["_original_ids_by_source"].items():
                for sid in originals:
                    for family in first["_original_metadata"][sid]["family_counts"]:
                        support = family_support[family]
                        support["sequence_ids"].add(row["sequence_id"])
                        support["sources"].add(source)
        _, _, counts = count_originals(original_ids(rows, primary), first["_original_metadata"])
        for family, count in counts.items():
            family_support[family]["read_count"] = count
        profiles = []
        for sequence_id in original_ids(rows, primary):
            for tube, fragment, umi, status, qualities in json.loads(
                first["_original_metadata"][sequence_id]["umi_quality_profiles"]
            ):
                profiles.append(dict(tube=tube, fragment_id=fragment, umi_sequence=umi,
                                     umi_quality_status=status,
                                     _quality_profiles=tuple(map(int, qualities.split(",")))))
        valid, corrections = quality_aware_families(profiles)
        expected = {tuple(family.split("|", 1)) for family in counts}
        if valid != expected:
            raise ValueError("Quality-passing UMI profiles disagree with event support: " + event_id)
        corrected_support: DefaultDict[Tuple[str, str], dict] = defaultdict(
            lambda: {"read_count": 0, "sequence_ids": set(), "sources": set(), "umis": set()}
        )
        for family, support in sorted(family_support.items()):
            tube, umi = family.split("|", 1) if "|" in family else ("UNKNOWN", family)
            if (tube, umi) not in valid:
                continue
            corrected = umi
            exact_umi_rows.append({
                "sample": first["sample"], "event_id": event_id, "tube": tube, "umi": umi,
                "family_read_count": support["read_count"],
                "supporting_sequence_count": len(support["sequence_ids"]),
                "evidence_sources": ";".join(sorted(support["sources"])),
                "corrected_umi": corrected,
            })
            target = corrected_support[(tube, corrected)]
            target["read_count"] += support["read_count"]
            target["sequence_ids"].update(support["sequence_ids"])
            target["sources"].update(support["sources"])
            target["umis"].add(umi)
        for (tube, child), parent in corrections.items():
            corrected_support[(tube, parent)]["umis"].add(child)
        for (tube, corrected), support in sorted(corrected_support.items()):
            corrected_umi_rows.append({
                "sample": first["sample"], "event_id": event_id, "tube": tube,
                "corrected_umi": corrected, "member_exact_umi_count": len(support["umis"]),
                "member_exact_umis": ";".join(sorted(support["umis"])),
                "family_read_count": support["read_count"],
                "supporting_sequence_count": len(support["sequence_ids"]),
                "evidence_sources": ";".join(sorted(support["sources"])),
            })

    events.sort(key=lambda row: (
        {"MAIN": 0, "CANDIDATE": 1, "REVIEW_LOW_SUPPORT": 2, "REVIEW_UMI0": 3}[row["result_tier"]],
        -as_int(row, "unique_umi_families_%dbp" % primary),
        -as_int(row, "raw_reads_%dbp" % primary), row["human_chr"],
        as_int(row, "human_breakpoint_1based"),
    ))
    return events, exact_umi_rows, corrected_umi_rows


def event_columns(thresholds: Sequence[int], primary: int) -> List[str]:
    source_counts = [
        "%s_%s_%dbp" % (source, measure, primary)
        for source in ("strict", "rescued")
        for measure in (
            "unique_sequences", "original_sequences", "raw_reads", "unique_umi_families"
        )
    ]
    counts = [
        name for threshold in thresholds
        for name in (
            "unique_sequences_%dbp" % threshold, "raw_reads_%dbp" % threshold,
            "umi_eligible_reads_%dbp" % threshold, "unique_umi_families_%dbp" % threshold,
            "corrected_umi_families_%dbp" % threshold,
        )
    ]
    return EVENT_BASE_COLUMNS + [
        "evidence_sources", "result_tier", "support_band", "report_class",
        "max_supported_threshold", "ambiguous_sequence_count", "requires_manual_review",
    ] + source_counts + counts


def circular_distance(left: int, right: int, length: int) -> int:
    direct = abs(left - right)
    return min(direct, length - direct) if length > 0 else direct


def cluster_events(events: Sequence[dict], args: argparse.Namespace) -> List[List[dict]]:
    grouped: DefaultDict[Tuple[str, ...], List[dict]] = defaultdict(list)
    for event in events:
        key = (
            event["hpv_type"], event["hpv_ref"], event["hpv_strand"], event["hpv_breakend_side"],
            event["human_chr"], event["human_strand"], event["human_breakend_side"],
            event["query_orientation"],
        )
        grouped[key].append(event)
    clusters: List[List[dict]] = []
    for values in grouped.values():
        local: List[List[dict]] = []
        for event in sorted(values, key=lambda row: (
            as_int(row, "human_breakpoint_1based"), as_int(row, "hpv_breakpoint_1based"), row["event_id"]
        )):
            eligible: List[Tuple[int, int]] = []
            for index, cluster in enumerate(local):
                if all(
                    abs(as_int(event, "human_breakpoint_1based") - as_int(other, "human_breakpoint_1based"))
                    <= args.locus_human_window
                    and circular_distance(
                        as_int(event, "hpv_breakpoint_1based"),
                        as_int(other, "hpv_breakpoint_1based"),
                        as_int(event, "hpv_ref_length"),
                    ) <= args.locus_hpv_window
                    for other in cluster
                ):
                    representative = cluster[0]
                    distance = (
                        abs(as_int(event, "human_breakpoint_1based") - as_int(representative, "human_breakpoint_1based"))
                        + circular_distance(
                            as_int(event, "hpv_breakpoint_1based"),
                            as_int(representative, "hpv_breakpoint_1based"),
                            as_int(event, "hpv_ref_length"),
                        )
                    )
                    eligible.append((distance, index))
            if eligible:
                local[min(eligible)[1]].append(event)
            else:
                local.append([event])
        clusters.extend(local)
    return clusters


def aggregate_loci(
    events: Sequence[dict], evidence: Sequence[dict],
    thresholds: Sequence[int], args: argparse.Namespace,
) -> List[dict]:
    evidence_by_event: DefaultDict[str, List[dict]] = defaultdict(list)
    for row in evidence:
        evidence_by_event[row["event_id"]].append(row)
    loci: List[dict] = []
    primary = args.primary_threshold
    for cluster in cluster_events(events, args):
        event_ids = {event["event_id"] for event in cluster}
        representative = max(cluster, key=lambda row: (
            as_int(row, "unique_umi_families_%dbp" % primary),
            as_int(row, "raw_reads_%dbp" % primary), row["event_id"],
        ))
        digest = hashlib.sha256(";".join(sorted(event_ids)).encode("ascii")).hexdigest()[:20]
        rows = [row for event_id in event_ids for row in evidence_by_event[event_id]]
        genes = {gene for event in cluster for gene in event["genes"].split("|") if gene}
        if len(genes) > 1:
            genes.discard("INTERGENIC")
        locus = {
            "sample": representative["sample"], "locus_id": "LOC_" + digest,
            "exact_event_ids": ";".join(sorted(event_ids)), "exact_event_count": len(event_ids),
            "representative_event_id": representative["event_id"],
            "hpv_type": representative["hpv_type"], "hpv_ref": representative["hpv_ref"],
            "hpv_ref_length": representative["hpv_ref_length"],
            "hpv_breakpoint_1based": representative["hpv_breakpoint_1based"],
            "hpv_breakpoint_min1": min(as_int(item, "hpv_breakpoint_1based") for item in cluster),
            "hpv_breakpoint_max1": max(as_int(item, "hpv_breakpoint_1based") for item in cluster),
            "hpv_strand": representative["hpv_strand"],
            "hpv_breakend_side": representative["hpv_breakend_side"],
            "human_chr": representative["human_chr"],
            "human_breakpoint_1based": representative["human_breakpoint_1based"],
            "human_breakpoint_min1": min(as_int(item, "human_breakpoint_1based") for item in cluster),
            "human_breakpoint_max1": max(as_int(item, "human_breakpoint_1based") for item in cluster),
            "human_breakpoint_start0": as_int(representative, "human_breakpoint_1based") - 1,
            "human_breakpoint_end0": representative["human_breakpoint_1based"],
            "human_strand": representative["human_strand"],
            "human_breakend_side": representative["human_breakend_side"],
            "genes": "|".join(sorted(genes)) or "INTERGENIC",
            "query_orientation": representative["query_orientation"],
            "evidence_sources": ";".join(sorted({
                source for item in cluster for source in item["evidence_sources"].split(";") if source
            })),
        }
        for threshold in thresholds:
            by_sequence: Dict[str, dict] = {}
            for row in rows:
                if not as_int(row, "pass_highconf_selected_%dbp" % threshold):
                    continue
                by_sequence.setdefault(row["sequence_id"], row)
            passing = list(by_sequence.values())
            raw, eligible, families = count_originals(
                original_ids(rows, threshold), rows[0]["_original_metadata"]
            )
            locus["unique_sequences_%dbp" % threshold] = len(passing)
            locus["raw_reads_%dbp" % threshold] = raw
            locus["umi_eligible_reads_%dbp" % threshold] = eligible
            locus["unique_umi_families_%dbp" % threshold] = len(families)
            locus["corrected_umi_families_%dbp" % threshold] = corrected_family_count(
                families, args.umi_correction_distance
            )
        max_supported = max(
            threshold for threshold in thresholds
            if as_int(locus, "unique_sequences_%dbp" % threshold) > 0
        )
        locus["max_supported_threshold"] = max_supported
        locus["support_band"] = support_band(max_supported, primary)
        locus["result_tier"] = event_tier(
            as_int(locus, "raw_reads_%dbp" % primary),
            as_int(locus, "unique_umi_families_%dbp" % primary), args,
        )
        locus["report_class"] = "%s_%s" % (locus["result_tier"], locus["support_band"])
        locus["ambiguous_sequence_count"] = len({
            row["sequence_id"] for row in rows if as_int(row, "multi_event_sequence")
        })
        locus["requires_manual_review"] = int(
            locus["result_tier"].startswith("REVIEW_")
            or locus["support_band"] == "%dBP_ONLY" % primary
            or locus["ambiguous_sequence_count"] > 0
        )
        loci.append(locus)
    loci.sort(key=lambda row: (
        {"MAIN": 0, "CANDIDATE": 1, "REVIEW_LOW_SUPPORT": 2, "REVIEW_UMI0": 3}[row["result_tier"]],
        -as_int(row, "unique_umi_families_%dbp" % primary),
        -as_int(row, "raw_reads_%dbp" % primary), row["human_chr"],
        as_int(row, "human_breakpoint_1based"),
    ))
    return loci


def locus_columns(thresholds: Sequence[int]) -> List[str]:
    base = [
        "sample", "locus_id", "exact_event_ids", "exact_event_count", "representative_event_id",
        "hpv_type", "hpv_ref", "hpv_ref_length", "hpv_breakpoint_1based",
        "hpv_breakpoint_min1", "hpv_breakpoint_max1", "hpv_strand", "hpv_breakend_side",
        "human_chr", "human_breakpoint_1based", "human_breakpoint_min1",
        "human_breakpoint_max1", "human_breakpoint_start0", "human_breakpoint_end0",
        "human_strand", "human_breakend_side", "genes", "query_orientation",
        "evidence_sources", "result_tier", "support_band", "report_class",
        "max_supported_threshold", "ambiguous_sequence_count", "requires_manual_review",
    ]
    counts = [
        name for threshold in thresholds
        for name in (
            "unique_sequences_%dbp" % threshold, "raw_reads_%dbp" % threshold,
            "umi_eligible_reads_%dbp" % threshold, "unique_umi_families_%dbp" % threshold,
            "corrected_umi_families_%dbp" % threshold,
        )
    ]
    return base + counts


def write_tsv(path: Path, rows: Iterable[dict], columns: Sequence[str], gzip_output: bool = False) -> None:
    tmp = Path(str(path) + ".tmp")
    opener = gzip.open if gzip_output else open
    mode = "wt" if gzip_output else "w"
    with opener(tmp, mode, encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp, path)



EVENT_QUALITY_FIELDS = [
    "%s_max_%s" % (prefix, field)
    for prefix in ("hpv", "human")
    for field in ("effective_exact_match_bases", "alignment_identity", "biological_identity",
                  "junction_exact_anchor_bases")
]


def event_quality(rows):
    result = {}
    for key in EVENT_QUALITY_FIELDS:
        prefix, field = key.split("_max_", 1)
        measure = float if "identity" in field else int
        values = [measure(row[prefix + "_" + field]) for row in rows
                  if row.get(prefix + "_" + field) not in (None, "")]
        result[key] = max(values) if values else ""
    return result


def annotate_group_context(evidence, metadata, thresholds, args):
    clusters, by_event, flags_by_original = group_events(evidence)
    groups, details = summarize_groups(clusters, by_event, thresholds, args.primary_threshold, metadata,
                                       corrected_family_count, args.umi_correction_distance)
    groups_by_id = {group["fusion_group_id"]: group for group in groups}
    for row in evidence:
        for flag in FLAGS:
            row[flag] = int(any(flags_by_original[sid].get(flag, 0) for sid in row["_original_ids"]))
        row["_has_conflicting_events"] = int(bool(row["multiple_hpv_segments"] or row["multiple_human_breakpoints"]
                                                    or row["multiple_connection_directions"]))
        group = groups_by_id[details[row["event_id"]]["shared_evidence_group_id"]]
        row["shared_evidence_group_id"] = group["fusion_group_id"]
        row["hpv_alignment_count"] = group["hpv_alignment_count"]
        row["hpv_distinct_type_count"] = group["hpv_type_count"]
        row["hpv_distinct_position_count"] = len(group["hpv_specific_event_ids"].split(";"))
        row["hpv_type_list"] = group["hpv_type_list"]
        row["hpv_reference_list"] = group["hpv_reference_list"]
    return groups, details, by_event


def score_event_length_methods(strict_rows, rescue_rows, rescue_map, thresholds, args, out_dir, event_fields,
                               group_fields):
    events_by_method = {}
    method_rows = {}
    metadata_by_method = {}
    for method, label in (("legacy", "legacy_aligned"), ("exact", "exact_match")):
        evidence, ids = normalize_evidence(strict_rows, rescue_rows, rescue_map, thresholds, min(thresholds), method)
        meta = load_original_metadata(args.sequence_metadata, ids)
        metadata_by_method[method] = meta
        method_rows[method] = defaultdict(list)
        for row in evidence:
            row["_original_metadata"] = meta
            method_rows[method][row["event_id"]].append(row)
        primary_rows = [row for row in evidence if as_int(row, "pass_highconf_selected_%dbp" % args.primary_threshold)]
        # Re-normalize at the primary threshold so 20-bp-only records do not affect grouping or the tier.
        if min(thresholds) < args.primary_threshold:
            primary_rows, _ = normalize_evidence(strict_rows, rescue_rows, rescue_map,
                                                  thresholds, args.primary_threshold, method)
            for row in primary_rows:
                row["_original_metadata"] = meta
        groups, details, by_event = annotate_group_context(primary_rows, meta, thresholds, args)
        report_thresholds = [t for t in thresholds if t >= args.primary_threshold]
        events, _, _ = aggregate_events(primary_rows, report_thresholds, args)
        for event in events:
            rows = by_event[event["event_id"]]
            event.update(details[event["event_id"]])
            event.update(event_quality(rows))
            for flag in FLAGS:
                event[flag] = max(row[flag] for row in rows)
            add_strict_event_counts(event, rows, thresholds, meta, args)
        events_by_method[method] = {event["event_id"]: event for event in events}
        write_tsv(out_dir / ("%s.fusion_events.%s.tsv" % (args.sample, label)), events, event_fields)
        write_tsv(out_dir / ("%s.fusion_events.hpv_grouped.%s.tsv" % (args.sample, label)), groups, group_fields)

    by_raw_event = defaultdict(list)
    for records in (strict_rows, rescue_rows):
        for row in records:
            by_raw_event[row["event_id"]].append(row)
    results = []
    totals = {}
    for t in thresholds:
        stats = Counter(legacy_events=0, exact_events=0, lost_events=0, gained_events=0)
        for eid in sorted(method_rows["legacy"].keys() | method_rows["exact"].keys()):
            record = {"sample": args.sample, "event_id": eid, "threshold_bp": t}
            raw_rows = by_raw_event[eid]
            for field in ("hpv_type", "hpv_ref", "hpv_breakpoint_1based", "human_chr", "human_breakpoint_1based"):
                record[field] = raw_rows[0][field]
            for method in ("legacy", "exact"):
                rows = method_rows[method].get(eid, [])
                meta = metadata_by_method[method]
                ids = original_ids(rows, t)
                reads, _, families = count_originals(ids, meta)
                record[method + "_pass"] = int(bool(ids))
                record[method + "_raw_reads"] = reads
                record[method + "_exact_umi"] = len(families)
                record[method + "_corrected_umi"] = corrected_family_count(families, args.umi_correction_distance)
                record[method + "_tier"] = event_tier(reads, len(families), args) if ids else ""
                for label, source in (("strict", "STRICT"), ("rescued", "RESCUED_AFTER_TERMINAL_TRIM")):
                    source_ids = {sid for row in rows for sid in row["_originals_by_threshold_source"].get((t, source), ())}
                    source_reads, _, source_umi = count_originals(source_ids, meta)
                    record["%s_%s_reads" % (method, label)] = source_reads
                    record["%s_%s_exact_umi" % (method, label)] = len(source_umi)
                names = events_by_method[method].get(eid, {}).get("hpv_type_list", record["hpv_type"])
                record[method + "_primary_group_hpv_types"] = names if eid in events_by_method[method] else ""
            if not (record["legacy_pass"] or record["exact_pass"]):
                continue
            reasons = set()
            for row in raw_rows:
                if not quality_flag(row, "pass_highconf_legacy", t) or quality_flag(row, "pass_highconf_exact", t):
                    continue
                if any(row.get(prefix + "_alignment_metrics_status") != "ok" for prefix in ("hpv", "human")):
                    reasons.add("METRICS_UNAVAILABLE_OR_INCONSISTENT")
                else:
                    if not quality_flag(row, "pass_exact_length", t):
                        reasons.add("EXACT_LENGTH_BELOW_THRESHOLD")
                    if not as_int(row, "pass_identity"):
                        reasons.add("IDENTITY_BELOW_THRESHOLD")
                    if args.enable_junction_anchor_filter and not as_int(row, "pass_junction_anchor"):
                        reasons.add("JUNCTION_ANCHOR_BELOW_THRESHOLD_OR_UNAVAILABLE")
            record["legacy_evidence_failed_exact_reasons"] = join_values(reasons)
            for reason in reasons:
                stats[("lost_" if not record["exact_pass"] else "retained_with_filtered_evidence_") + reason] += 1
            stats["legacy_events"] += record["legacy_pass"]
            stats["exact_events"] += record["exact_pass"]
            stats["lost_events"] += int(record["legacy_pass"] and not record["exact_pass"])
            stats["gained_events"] += int(record["exact_pass"] and not record["legacy_pass"])
            stats["main_to_candidate_or_review"] += int(record["legacy_tier"] == "MAIN"
                                                        and record["exact_pass"] and record["exact_tier"] != "MAIN")
            results.append(record)
        totals[str(t)] = dict(stats)
    columns = ["sample", "event_id", "threshold_bp", "hpv_type", "hpv_ref", "hpv_breakpoint_1based",
               "human_chr", "human_breakpoint_1based"] + [
        "%s_%s" % (mode, key) for mode in ("legacy", "exact") for key in (
            "pass", "raw_reads", "exact_umi", "corrected_umi", "tier", "strict_reads", "strict_exact_umi",
            "rescued_reads", "rescued_exact_umi", "primary_group_hpv_types"
        )
    ] + ["legacy_evidence_failed_exact_reasons"]
    write_tsv(out_dir / (args.sample + ".fusion_events.length_method_comparison.tsv"), results, columns)
    return totals


def add_strict_event_counts(event, rows, thresholds, metadata, args):
    for threshold in thresholds:
        reads, _, families = count_originals(original_ids(rows, threshold, True), metadata)
        event["raw_reads_hpv_mapq_strict_%dbp" % threshold] = reads
        event["unique_umi_families_hpv_mapq_strict_%dbp" % threshold] = len(families)
        event["corrected_umi_families_hpv_mapq_strict_%dbp" % threshold] = corrected_family_count(
            families, args.umi_correction_distance)

def main() -> None:
    args = parse_args()
    validate_alignment_quality_arguments(args)
    active_method = length_method(args)
    thresholds = sorted(set(int(item) for item in args.thresholds.split(",") if item.strip()))
    if args.primary_threshold not in thresholds:
        raise ValueError("Primary threshold must be included in thresholds")
    if args.locus_human_window < 0 or args.locus_hpv_window < 0:
        raise ValueError("Locus windows cannot be negative")
    report_thresholds = [value for value in thresholds if value >= args.primary_threshold]
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    started = perf_counter()
    checkpoint = started
    timings = {}

    def timed(stage):
        nonlocal checkpoint
        now = perf_counter()
        timings[stage] = round(now - checkpoint, 3)
        print("[FINALIZE] %s %.2fs" % (stage, now - checkpoint), flush=True)
        checkpoint = now

    rescue_map = load_rescue_map(args.rescue_map) if args.rescue_map else {}
    if args.early_evidence:
        if not args.early_members or not args.rescue_map or args.rescue_evidence:
            raise ValueError("Early evidence requires --early-members and --rescue-map without --rescue-evidence")
        strict_rows, rescue_rows = split_early_evidence(
            read_evidence(args.early_evidence), args.early_members, rescue_map
        )
    else:
        strict_rows = read_evidence(args.strict_evidence)
        rescue_rows = read_evidence(args.rescue_evidence) if args.rescue_evidence else []
    timed("read_evidence_and_members")
    refresh_exact_flags(strict_rows, thresholds, args)
    refresh_exact_flags(rescue_rows, thresholds, args)
    evidence, needed_originals = normalize_evidence(
        strict_rows, rescue_rows, rescue_map, thresholds, args.primary_threshold, active_method
    )
    timed("normalize_evidence")
    original_metadata = load_original_metadata(args.sequence_metadata, needed_originals)
    timed("load_original_metadata")
    for row in evidence:
        row["_original_metadata"] = original_metadata
    sequence_metadata, member_rows = build_sequence_metadata(evidence, original_metadata, rescue_map)
    groups, details, by_event = annotate_group_context(evidence, original_metadata, thresholds, args)
    events, exact_umi_rows, corrected_umi_rows = aggregate_events(
        evidence, report_thresholds, args
    )
    for event in events:
        event.update(details[event["event_id"]])
        for flag in FLAGS:
            event[flag] = max(row[flag] for row in by_event[event["event_id"]])
        add_strict_event_counts(event, by_event[event["event_id"]], thresholds, original_metadata, args)
        event.update(event_quality(by_event[event["event_id"]]))
    loci = aggregate_loci(events, evidence, report_thresholds, args)
    for locus in loci:
        locus.update(event_quality([row for eid in locus["exact_event_ids"].split(";") for row in by_event[eid]]))

    timed("event_locus_group_and_umi")
    events_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    sources_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    normalization_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    original_ids_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    for row in evidence:
        events_by_sequence[row["sequence_id"]].add(row["event_id"])
        sources_by_sequence[row["sequence_id"]].update(row["evidence_sources"].split(";"))
        normalization_by_sequence[row["sequence_id"]].update(row["normalization_types"].split(";"))
        original_ids_by_sequence[row["sequence_id"]].update(row["_original_ids"])

    removed_by_sequence: Counter[str] = Counter()
    for member in member_rows:
        removed_by_sequence[member["sequence_id"]] += (
            as_int(member, "removed_left_bases") + as_int(member, "removed_right_bases")
        )
    sequence_rows: List[dict] = []
    for sequence_id, meta in sorted(sequence_metadata.items()):
        event_ids = events_by_sequence[sequence_id]
        sequence_rows.append({
            "sample": meta["sample"], "sequence_id": sequence_id,
            "event_ids": ";".join(sorted(event_ids)), "event_count": len(event_ids),
            "multi_event_sequence": int(len(event_ids) > 1),
            "evidence_sources": ";".join(sorted(sources_by_sequence[sequence_id])),
            "normalization_types": ";".join(sorted(normalization_by_sequence[sequence_id])),
            "original_sequence_count": len(original_ids_by_sequence[sequence_id]),
            "sequence_length": meta["sequence_length"], "raw_read_count": meta["raw_read_count"],
            "umi_eligible_read_count": meta["umi_eligible_read_count"],
            "unique_umi_count": meta["unique_umi_count"],
            "exact_umi_family_count": meta["exact_umi_family_count"],
            "tube_A_read_count": meta["tube_A_read_count"],
            "tube_B_read_count": meta["tube_B_read_count"],
            "unknown_tube_read_count": meta["unknown_tube_read_count"],
            "missing_raw_id_count": meta["missing_raw_id_count"],
            "ambiguous_read_id_count": meta["ambiguous_read_id_count"],
            "technical_bases_removed_sum": removed_by_sequence[sequence_id],
            "sequence": meta["sequence"],
        })

    for row in evidence:
        meta = sequence_metadata[row["sequence_id"]]
        row["raw_read_count"] = meta["raw_read_count"]
        row["umi_eligible_read_count"] = meta["umi_eligible_read_count"]
        row["exact_umi_family_count"] = meta["exact_umi_family_count"]

    evidence_columns = FINAL_EVIDENCE_BASE_COLUMNS + [
        "hpv_alignment_id", "hpv_alignment_ids", "hpv_query_start0", "hpv_query_end0",
        "hpv_alignment_score", "hpv_best_alignment_score", "hpv_alignment_score_delta",
        "hpv_edit_distance", "hpv_sam_flag", "hpv_mapq_pass", "pass_hpv_mapq_strict",
        "hpv_all_qualified_type_list", "hpv_best_score_type_list", "hpv_near_best_type_list", "hpv_position_confident",
        "junction_gap_sequence", "human_query_start0", "human_query_end0",
        "full_human_primary_fraction", "full_human_compatible_union_fraction", "full_human_best_chain_fraction",
        "full_human_alignment_class", "full_human_union_filter_pass",
        "shared_evidence_group_id", "hpv_alignment_count", "hpv_distinct_type_count",
        "hpv_distinct_position_count", "hpv_type_list", "hpv_reference_list",
    ] + FLAGS + ["hpv_md", "hpv_nm", "human_md", "human_nm", "pass_identity", "pass_junction_anchor"] + [
        prefix + "_" + field for prefix in ("hpv", "human") for field in ARM_QUALITY_FIELDS
    ] + [
        "%s_%dbp" % (field, threshold) for threshold in thresholds for field in QUALITY_FLAGS + (
            "pass_length", "pass_highconf", "pass_highconf_hpv_mapq_strict",
            "pass_highconf_selected", "pass_highconf_selected_hpv_mapq_strict",
        )
    ]
    write_tsv(
        out_dir / (args.sample + ".fusion_evidence.final.tsv.gz"),
        evidence, evidence_columns, gzip_output=True,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_unique_sequences.final.tsv.gz"),
        sequence_rows, FINAL_SEQUENCE_COLUMNS, gzip_output=True,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_sequence_members.final.tsv.gz"),
        member_rows, MEMBER_COLUMNS, gzip_output=True,
    )

    support_columns = ["event_id", "fusion_group_id", "original_sequence_id", "raw_read_count",
                       "umi_eligible_read_count", "umi_family_counts"]
    thresholds_columns = [field % t for t in thresholds for field in
                          ("pass_highconf_%dbp", "pass_highconf_hpv_mapq_strict_%dbp",
                           "pass_highconf_selected_%dbp", "pass_highconf_selected_hpv_mapq_strict_%dbp")]

    def support_rows():
        for eid, rows in sorted(by_event.items()):
            threshold_originals = {t: original_ids(rows, t) for t in thresholds}
            threshold_strict = {t: original_ids(rows, t, True) for t in thresholds}
            legacy = {t: {sid for row in rows for sid in row["_legacy_originals"][t]} for t in thresholds}
            legacy_strict = {t: {sid for row in rows for sid in row["_legacy_strict_originals"][t]} for t in thresholds}
            for sid in sorted(original_ids(rows, args.primary_threshold)):
                original = original_metadata[sid]
                record = {key: original[key] for key in ("raw_read_count", "umi_eligible_read_count", "umi_family_counts")}
                record.update(event_id=eid, fusion_group_id=details[eid]["shared_evidence_group_id"], original_sequence_id=sid)
                for t in thresholds:
                    record["pass_highconf_%dbp" % t] = int(sid in legacy[t])
                    record["pass_highconf_hpv_mapq_strict_%dbp" % t] = int(sid in legacy_strict[t])
                    record["pass_highconf_selected_%dbp" % t] = int(sid in threshold_originals[t])
                    record["pass_highconf_selected_hpv_mapq_strict_%dbp" % t] = int(sid in threshold_strict[t])
                yield record

    write_tsv(out_dir / (args.sample + ".fusion_event_original_support.tsv.gz"),
              support_rows(), support_columns + thresholds_columns, gzip_output=True)
    group_metrics = [field % t for t in thresholds for field in (
        "raw_reads_%dbp", "unique_umi_families_%dbp", "corrected_umi_families_%dbp",
        "raw_reads_hpv_mapq_strict_%dbp", "unique_umi_families_hpv_mapq_strict_%dbp",
        "corrected_umi_families_hpv_mapq_strict_%dbp",
    )]
    group_columns = GROUP_COLUMNS + group_metrics + [
        "%s_%dbp" % (field, t) for t in thresholds for field in ("hpv_type_list", "hpv_reference_list")
    ]
    write_tsv(out_dir / (args.sample + ".fusion_events.hpv_grouped.tsv"), groups, group_columns)
    write_tsv(out_dir / (args.sample + ".hpv_rescue_alignment_changes.tsv.gz"),
              rescue_alignment_changes(args.hpv_before, args.hpv_after, rescue_map),
              ["original_sequence_id", "rescue_sequence_id", "before_alignments", "after_alignments",
               "before_quality", "after_quality"], gzip_output=True)
    strict_metrics = [field for field in group_metrics if "hpv_mapq_strict" in field]
    ecolumns = event_columns(report_thresholds, args.primary_threshold) + DETAIL_COLUMNS + FLAGS[-2:] + strict_metrics + EVENT_QUALITY_FIELDS
    write_tsv(out_dir / (args.sample + ".fusion_events.hpv_specific.tsv"), events, ecolumns)
    if args.hpv_mapq_filter_mode == "strict":
        for t in thresholds:
            field = "raw_reads_hpv_mapq_strict_%dbp" % t
            write_tsv(out_dir / (args.sample + ".fusion_events.hpv_mapq_strict_%dbp.tsv" % t),
                      (row for row in events if row[field]), ecolumns)
    write_tsv(out_dir / (args.sample + ".fusion_events.final.tsv"), events, ecolumns)
    primary = args.primary_threshold
    main_ids = {row["event_id"] for row in events if row["result_tier"] == "MAIN"}
    representatives = select_representatives(
        (row for row in evidence if row["event_id"] in main_ids), sequence_metadata,
        lambda row: row["event_id"], primary, "pass_highconf_selected_%dbp" % primary,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_events.main.tsv"),
        (dict(row, **representatives.get(row["event_id"], {"representative_status": "QUERY_COORDINATES_UNAVAILABLE"}))
         for row in events if row["event_id"] in main_ids),
        list(ecolumns) + list(JUNCTION_DISPLAY_COLUMNS),
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_events.candidate.tsv"),
        (row for row in events if row["result_tier"] == "CANDIDATE"), ecolumns,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_events.review.tsv"),
        (row for row in events if row["result_tier"].startswith("REVIEW_")), ecolumns,
    )

    lcolumns = locus_columns(report_thresholds) + EVENT_QUALITY_FIELDS
    write_tsv(out_dir / (args.sample + ".fusion_loci.final.tsv"), loci, lcolumns)
    write_tsv(
        out_dir / (args.sample + ".fusion_loci.main.tsv"),
        (row for row in loci if row["result_tier"] == "MAIN"), lcolumns,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_loci.candidate.tsv"),
        (row for row in loci if row["result_tier"] == "CANDIDATE"), lcolumns,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_loci.review.tsv"),
        (row for row in loci if row["result_tier"].startswith("REVIEW_")), lcolumns,
    )

    write_tsv(
        out_dir / (args.sample + ".fusion_umi_families.exact.tsv.gz"), exact_umi_rows,
        ["sample", "event_id", "tube", "umi", "family_read_count",
         "supporting_sequence_count", "evidence_sources", "corrected_umi"], gzip_output=True,
    )
    # Compatibility alias: this remains the exact, uncorrected UMI table used for tiering.
    write_tsv(
        out_dir / (args.sample + ".fusion_umi_families.final.tsv.gz"), exact_umi_rows,
        ["sample", "event_id", "tube", "umi", "family_read_count",
         "supporting_sequence_count", "evidence_sources", "corrected_umi"], gzip_output=True,
    )
    write_tsv(
        out_dir / (args.sample + ".fusion_umi_families.corrected.tsv.gz"), corrected_umi_rows,
        ["sample", "event_id", "tube", "corrected_umi", "member_exact_umi_count",
         "member_exact_umis", "family_read_count", "supporting_sequence_count",
         "evidence_sources"], gzip_output=True,
    )

    reason_groups: DefaultDict[str, dict] = defaultdict(
        lambda: {"rows": 0, "raw_reads": 0, "sequences": set(), "events": set()}
    )
    for row in strict_rows:
        reason = rejection_reason(row, args.primary_threshold, args)
        group = reason_groups[reason]
        group["rows"] += 1
        group["raw_reads"] += as_int(row, "raw_read_count")
        group["sequences"].add(row["sequence_id"])
        group["events"].add(row["event_id"])
    filter_rows = [{
        "filter_class": reason, "evidence_rows": values["rows"],
        "unique_sequences": len(values["sequences"]), "events": len(values["events"]),
        "raw_read_sum": values["raw_reads"],
    } for reason, values in sorted(reason_groups.items())]
    write_tsv(
        out_dir / (args.sample + ".fusion_filter_summary.tsv"), filter_rows,
        ["filter_class", "evidence_rows", "unique_sequences", "events", "raw_read_sum"],
    )

    timed("write_final_tables")
    sample_reads, _, sample_families = count_originals(needed_originals, original_metadata)
    method_summary = score_event_length_methods(strict_rows, rescue_rows, rescue_map, thresholds, args, out_dir,
                                                ecolumns, group_columns)
    timed("length_comparison_and_support_audit")
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    metrics = {"seconds": timings, "total_seconds": round(perf_counter() - started, 3),
               "peak_rss_bytes": peak if sys.platform == "darwin" else peak * 1024,
               "sample_output_bytes": sum(path.stat().st_size for path in out_dir.glob(args.sample + ".*")
                                          if path.is_file())}
    (out_dir / (args.sample + ".finalize_metrics.json")).write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    summary = {
        "sample": args.sample, "pipeline_version": args.pipeline_version,
        "primary_threshold": args.primary_threshold, "evaluated_thresholds": thresholds,
        "final_report_thresholds": report_thresholds,
        "strict_audit_evidence_rows": len(strict_rows),
        "rescue_audit_evidence_rows": len(rescue_rows),
        "final_evidence_rows": len(evidence), "final_unique_sequences": len(sequence_rows),
        "original_sequences_represented": len({row["original_sequence_id"] for row in member_rows}),
        "normalized_evidence_source_counts": dict(sorted(Counter(
            row["evidence_sources"] for row in evidence
        ).items())),
        "normalized_sequence_source_counts": dict(sorted(Counter(
            row["evidence_sources"] for row in sequence_rows
        ).items())),
        "normalization_type_counts": dict(sorted(Counter(
            row["normalization_type"] for row in member_rows
        ).items())),
        "sample_highconf_distinct_original_reads": sample_reads,
        "sample_highconf_distinct_tube_umi_keys": len(sample_families),
        "final_exact_events": len(events), "final_loci": len(loci), "final_evidence_groups": len(groups),
        "bwa_version": args.bwa_version, "bwa_arguments": ["mem", "-a", "-Y", "-t", args.bwa_threads],
        "hpv_alignment_mode": args.hpv_alignment_mode, "hpv_max_as_delta": args.hpv_max_as_delta,
        "hpv_mapq_filter_mode": args.hpv_mapq_filter_mode, "min_hpv_mapq_annotation": args.min_hpv_mapq,
        "strict_hpv_min_mapq": args.strict_hpv_min_mapq,
        "length_method_comparison": method_summary,
        "rescue_timing": ("before_alignment" if args.early_evidence
                          else "after_alignment" if args.rescue_evidence else "disabled"),
        "early_trim": (json.loads(Path(args.early_trim_summary).read_text(encoding="utf-8"))
                       if args.early_trim_summary else None),
        "alignment_length_mode": args.alignment_length_mode, "hpv_min_identity": args.hpv_min_identity,
        "human_min_identity": args.human_min_identity,
        "enable_junction_anchor_filter": args.enable_junction_anchor_filter,
        "min_junction_exact_anchor": args.min_junction_exact_anchor,
        "group_counting_unit": "original sequence union within each evidence group and threshold",
        "ordinary_highconf_does_not_require_unique_hpv_mapping": True,
        "event_tier_counts": dict(sorted(Counter(row["result_tier"] for row in events).items())),
        "event_support_band_counts": dict(sorted(Counter(row["support_band"] for row in events).items())),
        "event_report_class_counts": dict(sorted(Counter(row["report_class"] for row in events).items())),
        "locus_tier_counts": dict(sorted(Counter(row["result_tier"] for row in loci).items())),
        "exact_umi_families": len(exact_umi_rows),
        "corrected_umi_families": len(corrected_umi_rows),
        "umi_family_definition": "sample+tube+exact_event+exact_umi",
        "umi_table_counts_are_hpv_specific": True,
        "umi_correction": {
            "primary_tiering_uses": "quality_passing_exact_umi",
            "method": "fragment_quality_aware",
            "max_hamming_distance": 1,
            "parent_rule": "same tube, unique parent, count and per-base quality rules shared with HPV16:226",
        },
        "support_thresholds": {
            "main_min_raw_reads": args.main_min_raw_reads,
            "main_min_umi_families": args.main_min_umi_families,
            "candidate_min_raw_reads": args.candidate_min_raw_reads,
            "candidate_min_umi_families": args.candidate_min_umi_families,
        },
        "locus_clustering": {
            "human_window_bases": args.locus_human_window,
            "hpv_window_bases": args.locus_hpv_window,
            "same_reference_strand_breakend_orientation_required": True,
            "exact_event_table_preserved": True,
        },
        "coordinate_conventions": {
            "breakpoint_1based": "1-based inclusive reference base adjacent to the junction",
            "human_breakpoint_start0_end0": "0-based half-open one-base BED interval",
        },
        "audit_sources": {
            "early_evidence": str(Path(args.early_evidence).resolve()) if args.early_evidence else "",
            "early_members": str(Path(args.early_members).resolve()) if args.early_members else "",
            "strict_evidence": str(Path(args.strict_evidence).resolve()) if args.strict_evidence else "",
            "rescue_evidence": str(Path(args.rescue_evidence).resolve()) if args.rescue_evidence else "",
        },
    }
    summary_path = out_dir / (args.sample + ".fusion_summary.final.json")
    tmp = Path(str(summary_path) + ".tmp")
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")
    os.replace(tmp, summary_path)
    print("[OK] exact_events=%d loci=%d evidence=%d normalized_sequences=%d" % (
        len(events), len(loci), len(evidence), len(sequence_rows)
    ), flush=True)
    print("[TIER] %s" % summary["event_tier_counts"], flush=True)
    print("[OUT] %s" % (out_dir / (args.sample + ".fusion_events.final.tsv")), flush=True)


if __name__ == "__main__":
    main()
