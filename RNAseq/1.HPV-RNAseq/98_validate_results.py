#!/usr/bin/env python3
"""Independent validator for merged-read-support HPV-fusion final files."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import DefaultDict, Dict, List, Optional, Sequence, Set, Tuple

from fusion_common import count_fragment_support


csv.field_size_limit(1024 * 1024 * 1024)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--final-dir", required=True)
    parser.add_argument("--primary-threshold", type=int, default=30)
    parser.add_argument("--main-min-raw-reads", type=int, default=3)
    parser.add_argument("--main-min-unique-sequences", type=int, default=2)
    parser.add_argument("--candidate-min-raw-reads", type=int, default=2)
    parser.add_argument("--candidate-min-unique-sequences", type=int, default=1)
    return parser.parse_args()


def as_int(row: dict, key: str) -> int:
    return int(row.get(key, "0") or 0)


def read_tsv(path: Path) -> Tuple[List[str], List[dict]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    mode = "rt" if str(path).endswith(".gz") else "r"
    with opener(path, mode, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        return fields, list(reader)


def expected_tier(row: dict, threshold: int, args: argparse.Namespace) -> str:
    raw_reads = as_int(row, "raw_reads_%dbp" % threshold)
    unique_sequences = as_int(row, "unique_sequences_%dbp" % threshold)
    if (
        raw_reads >= args.main_min_raw_reads
        and unique_sequences >= args.main_min_unique_sequences
    ):
        return "MAIN"
    if (
        raw_reads >= args.candidate_min_raw_reads
        and unique_sequences >= args.candidate_min_unique_sequences
    ):
        return "CANDIDATE"
    if raw_reads <= 1:
        return "REVIEW_SINGLETON"
    return "REVIEW_LOW_SUPPORT"


def expected_band(row: dict, primary: int) -> str:
    maximum = as_int(row, "max_supported_threshold")
    if maximum >= 50:
        return "50BP"
    if maximum >= 40:
        return "40BP_ONLY"
    return "%dBP_ONLY" % primary


def validate_partition(
    root: Path, prefix: str, kind: str, rows: Sequence[dict], id_key: str,
) -> None:
    expected = {
        "main": {row[id_key] for row in rows if row["result_tier"] == "MAIN"},
        "candidate": {row[id_key] for row in rows if row["result_tier"] == "CANDIDATE"},
        "review": {row[id_key] for row in rows if row["result_tier"].startswith("REVIEW_")},
    }
    observed = {}
    for label in ("main", "candidate", "review"):
        _, part_rows = read_tsv(root / (prefix + kind + "." + label + ".tsv"))
        observed[label] = {row[id_key] for row in part_rows}
    if observed != expected:
        raise AssertionError("%s partition files do not match final table" % kind)


def assert_no_forbidden_fields(label: str, fields: Sequence[str]) -> None:
    forbidden = [field for field in fields if "umi" in field.lower()]
    if forbidden:
        raise AssertionError("%s contains forbidden molecular-barcode fields: %s" % (label, forbidden))


def assert_no_forbidden_json_keys(value, path: str = "summary") -> None:
    if isinstance(value, dict):
        for key, child in value.items():
            if "umi" in str(key).lower():
                raise AssertionError("Forbidden molecular-barcode summary key: %s.%s" % (path, key))
            assert_no_forbidden_json_keys(child, path + "." + str(key))
    elif isinstance(value, list):
        for index, child in enumerate(value):
            assert_no_forbidden_json_keys(child, "%s[%d]" % (path, index))


def main() -> None:
    args = parse_args()
    root = Path(args.final_dir)
    prefix = args.sample + "."
    paths = {
        "events": root / (prefix + "fusion_events.final.tsv"),
        "loci": root / (prefix + "fusion_loci.final.tsv"),
        "evidence": root / (prefix + "fusion_evidence.final.tsv.gz"),
        "sequences": root / (prefix + "fusion_unique_sequences.final.tsv.gz"),
        "members": root / (prefix + "fusion_sequence_members.final.tsv.gz"),
        "summary": root / (prefix + "fusion_summary.final.json"),
        "filter_summary": root / (prefix + "fusion_filter_summary.tsv"),
    }
    for label, path in paths.items():
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError("Missing or empty %s file: %s" % (label, path))
    forbidden_files = [path.name for path in root.iterdir() if "umi" in path.name.lower()]
    if forbidden_files:
        raise AssertionError("Final directory contains molecular-barcode files: %s" % forbidden_files)

    loaded = {}
    for label in ("events", "loci", "evidence", "sequences", "members", "filter_summary"):
        fields, rows = read_tsv(paths[label])
        assert_no_forbidden_fields(label, fields)
        loaded[label] = rows
    events = loaded["events"]
    loci = loaded["loci"]
    evidence = loaded["evidence"]
    sequences = loaded["sequences"]
    members = loaded["members"]

    event_by_id = {row["event_id"]: row for row in events}
    sequence_by_id = {row["sequence_id"]: row for row in sequences}
    locus_by_id = {row["locus_id"]: row for row in loci}
    if len(event_by_id) != len(events) or len(sequence_by_id) != len(sequences):
        raise AssertionError("Duplicate event or normalized sequence ID")
    if len(locus_by_id) != len(loci):
        raise AssertionError("Duplicate locus ID")

    member_keys: Set[Tuple[str, str]] = set()
    members_by_sequence: DefaultDict[str, List[dict]] = defaultdict(list)
    for row in members:
        key = (row["sequence_id"], row["original_sequence_id"])
        if key in member_keys:
            raise AssertionError("Duplicate normalized/original membership: %s" % (key,))
        member_keys.add(key)
        if row["sequence_id"] not in sequence_by_id:
            raise AssertionError("Member references missing normalized sequence")
        members_by_sequence[row["sequence_id"]].append(row)

    for sequence_id, row in sequence_by_id.items():
        expected_id = "SEQ_" + hashlib.sha256(row["sequence"].encode("ascii")).hexdigest()
        if expected_id != sequence_id:
            raise AssertionError("Normalized sequence hash mismatch: %s" % sequence_id)
        values = members_by_sequence[sequence_id]
        if as_int(row, "original_sequence_count") != len(values):
            raise AssertionError("Original-sequence member count mismatch: %s" % sequence_id)
        if as_int(row, "raw_read_count") != sum(as_int(item, "raw_read_count") for item in values):
            raise AssertionError("Normalized sequence raw-read sum mismatch: %s" % sequence_id)

    primary_flag = "pass_highconf_%dbp" % args.primary_threshold
    evidence_keys: Set[Tuple[str, str]] = set()
    evidence_by_event: DefaultDict[str, List[dict]] = defaultdict(list)
    events_by_sequence: DefaultDict[str, Set[str]] = defaultdict(set)
    for row in evidence:
        key = (row["event_id"], row["sequence_id"])
        if key in evidence_keys:
            raise AssertionError("Duplicate event-sequence evidence: %s" % (key,))
        evidence_keys.add(key)
        if as_int(row, primary_flag) != 1:
            raise AssertionError("Non-primary-passing evidence in final table")
        if row["event_id"] not in event_by_id or row["sequence_id"] not in sequence_by_id:
            raise AssertionError("Evidence foreign key is missing")
        evidence_by_event[row["event_id"]].append(row)
        events_by_sequence[row["sequence_id"]].add(row["event_id"])

    for sequence_id, row in sequence_by_id.items():
        listed = {item for item in row["event_ids"].split(";") if item}
        if listed != events_by_sequence[sequence_id] or as_int(row, "event_count") != len(listed):
            raise AssertionError("Sequence-to-event mapping mismatch: %s" % sequence_id)
        if as_int(row, "multi_event_sequence") != int(len(listed) > 1):
            raise AssertionError("multi_event_sequence flag mismatch: %s" % sequence_id)

    summary = json.loads(paths["summary"].read_text(encoding="utf-8"))
    assert_no_forbidden_json_keys(summary)
    if summary.get("support_mode") != "MERGED_READ_SUPPORT":
        raise AssertionError("Summary support mode mismatch")
    fragment_dedup = bool(summary.get("fragment_deduplication_enabled"))
    fragments_by_sequence: Optional[Dict[str, Set[str]]] = None
    if fragment_dedup:
        fragments_path = root / (prefix + "fusion_fragments.final.tsv.gz")
        if not fragments_path.is_file() or fragments_path.stat().st_size == 0:
            raise FileNotFoundError("Missing or empty fragments file: %s" % fragments_path)
        frag_fields, fragment_rows = read_tsv(fragments_path)
        assert_no_forbidden_fields("fragments", frag_fields)
        fragments_by_sequence = {sid: set() for sid in sequence_by_id}
        read_end_sum_by_member: DefaultDict[Tuple[str, str], int] = defaultdict(int)
        seen_frag_keys: Set[Tuple[str, str, str]] = set()
        for frow in fragment_rows:
            mkey = (frow["sequence_id"], frow["original_sequence_id"])
            if mkey not in member_keys:
                raise AssertionError("Fragment references unknown sequence member: %s" % (mkey,))
            fkey = (frow["sequence_id"], frow["original_sequence_id"], frow["fragment_id"])
            if fkey in seen_frag_keys or not frow["fragment_id"]:
                raise AssertionError("Duplicate or empty fragment row: %s" % (fkey,))
            seen_frag_keys.add(fkey)
            cnt = as_int(frow, "read_end_count")
            if cnt < 1:
                raise AssertionError("Non-positive fragment read_end_count: %s" % (fkey,))
            fragments_by_sequence[frow["sequence_id"]].add(frow["fragment_id"])
            read_end_sum_by_member[mkey] += cnt
        for member in members:
            mkey = (member["sequence_id"], member["original_sequence_id"])
            if read_end_sum_by_member[mkey] != as_int(member, "raw_read_count"):
                raise AssertionError("Fragment read-end sum mismatch for member: %s" % (mkey,))
        for sequence_id, row in sequence_by_id.items():
            if as_int(row, "fragment_count") != len(fragments_by_sequence[sequence_id]):
                raise AssertionError("Normalized sequence fragment_count mismatch: %s" % sequence_id)

    for event_id, event in event_by_id.items():
        if event.get("support_mode") != "MERGED_READ_SUPPORT":
            raise AssertionError("Event support mode mismatch: %s" % event_id)
        human_break = as_int(event, "human_breakpoint_1based")
        if as_int(event, "human_breakpoint_start0") != human_break - 1:
            raise AssertionError("Human start0 coordinate mismatch: %s" % event_id)
        if as_int(event, "human_breakpoint_end0") != human_break:
            raise AssertionError("Human end0 coordinate mismatch: %s" % event_id)
        if not 1 <= as_int(event, "hpv_breakpoint_1based") <= as_int(event, "hpv_ref_length"):
            raise AssertionError("HPV coordinate outside reference: %s" % event_id)
        rows = evidence_by_event[event_id]
        expected_read_ends = sum(as_int(sequence_by_id[row["sequence_id"]], "raw_read_count") for row in rows)
        if fragments_by_sequence is not None:
            expected_unique, expected_raw = count_fragment_support(
                (row["sequence_id"] for row in rows), fragments_by_sequence
            )
        else:
            expected_unique, expected_raw = len(rows), expected_read_ends
        if as_int(event, "unique_sequences_%dbp" % args.primary_threshold) != expected_unique:
            raise AssertionError("Event distinct-sequence count mismatch: %s" % event_id)
        if as_int(event, "raw_reads_%dbp" % args.primary_threshold) != expected_raw:
            raise AssertionError("Event merged-read count mismatch: %s" % event_id)
        if "read_end_support_%dbp" % args.primary_threshold in event:
            if as_int(event, "read_end_support_%dbp" % args.primary_threshold) != expected_read_ends:
                raise AssertionError("Event read-end support mismatch: %s" % event_id)
        if event["result_tier"] != expected_tier(event, args.primary_threshold, args):
            raise AssertionError("Event tier mismatch: %s" % event_id)
        if event["support_band"] != expected_band(event, args.primary_threshold):
            raise AssertionError("Event support-band mismatch: %s" % event_id)
        if event["report_class"] != event["result_tier"] + "_" + event["support_band"]:
            raise AssertionError("Event report-class mismatch: %s" % event_id)

    validate_partition(root, prefix, "fusion_events", events, "event_id")
    validate_partition(root, prefix, "fusion_loci", loci, "locus_id")

    event_locus_count: DefaultDict[str, int] = defaultdict(int)
    for locus in loci:
        if locus.get("support_mode") != "MERGED_READ_SUPPORT":
            raise AssertionError("Locus support mode mismatch")
        event_ids = {item for item in locus["exact_event_ids"].split(";") if item}
        if as_int(locus, "exact_event_count") != len(event_ids):
            raise AssertionError("Locus exact-event count mismatch")
        if not event_ids.issubset(set(event_by_id)):
            raise AssertionError("Locus references missing exact event")
        if locus["representative_event_id"] not in event_ids:
            raise AssertionError("Locus representative is not a member event")
        for event_id in event_ids:
            event_locus_count[event_id] += 1
        locus_sequence_ids = {
            row["sequence_id"] for event_id in event_ids for row in evidence_by_event[event_id]
        }
        expected_read_ends = sum(as_int(sequence_by_id[item], "raw_read_count") for item in locus_sequence_ids)
        if fragments_by_sequence is not None:
            expected_unique, expected_raw = count_fragment_support(locus_sequence_ids, fragments_by_sequence)
        else:
            expected_unique, expected_raw = len(locus_sequence_ids), expected_read_ends
        if as_int(locus, "unique_sequences_%dbp" % args.primary_threshold) != expected_unique:
            raise AssertionError("Locus distinct-sequence count mismatch")
        if as_int(locus, "raw_reads_%dbp" % args.primary_threshold) != expected_raw:
            raise AssertionError("Locus merged-read count mismatch")
        if "read_end_support_%dbp" % args.primary_threshold in locus:
            if as_int(locus, "read_end_support_%dbp" % args.primary_threshold) != expected_read_ends:
                raise AssertionError("Locus read-end support mismatch")
        human_break = as_int(locus, "human_breakpoint_1based")
        if as_int(locus, "human_breakpoint_start0") != human_break - 1:
            raise AssertionError("Locus human start0 mismatch")
        if as_int(locus, "human_breakpoint_end0") != human_break:
            raise AssertionError("Locus human end0 mismatch")
        if locus["result_tier"] != expected_tier(locus, args.primary_threshold, args):
            raise AssertionError("Locus tier mismatch")
        if locus["support_band"] != expected_band(locus, args.primary_threshold):
            raise AssertionError("Locus support-band mismatch")
    if set(event_locus_count) != set(event_by_id) or any(
        count != 1 for count in event_locus_count.values()
    ):
        raise AssertionError("Every exact event must belong to exactly one locus")

    if "merged_breakpoints" in summary:
        fields, merged = read_tsv(root / (prefix + "fusion_events.breakpoint_merged.tsv"))
        assert_no_forbidden_fields("merged breakpoints", fields)
        key_fields = ("sample", "hpv_type", "hpv_ref", "hpv_breakpoint_1based", "hpv_breakend_side",
                      "human_chr", "human_breakpoint_1based", "human_breakend_side")

        def breakpoint_key(row):
            return tuple(row[field] for field in key_fields)

        merged_by_key = {breakpoint_key(row): row for row in merged}
        if len(merged_by_key) != len(merged) or len(merged) != summary["merged_breakpoints"]:
            raise AssertionError("Duplicate or missing merged breakpoint")
        for event in events:
            row = merged_by_key[breakpoint_key(event)]
            if event["event_id"] not in row["member_event_ids"].split(";"):
                raise AssertionError("Directional event is missing from its merged breakpoint")
        if all(member["normalization_type"] == "FULL_LENGTH" for member in members):
            primary = args.primary_threshold
            for threshold in summary["final_report_thresholds"]:
                supported = defaultdict(set)
                for row in evidence:
                    if as_int(row, "pass_highconf_%dbp" % threshold):
                        supported[breakpoint_key(row)].add(row["sequence_id"])
                for key, row in merged_by_key.items():
                    ids = supported[key]
                    read_ends = sum(as_int(sequence_by_id[sid], "raw_read_count") for sid in ids)
                    if fragments_by_sequence is not None:
                        unique, reads = count_fragment_support(ids, fragments_by_sequence)
                    else:
                        unique, reads = len(ids), read_ends
                    if (as_int(row, "raw_reads_%dbp" % threshold) != reads
                            or as_int(row, "unique_sequences_%dbp" % threshold) != unique):
                        raise AssertionError("Merged breakpoint counts do not match the support union")
                    if "read_end_support_%dbp" % threshold in row:
                        if as_int(row, "read_end_support_%dbp" % threshold) != read_ends:
                            raise AssertionError("Merged breakpoint read-end support mismatch")
                    if threshold == primary:
                        tier = expected_tier(row, primary, args) if ids else "BELOW_PRIMARY"
                        if row["result_tier"] != tier:
                            raise AssertionError("Merged breakpoint primary tier mismatch")

    expected_summary = {
        "final_exact_events": len(events),
        "final_loci": len(loci),
        "final_evidence_rows": len(evidence),
        "final_unique_sequences": len(sequences),
    }
    for key, value in expected_summary.items():
        if summary.get(key) != value:
            raise AssertionError("Summary mismatch for %s" % key)

    report = {
        "status": "PASS",
        "sample": args.sample,
        "support_mode": "MERGED_READ_SUPPORT",
        "final_exact_events": len(events),
        "final_loci": len(loci),
        "main_events": sum(row["result_tier"] == "MAIN" for row in events),
        "candidate_events": sum(row["result_tier"] == "CANDIDATE" for row in events),
        "review_events": sum(row["result_tier"].startswith("REVIEW_") for row in events),
        "final_evidence_rows": len(evidence),
        "final_unique_sequences": len(sequences),
        "original_sequences_represented": len({row["original_sequence_id"] for row in members}),
        "checks": [
            "no molecular-barcode files or fields",
            "normalized sequence hashes and member read sums",
            "event-sequence foreign keys and 30 bp primary pass",
            "human and HPV coordinate conventions",
            "merged-read and distinct-sequence tiering",
            "event/locus partitions and exact-event locus membership",
            "summary counts",
        ],
    }
    print(json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
