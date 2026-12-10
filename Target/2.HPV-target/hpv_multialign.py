"""Shared rules for comparing HPV alignments in original query coordinates."""

import csv
import hashlib
from collections import Counter, defaultdict


ALIGNMENT_MODES = ("all_qualified", "best_score_ties", "near_best", "legacy_primary_only")


def query_overlap(left, right):
    """Require at least 80% reciprocal overlap of the two half-open intervals."""
    overlap = min(left[1], right[1]) - max(left[0], right[0])
    return overlap > 0 and 5 * overlap >= 4 * max(left[1] - left[0], right[1] - right[0])


def load_hpv_types(path):
    mapping = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"GenBank ID", "Virus name"}.issubset(reader.fieldnames or ()):
            raise ValueError("HPV type CSV must contain GenBank ID and Virus name")
        for row in reader:
            accession = row["GenBank ID"].strip()
            name = row["Virus name"].strip()
            if accession and name:
                mapping[accession] = name
                mapping[accession.split(".")[0]] = name
    return mapping


GROUP_COLUMNS = [
    "sample", "fusion_group_id", "hpv_type_list", "hpv_type_count", "hpv_reference_list",
    "hpv_breakpoint_list", "hpv_specific_event_ids", "hpv_alignment_count", "hpv_strand", "hpv_breakend_side", "human_chr",
    "human_breakpoint_1based", "human_strand", "human_breakend_side", "query_orientation", "genes",
    "raw_reads", "unique_umi_families", "corrected_umi_families",
]
DETAIL_COLUMNS = [
    "shared_evidence_group_id", "hpv_alignment_id", "hpv_alignment_count", "hpv_type_list",
    "shared_support", "multiple_hpv_types", "multiple_hpv_positions",
    "multiple_hpv_segments", "multiple_human_breakpoints",
]
FLAGS = DETAIL_COLUMNS[-4:] + ["shared_hpv_alignment_evidence", "multiple_connection_directions"]


def human_key(row):
    return tuple(row[field] for field in ("human_chr", "human_breakpoint_1based", "human_strand",
                                          "human_breakend_side", "query_orientation"))


def join_values(values):
    return ";".join(sorted(set(values)))


def original_ids(rows, threshold, strict=False):
    field = "_strict_originals_by_threshold" if strict else "_originals_by_threshold"
    return {sid for row in rows for sid in row[field].get(threshold, ())}


def count_originals(ids, metadata):
    counts = Counter()
    reads = eligible = 0
    for sid in ids:
        row = metadata[sid]
        reads += int(row["raw_read_count"])
        eligible += int(row["umi_eligible_read_count"])
        counts.update(row["family_counts"])
    return reads, eligible, counts


def group_events(evidence):
    """Greedily merge directly linked alternatives without crossing an incompatible shared interval."""
    by_event = defaultdict(list)
    by_original = defaultdict(lambda: defaultdict(set))
    for row in evidence:
        eid = row["event_id"]
        by_event[eid].append(row)
        for sid, intervals in row["_intervals_by_original"].items():
            by_original[sid][eid].update(intervals)

    neighbors = defaultdict(set)
    conflicts = defaultdict(set)
    flags = defaultdict(dict)
    for sid, events in by_original.items():
        event_ids = sorted(events)
        contexts = {human_key(by_event[eid][0]) for eid in event_ids}
        flags[sid] = dict.fromkeys(FLAGS, 0)
        flags[sid]["multiple_human_breakpoints"] = int(len({key[:4] for key in contexts}) > 1)
        all_intervals = {interval for values in events.values() for interval in values}
        flags[sid]["multiple_hpv_segments"] = int(any(
            not query_overlap(one, two) for one in all_intervals for two in all_intervals if one != two
        ))
        directions = {(human_key(by_event[eid][0])[2:], by_event[eid][0]["hpv_strand"],
                       by_event[eid][0]["hpv_breakend_side"]) for eid in event_ids}
        flags[sid]["multiple_connection_directions"] = int(len(directions) > 1)
        alternatives = defaultdict(set)
        for i, first in enumerate(event_ids):
            left = by_event[first][0]
            for second in event_ids[i + 1:]:
                right = by_event[second][0]
                if human_key(left) != human_key(right):
                    continue
                if any(left[key] != right[key] for key in ("hpv_strand", "hpv_breakend_side")):
                    continue
                if not events[first] or not events[second]:
                    continue
                left_spans, right_spans = events[first], events[second]
                equivalent = (all(any(query_overlap(a, b) for b in right_spans) for a in left_spans)
                              and all(any(query_overlap(a, b) for a in left_spans) for b in right_spans))
                if equivalent:
                    neighbors[first].add(second)
                    neighbors[second].add(first)
                    alternatives[left["hpv_type"]].add((left["hpv_ref"], left["hpv_breakpoint_1based"]))
                    alternatives[right["hpv_type"]].add((right["hpv_ref"], right["hpv_breakpoint_1based"]))
                    flags[sid]["shared_hpv_alignment_evidence"] = 1
                else:
                    conflicts[first].add(second)
                    conflicts[second].add(first)
        flags[sid]["multiple_hpv_types"] = int(len(alternatives) > 1)
        flags[sid]["multiple_hpv_positions"] = int(any(len(positions) > 1 for positions in alternatives.values()))

    pending = set(by_event)
    clusters = []
    for seed in sorted(by_event):
        if seed not in pending:
            continue
        members = {seed}
        pending.remove(seed)
        frontier = set(neighbors[seed])
        while frontier:
            eid = min(frontier)
            frontier.remove(eid)
            if eid in pending and not (conflicts[eid] & members):
                members.add(eid)
                pending.remove(eid)
                frontier.update(neighbors[eid] & pending)
        clusters.append(sorted(members))
    return clusters, by_event, flags


def summarize_groups(clusters, by_event, thresholds, primary, metadata, corrected_count, distance):
    groups = []
    details = {}
    for members in clusters:
        rows = [row for eid in members for row in by_event[eid]]
        first = rows[0]
        group_id = "FG_" + hashlib.sha256(";".join(members).encode("ascii")).hexdigest()[:20]
        types = {row["hpv_type"] for row in rows}
        alignments = {aid for row in rows for aid in row["_alignment_ids"]}
        record = {key: first[key] for key in ("sample", "hpv_strand", "hpv_breakend_side", "human_chr", "human_breakpoint_1based",
                                             "human_strand", "human_breakend_side", "query_orientation")}
        record.update(
            fusion_group_id=group_id, hpv_type_list=join_values(types), hpv_type_count=len(types),
            hpv_reference_list=join_values(row["hpv_ref"] for row in rows),
            hpv_breakpoint_list=join_values("%s:%s:%s:%s:%s" % (
                row["hpv_type"], row["hpv_ref"], row["hpv_breakpoint_1based"],
                row["hpv_strand"], row["hpv_breakend_side"]) for row in rows),
            hpv_specific_event_ids=";".join(members), hpv_alignment_count=len(alignments),
            genes="|".join(sorted({gene for row in rows for gene in row["genes"].split("|")})),
        )
        for threshold in thresholds:
            passing = [row for row in rows if row["_originals_by_threshold"].get(threshold)]
            record["hpv_type_list_%dbp" % threshold] = join_values(row["hpv_type"] for row in passing)
            record["hpv_reference_list_%dbp" % threshold] = join_values(row["hpv_ref"] for row in passing)
            for strict, suffix in ((False, ""), (True, "_hpv_mapq_strict")):
                reads, _, families = count_originals(original_ids(rows, threshold, strict), metadata)
                record["raw_reads%s_%dbp" % (suffix, threshold)] = reads
                record["unique_umi_families%s_%dbp" % (suffix, threshold)] = len(families)
                record["corrected_umi_families%s_%dbp" % (suffix, threshold)] = corrected_count(families, distance)
        for key in ("raw_reads", "unique_umi_families", "corrected_umi_families"):
            record[key] = record["%s_%dbp" % (key, primary)]
        groups.append(record)
        for eid in members:
            event_rows = by_event[eid]
            ids = {aid for row in event_rows for aid in row["_alignment_ids"]}
            details[eid] = dict(shared_evidence_group_id=group_id,
                                hpv_alignment_id=join_values(ids), hpv_alignment_count=len(ids),
                                hpv_type_list=record["hpv_type_list"], shared_support=int(len(members) > 1))
    return groups, details


def rescue_alignment_changes(before_path, after_path, rescue_map):
    before = defaultdict(list)
    after = defaultdict(list)
    before_quality = defaultdict(list)
    after_quality = defaultdict(list)
    wanted = {row["original_sequence_id"] for members in rescue_map.values() for row in members}
    for path, lookup, quality, keys in ((before_path, before, before_quality, wanted),
                                        (after_path, after, after_quality, rescue_map)):
        if not path:
            continue
        with open(path, encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if row["sequence_id"] in keys:
                    lookup[row["sequence_id"]].append("|".join(row[field] for field in (
                        "hpv_alignment_id", "hpv_type", "hpv_ref", "hpv_ref_start1", "hpv_ref_end1",
                        "hpv_strand", "alignment_score", "mapq"
                    )))
                    quality[row["sequence_id"]].append("|".join(row.get(field, "") for field in (
                        "hpv_alignment_id", "hpv_exact_match_bases", "hpv_effective_exact_match_bases",
                        "hpv_alignment_identity", "hpv_biological_identity", "hpv_alignment_metrics_status",
                    )))
    for rescue_id, members in sorted(rescue_map.items()):
        for row in sorted(members, key=lambda item: item["original_sequence_id"]):
            sid = row["original_sequence_id"]
            yield {"original_sequence_id": sid, "rescue_sequence_id": rescue_id,
                   "before_alignments": join_values(before[sid]), "after_alignments": join_values(after[rescue_id]),
                   "before_quality": join_values(before_quality[sid]), "after_quality": join_values(after_quality[rescue_id])}
