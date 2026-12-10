#!/usr/bin/env python3
"""Report exact physical breakends without distinguishing query directions."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import NamedTemporaryFile

from fusion_common import collect_sequence_fragments
from junction_display import COLUMNS as JUNCTION_DISPLAY_COLUMNS, select_representatives

KEY_FIELDS = (
    "sample", "hpv_type", "hpv_ref", "hpv_breakpoint_1based", "hpv_breakend_side",
    "human_chr", "human_breakpoint_1based", "human_breakend_side",
)
BASE_FIELDS = ("breakpoint_id", *KEY_FIELDS, "genes", "result_tier", "max_supported_threshold",
               "direction_count", "member_event_count", "member_event_ids", "member_directions")
METRICS = ("unique_sequences", "raw_reads", "read_end_support",
           "unique_sequences_hpv_mapq_strict", "raw_reads_hpv_mapq_strict", "result_tier")
TIER_ORDER = {"MAIN": 0, "CANDIDATE": 1, "REVIEW_LOW_SUPPORT": 2,
              "REVIEW_SINGLETON": 3, "BELOW_PRIMARY": 4, "NO_SUPPORT": 5}


def tier(reads, unique, params):
    if unique == 0:
        return "NO_SUPPORT"
    if reads >= params["main_min_raw_reads"] and unique >= params["main_min_unique_sequences"]:
        return "MAIN"
    if reads >= params["candidate_min_raw_reads"] and unique >= params["candidate_min_unique_sequences"]:
        return "CANDIDATE"
    return "REVIEW_SINGLETON" if reads <= 1 else "REVIEW_LOW_SUPPORT"


def records(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def collect_breakpoints(evidence, thresholds, primary, params, fragments_by_original=None):
    grouped = defaultdict(list)
    reads_by_sequence = {}
    for row in evidence:
        if not any(row["pass_highconf_%dbp" % threshold] in (1, "1") for threshold in thresholds):
            continue
        key = tuple(str(row[field]) for field in KEY_FIELDS)
        for sid, count in row["original_support"].items():
            count = int(count)
            if reads_by_sequence.setdefault((row["sample"], sid), count) != count:
                raise ValueError("Inconsistent read count for original sequence " + sid)
        grouped[key].append(row)

    results = []
    for key, rows in grouped.items():
        result = dict(zip(KEY_FIELDS, key))
        encoded = "\t".join(key).encode("utf-8")
        result["breakpoint_id"] = "BP_" + hashlib.sha256(encoded).hexdigest()[:20]
        genes = {gene for row in rows for gene in row["genes"].split("|")} - {"", "INTERGENIC"}
        result["genes"] = "|".join(sorted(genes)) or "INTERGENIC"
        directions = {"/".join(str(row[field]) for field in ("hpv_strand", "human_strand", "query_orientation"))
                      for row in rows}
        events = {row["event_id"] for row in rows}
        result.update(direction_count=len(directions), member_event_count=len(events),
                      member_event_ids=";".join(sorted(events)), member_directions=";".join(sorted(directions)))

        def summarize(subset):
            orig_sids = {sid for row in subset for sid in row["original_support"]}
            read_ends = sum(reads_by_sequence[result["sample"], sid] for sid in orig_sids)
            if fragments_by_original is None:
                return len({row["sequence_id"] for row in subset}), read_ends, read_ends
            seqs_by_fragment = {}
            for row in subset:
                norm_sid = row["sequence_id"]
                for orig_sid in row["original_support"]:
                    for frag_id in fragments_by_original[orig_sid]:
                        seqs_by_fragment.setdefault(frag_id, set()).add(norm_sid)
            signatures = {tuple(sorted(sids)) for sids in seqs_by_fragment.values()}
            return len(signatures), len(seqs_by_fragment), read_ends

        for threshold in thresholds:
            passing = [row for row in rows if row["pass_highconf_%dbp" % threshold] in (1, "1")]
            strict = [row for row in passing if params["strict_hpv_min_mapq"] <= int(row["hpv_mapq"]) < 255]
            unique, raw, read_ends = summarize(passing)
            strict_unique, strict_raw, _ = summarize(strict)
            values = (unique, raw, read_ends, strict_unique, strict_raw, tier(raw, unique, params))
            result.update({"%s_%dbp" % (col, threshold): v for col, v in zip(METRICS, values)})
        result["max_supported_threshold"] = max(t for t in thresholds if result["unique_sequences_%dbp" % t])
        primary_tier = result["result_tier_%dbp" % primary]
        result["result_tier"] = "BELOW_PRIMARY" if primary_tier == "NO_SUPPORT" else primary_tier
        results.append(result)
    return sorted(results, key=lambda row: (
        TIER_ORDER[row["result_tier"]], -row["unique_sequences_%dbp" % primary],
        -row["raw_reads_%dbp" % primary], row["human_chr"], int(row["human_breakpoint_1based"]),
        row["hpv_ref"], int(row["hpv_breakpoint_1based"]), row["breakpoint_id"],
    ))


def merged_report(strict_rows, thresholds, params, rescue_rows=(), rescue_map=None,
                  original_metadata=None, fragments_by_original=None):
    original_metadata = original_metadata or {}
    primary = params["primary_threshold"]

    def with_support():
        for row in strict_rows:
            sid = row["sequence_id"]
            yield dict(row, original_support={sid: original_metadata.get(sid, row)["raw_read_count"]})
        for row in rescue_rows:
            if not any(row["pass_highconf_%dbp" % t] in (1, "1") for t in thresholds):
                continue
            mappings = rescue_map[row["sequence_id"]]
            normalized_id = mappings[0]["normalized_sequence_id"]
            yield dict(row, sequence_id=normalized_id, original_support={
                member["original_sequence_id"]: original_metadata[member["original_sequence_id"]]["raw_read_count"]
                for member in mappings
            })

    rows = collect_breakpoints(with_support(), thresholds, primary, params,
                               fragments_by_original=fragments_by_original)
    return rows, BASE_FIELDS + tuple("%s_%dbp" % (col, t) for t in thresholds for col in METRICS)


def add_representatives(rows, evidence, sequences, primary):
    representatives = select_representatives(
        evidence, sequences, lambda row: tuple(str(row[field]) for field in KEY_FIELDS),
        primary, "pass_highconf_%dbp" % primary, hpv_first=True,
    )
    for row in rows:
        key = tuple(row[field] for field in KEY_FIELDS)
        missing = "NO_PRIMARY_EVIDENCE" if row["result_tier"] == "BELOW_PRIMARY" else "QUERY_COORDINATES_UNAVAILABLE"
        row.update(representatives.get(key, {"representative_status": missing}))



def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample_dir", type=Path, help="Completed newRNAseq sample directory")
    parser.add_argument("--output", type=Path, help="New TSV path, default in sample final/")
    args = parser.parse_args()
    sample = args.sample_dir.name
    manifest = args.sample_dir / "logs" / (sample + ".run_manifest.json")
    run = json.loads(manifest.read_text(encoding="utf-8"))
    if run["sample"] != sample or not run["pipeline_version"].startswith(("5.1.0-RNA-", "5.2.0-RNA-")):
        parser.error("Expected a compatible merged-only newRNAseq run")
    completion = args.sample_dir / "logs" / (sample + ".complete")
    completion_fields = completion.read_text(encoding="utf-8").splitlines()
    if "status=PASS" not in completion_fields or "signature=" + run["signature"] not in completion_fields:
        parser.error("Completion marker and run manifest disagree")
    params = run["parameters"]
    thresholds = sorted({int(t) for t in params["thresholds"].split(",") if t.strip()})
    settings = {field: int(params[field]) for field in (
        "primary_threshold", "main_min_raw_reads", "main_min_unique_sequences",
        "candidate_min_raw_reads", "candidate_min_unique_sequences",
    )}
    settings["strict_hpv_min_mapq"] = int(params.get("strict_hpv_min_mapq", 20))
    audit = args.sample_dir / "audit" / "strict" / (sample + ".fusion_evidence.tsv.gz")
    output = args.output or args.sample_dir / "final" / (sample + ".fusion_events.breakpoint_merged.tsv")
    audit_rows = list(records(audit))
    fragments_by_original = None
    merged_fastq = run.get("inputs", {}).get("merged_fastq", {}).get("path")
    seq_meta_path = args.sample_dir / "work" / (sample + ".unique_sequences.tsv.gz")
    if merged_fastq and Path(merged_fastq).is_file() and seq_meta_path.is_file():
        needed = {
            row["sequence_id"] for row in audit_rows
            if any(row["pass_highconf_%dbp" % t] in (1, "1") for t in thresholds)
        }
        seq_to_id = {}
        for meta in records(seq_meta_path):
            if meta["sequence_id"] in needed:
                seq_to_id[meta["sequence"].upper()] = meta["sequence_id"]
        fragments_by_original, _ = collect_sequence_fragments(merged_fastq, seq_to_id)
    rows, fields = merged_report(
        audit_rows, thresholds, settings, fragments_by_original=fragments_by_original
    )
    base = args.sample_dir / "final" / sample
    evidence_path = Path(str(base) + ".fusion_evidence.final.tsv.gz")
    sequences_path = Path(str(base) + ".fusion_unique_sequences.final.tsv.gz")
    if evidence_path.is_file() and sequences_path.is_file():
        sequences = {row["sequence_id"]: row for row in records(sequences_path)}
        add_representatives(rows, records(evidence_path), sequences, settings["primary_threshold"])
        fields += JUNCTION_DISPLAY_COLUMNS
    # Commit the new report atomically without replacing any existing file.
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=output.parent, delete=False) as handle:
        tmp = Path(handle.name)
        try:
            writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
            handle.close()
            os.link(tmp, output)
        finally:
            tmp.unlink()
    print("[BREAKPOINTS] %s %s" % (output, dict(Counter(row["result_tier"] for row in rows))))


if __name__ == "__main__":
    main()
