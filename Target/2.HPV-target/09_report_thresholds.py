#!/usr/bin/env python3
"""Report direction-specific 20/30/40/50 bp evidence directly from the full audit."""

import argparse
import csv
import gzip
import importlib
import hashlib
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

from hpv_multialign import count_originals, original_ids
from fragment_umi import assess_pair, quality_aware_families

finalizer = importlib.import_module("05_finalize_fusion_results")
pair_records = importlib.import_module("06_run_primer_anchored").pair_records
KEYS = ("event_id", "hpv_type", "hpv_ref", "hpv_breakpoint_1based", "hpv_strand",
        "hpv_breakend_side", "human_chr", "human_breakpoint_1based", "human_strand",
        "human_breakend_side", "query_orientation")


def read_provenance(path, needed):
    indexed = defaultdict(dict)
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["sequence_id"] not in needed:
                continue
            indexed[row["sequence_id"]][row["read_id"]] = row
    if needed - indexed.keys():
        raise ValueError("Paired provenance does not cover the retained original sequences")
    return indexed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--early-members")
    parser.add_argument("--early-map")
    parser.add_argument("--paired-provenance", type=Path)
    parser.add_argument("--primer-evidence", type=Path, help="Optional same-sample primer evidence for shared fragment audit")
    parser.add_argument("--primary-threshold", type=int, default=30)
    parser.add_argument("--locus-human-window", type=int, default=5)
    parser.add_argument("--locus-hpv-window", type=int, default=5)
    parser.add_argument("--raw-pair", nargs=3, action="append", default=[], metavar=("TUBE", "R1", "R2"))
    parser.add_argument("--umi-min-base-q", type=int, default=20)
    parser.add_argument("--umi-min-mean-q", type=float, default=25)
    parser.add_argument("--umi-max-low-bases", type=int, default=0)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--thresholds", default="20,30,40,50")
    parser.add_argument("--hpv-min-identity", type=float)
    parser.add_argument("--human-min-identity", type=float)
    parser.add_argument("--min-junction-anchor", type=int)
    parser.add_argument("--max-junction-gap", type=int)
    parser.add_argument("--require-full-human-union-pass", action="store_true")
    parser.add_argument("--min-retained-threshold", type=int, default=20)
    parser.add_argument("--main-min-support", type=int, default=3)
    parser.add_argument("--main-min-umi-families", type=int, default=2)
    parser.add_argument("--candidate-min-support", type=int, default=2)
    parser.add_argument("--candidate-min-umi-families", type=int, default=1)
    args = parser.parse_args()
    thresholds = sorted({int(x) for x in args.thresholds.split(",") if int(x) >= args.min_retained_threshold})
    if min(args.locus_human_window, args.locus_hpv_window) < 0:
        parser.error("Locus windows must be nonnegative")
    if not thresholds or bool(args.early_members) != bool(args.early_map):
        parser.error("Provide both early inputs or neither, and at least one retained threshold")
    raw = finalizer.read_evidence(args.evidence)
    if args.max_junction_gap is not None:
        raw = [r for r in raw if int(r["junction_gap_bases"]) <= args.max_junction_gap]
    if args.require_full_human_union_pass:
        if raw and "full_human_union_filter_pass" not in raw[0]:
            raise ValueError("The requested union filter requires a V5 evidence audit")
        raw = [r for r in raw if r["full_human_union_filter_pass"] == "1"]
    if any(v is not None for v in (args.hpv_min_identity, args.human_min_identity, args.min_junction_anchor)):
        quality = SimpleNamespace(
            hpv_min_identity=.98 if args.hpv_min_identity is None else args.hpv_min_identity,
            human_min_identity=.98 if args.human_min_identity is None else args.human_min_identity,
            min_junction_exact_anchor=args.min_junction_anchor or 0,
            enable_junction_anchor_filter=bool(args.min_junction_anchor),
            strict_hpv_min_mapq=20, min_hpv_mapq=0,
        )
        finalizer.refresh_exact_flags(raw, thresholds, quality)
    rescue_map = finalizer.load_rescue_map(args.early_map) if args.early_map else {}
    strict, rescued = (finalizer.split_early_evidence(raw, args.early_members, rescue_map)
                       if args.early_members else (raw, []))
    variants = {method: finalizer.normalize_evidence(strict, rescued, rescue_map, thresholds,
                                                     min(thresholds), method)
                for method in ("legacy", "exact")}
    needed = set().union(*(ids for _, ids in variants.values()))
    provenance = read_provenance(args.paired_provenance, needed) if args.paired_provenance else None
    metadata = finalizer.load_original_metadata(args.metadata, needed)
    if provenance is not None:
        for sid, records in provenance.items():
            if len(records) != int(metadata[sid]["raw_read_count"]):
                raise ValueError("Paired provenance read-end count mismatch: " + sid)
    quality_by_fragment = {}
    if args.raw_pair:
        if provenance is None:
            parser.error("--raw-pair requires paired provenance")
        to_match = {(r["tube"], r["original_read_id"]): r["fragment_id"]
                    for entries in provenance.values() for r in entries.values()}
        for tube, r1, r2 in args.raw_pair:
            for left, right in pair_records(r1, r2):
                fragment = to_match.get((tube, left[0]))
                if fragment is not None:
                    if fragment in quality_by_fragment:
                        raise ValueError("Duplicate raw fragment quality match: " + fragment)
                    quality_by_fragment[fragment] = dict(
                        assess_pair(left, right, args.umi_min_base_q, args.umi_min_mean_q, args.umi_max_low_bases),
                        tube=tube, fragment_id=fragment,
                    )
        if set(to_match.values()) - quality_by_fragment.keys():
            raise ValueError("Could not verify UMI quality for all retained fragments")
    primer_by_fragment = defaultdict(set)
    if args.primer_evidence:
        if provenance is None:
            parser.error("--primer-evidence requires paired provenance")
        sample_names = {row["sample"] for row in metadata.values()}
        with gzip.open(args.primer_evidence, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if sample_names and row["sample"] not in sample_names:
                    raise ValueError("Primer evidence belongs to another sample")
                primer_by_fragment[row["fragment_id"]].add(row["event_id"])
    tier_args = SimpleNamespace(
        main_min_raw_reads=args.main_min_support, main_min_umi_families=args.main_min_umi_families,
        candidate_min_raw_reads=args.candidate_min_support,
        candidate_min_umi_families=args.candidate_min_umi_families,
    )
    args.out_dir.mkdir(parents=True, exist_ok=False)
    counts = ("raw_reads", "umi_eligible_reads", "exact_umi_families", "supporting_fragments",
              "raw_read_end_support", "assembled_support", "r1_only_support", "r2_only_support",
              "both_mates_support", "corrected_umi_families", "result_tier",
              "quality_filtered_umi_families", "quality_aware_corrected_umi_families",
              "low_quality_families_attached", "quality_filtered_tier", "quality_aware_tier")

    def count(ids):
        reads, eligible, families = count_originals(ids, metadata)
        result = dict(raw_reads=reads, umi_eligible_reads=eligible, exact_umi_families=len(families))
        support = reads
        if provenance is not None:
            fragments = defaultdict(set)
            for sid in ids:
                for row in provenance[sid].values():
                    key = row["fragment_id"]
                    fragments[key].add(row["mate_source"])
            support = len(fragments)
            result.update(supporting_fragments=support,
                          raw_read_end_support=sum(len(x & {"R1", "R2"}) for x in fragments.values()),
                          assembled_support=sum("assembled" in x for x in fragments.values()),
                          r1_only_support=sum(x == {"R1"} for x in fragments.values()),
                          r2_only_support=sum(x == {"R2"} for x in fragments.values()),
                          both_mates_support=sum(x == {"R1", "R2"} for x in fragments.values()))
        result["corrected_umi_families"] = finalizer.corrected_family_count(families, 1) if provenance is None else ""
        if args.raw_pair:
            valid, corrected = quality_aware_families(quality_by_fragment[f] for f in fragments)
            if {f"{tube}|{umi}" for tube, umi in valid} != families.keys():
                raise ValueError("Raw UMI evidence disagrees with the analysis metadata")
            result["corrected_umi_families"] = len(valid)
            result.update(quality_filtered_umi_families=len(valid), quality_aware_corrected_umi_families=len(valid),
                          low_quality_families_attached=len(corrected),
                          quality_filtered_tier=finalizer.event_tier(support, len(valid), tier_args),
                          quality_aware_tier=finalizer.event_tier(support, len(valid), tier_args))
        result["result_tier"] = finalizer.event_tier(support, len(families), tier_args)
        return result

    if args.raw_pair:
        fields = ("fragment_id", "tube", "umi_sequence", "umi_source", "umi_extraction_status", "umi_quality_status",
                  "umi_base_qualities", "r1_umi_base_qualities", "r2_umi_base_qualities",
                  "umi_min_quality", "umi_mean_quality", "umi_low_quality_base_count")
        finalizer.write_tsv(args.out_dir / "fragment_umi_quality.tsv.gz", quality_by_fragment.values(), fields, gzip_output=True)

    events = []
    groups = []
    loci = []
    fragment_evidence = defaultdict(set)
    fragment_events = defaultdict(set)
    for method, (evidence, _) in variants.items():
        for threshold in thresholds:
            passing = [r for r in evidence if original_ids((r,), threshold)]
            grouped, by_event, _ = finalizer.group_events(passing)
            for eid, rows in sorted(by_event.items()):
                ids = original_ids(rows, threshold)
                events.append(dict({key: rows[0][key] for key in KEYS}, method=method, threshold=threshold,
                                   **count(ids)))
                if provenance is not None and method == "exact" and threshold == args.primary_threshold:
                    for sid in ids:
                        for record in provenance[sid].values():
                            fragment = record["fragment_id"]
                            fragment_evidence[eid, fragment].add(record["mate_source"])
                            fragment_events[fragment].add(eid)
            for cluster in finalizer.cluster_events([rows[0] for rows in by_event.values()], args):
                event_ids = sorted(row["event_id"] for row in cluster)
                locus = "LOC_" + hashlib.sha256(";".join(event_ids).encode("ascii")).hexdigest()[:20]
                rows = [row for eid in event_ids for row in by_event[eid]]
                loci.append(dict(
                    {key: cluster[0][key] for key in KEYS if key not in
                     {"event_id", "hpv_breakpoint_1based", "human_breakpoint_1based"}},
                    locus_id=locus, event_ids=";".join(event_ids), method=method, threshold=threshold,
                    **count(original_ids(rows, threshold)),
                ))
            for group in grouped:
                rows = [row for eid in group for row in by_event[eid]]
                groups.append(dict(
                    {key: rows[0][key] for key in KEYS[4:]},
                    event_ids=";".join(sorted(group)), hpv_type_list=";".join(sorted({r["hpv_type"] for r in rows})),
                    method=method, threshold=threshold, **count(original_ids(rows, threshold)),
                ))
    finalizer.write_tsv(args.out_dir / "fusion_events.by_threshold.tsv", events,
                        KEYS + ("method", "threshold") + counts)
    if provenance is not None:
        fields = ("event_id", "fragment_id", "mate_sources", "also_supports_other_event", "shared_primer_event_ids")
        finalizer.write_tsv(args.out_dir / "fusion_event_fragments.tsv.gz", (
            dict(event_id=eid, fragment_id=fragment, mate_sources=";".join(sorted(sources)),
                 also_supports_other_event=int(len(fragment_events[fragment]) > 1),
                 shared_primer_event_ids=";".join(sorted(primer_by_fragment.get(fragment, ()))))
            for (eid, fragment), sources in sorted(fragment_evidence.items())), fields, gzip_output=True)
    locus_columns = tuple(key for key in KEYS if key not in
                          {"event_id", "hpv_breakpoint_1based", "human_breakpoint_1based"})
    finalizer.write_tsv(args.out_dir / "fusion_loci.by_threshold.tsv", loci,
                        ("locus_id", "event_ids", "method", "threshold") + locus_columns + counts)
    group_fields = KEYS[4:] + ("event_ids", "hpv_type_list", "method", "threshold") + counts
    finalizer.write_tsv(args.out_dir / "fusion_groups.by_threshold.tsv", groups, group_fields)


if __name__ == "__main__":
    main()
