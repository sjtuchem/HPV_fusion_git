#!/usr/bin/env python3
"""Call corrected HPV-human breakpoints and aggregate reads, sequences and UMI families."""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import DefaultDict, Dict, Iterable, List, Sequence, Set, Tuple

from hpv_multialign import load_hpv_types
from full_human import fractions as full_human_fractions

JUNCTION_FIELDS = ("junction_gap_sequence", "human_query_start0", "human_query_end0",
                   "full_human_primary_fraction", "full_human_compatible_union_fraction",
                   "full_human_best_chain_fraction", "full_human_alignment_class",
                   "full_human_union_filter_pass")

COMPETITION_FIELDS = ("hpv_all_qualified_type_list", "hpv_best_score_type_list",
                      "hpv_near_best_type_list", "hpv_position_confident",
                      "hpv_distinct_type_count", "hpv_distinct_position_count")
from fusion_common import (ARM_QUALITY_FIELDS, add_alignment_quality_arguments, alignment_quality_decisions, arm_quality, arm_value_at_least,
                           calculate_alignment_metrics, cigar_metrics, interval_overlap, length_method,
                           parse_sam_tags, reference_boundary, validate_alignment_quality_arguments)


# A highly recurrent sequence can carry many distinct UMI families.  Their compact
# semicolon-delimited representation may exceed Python's conservative 128 KiB CSV
# default even though the TSV record itself is valid.
csv.field_size_limit(1024 * 1024 * 1024)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--human-sam", default="-", help="STAR SAM or - for stdin")
    parser.add_argument("--hpv-alignments", required=True)
    parser.add_argument("--sequence-metadata", required=True)
    parser.add_argument("--hpv-type-map", required=True)
    parser.add_argument("--gene-bed", required=True)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--thresholds", default="20,30,40,50")
    parser.add_argument("--min-human-mapq", type=int, default=20)
    parser.add_argument("--min-hpv-mapq", type=int, default=0, help="Annotation threshold")
    parser.add_argument("--strict-hpv-min-mapq", type=int, default=20)
    parser.add_argument("--max-junction-gap", type=int, default=20)
    parser.add_argument("--full-human-fraction", type=float, default=0.98)
    parser.add_argument(
        "--audit-only",
        action="store_true",
        help="Write the complete evidence audit and summary only; final compact tables are made later.",
    )
    add_alignment_quality_arguments(parser)
    return parser.parse_args()


def read_hpv_alignments(path: str) -> Dict[str, List[dict]]:
    rows: DefaultDict[str, List[dict]] = defaultdict(list)
    integer_fields = {
        "query_length", "hpv_ref_length", "flag", "mapq", "hpv_match_bases",
        "hpv_aligned_query_bases", "hpv_ref_start1", "hpv_ref_end1",
        "hpv_query_start0", "hpv_query_end0", "left_flank_bases", "right_flank_bases",
        "alignment_score",
    }
    with open(path, "r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for key in integer_fields:
                row[key] = int(row[key])
            row.setdefault("nm", "")
            row.setdefault("md", "")
            row.setdefault("hpv_alignment_id", "LEGACY_" + row["sequence_id"])
            row.setdefault("hpv_best_alignment_score", str(row["alignment_score"]))
            row.setdefault("hpv_alignment_score_delta", "0")
            rows[row["sequence_id"]].append(row)
    return rows


def parse_umi_family_counts(value: str) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    if not value or value == ".":
        return counts
    for item in value.split(";"):
        family, count = item.rsplit(":", 1)
        counts[family] = int(count)
    return counts


def read_sequence_metadata(path: str, needed: Set[str]) -> Dict[str, dict]:
    rows: Dict[str, dict] = {}
    if not needed:
        return rows
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sequence_id = row["sequence_id"]
            if sequence_id not in needed:
                continue
            for key in (
                "sequence_length", "raw_read_count", "umi_eligible_read_count",
                "unique_umi_count", "unique_umi_family_count", "tube_A_read_count",
                "tube_B_read_count", "unknown_tube_read_count", "missing_raw_id_count",
                "ambiguous_read_id_count", "technical_bases",
            ):
                row[key] = int(row[key])
            row["family_counts"] = parse_umi_family_counts(row["umi_family_counts"])
            intervals = []
            if row["technical_intervals0"] and row["technical_intervals0"] != ".":
                for item in row["technical_intervals0"].split(";"):
                    start0, end0 = item.split("-", 1)
                    intervals.append((int(start0), int(end0)))
            row["technical_intervals"] = intervals
            rows[sequence_id] = row
    missing = sorted(needed - set(rows))
    if missing:
        raise ValueError("Missing candidate sequence metadata; first=%s" % missing[0])
    return rows


class GenePointIndex:
    """Small binned interval index for a four-column BED: chrom, start0, end0, gene."""

    def __init__(self, path: str, bin_size: int = 1000000):
        self.bin_size = bin_size
        self.bins: DefaultDict[Tuple[str, int], List[Tuple[int, int, str]]] = defaultdict(list)
        self.interval_count = 0
        with open(path, "r", encoding="utf-8") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                if not raw_line.strip() or raw_line.startswith("#"):
                    continue
                fields = raw_line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue
                try:
                    start0 = int(fields[1])
                    end0 = int(fields[2])
                except ValueError:
                    continue
                if start0 < 0 or end0 <= start0:
                    raise ValueError("Invalid gene BED interval at line %d" % line_number)
                chrom, gene = fields[0], fields[3]
                for bin_number in range(start0 // bin_size, (end0 - 1) // bin_size + 1):
                    self.bins[(chrom, bin_number)].append((start0, end0, gene))
                self.interval_count += 1

    def genes_at(self, chrom: str, position1: int) -> List[str]:
        position0 = position1 - 1
        chroms = [chrom]
        if chrom.startswith("chr"):
            chroms.append(chrom[3:])
        else:
            chroms.append("chr" + chrom)
        genes: Set[str] = set()
        for candidate_chrom in chroms:
            for start0, end0, gene in self.bins.get((candidate_chrom, position0 // self.bin_size), []):
                if start0 <= position0 < end0 and gene:
                    genes.add(gene)
        return sorted(genes)


def query_name_parts(qname: str) -> Tuple[str, str, int, int]:
    fields = qname.rsplit("|", 3)
    if len(fields) != 4 or fields[1] not in ("FULL", "L", "R"):
        raise ValueError("Unexpected STAR query name: %s" % qname)
    sequence_id, side, first, last = fields
    start, end = int(first), int(last)
    if not sequence_id or not 0 <= start < end or (side in ("FULL", "L") and start != 0):
        raise ValueError("Invalid STAR query coordinates: %s" % qname)
    return sequence_id, side, start, end


def alignment_rank(row: dict) -> Tuple[int, int, int, int]:
    return (row["alignment_score"], row["mapq"], row["human_match_bases"], -(row["edit_distance"] if row["edit_distance"] is not None else 10**9))


def read_human_alignments(path: str, metadata: Dict[str, dict], args=None) -> Tuple[Dict[str, dict], Dict[str, List[dict]], dict]:
    full_best: Dict[str, dict] = {}
    supplementary = defaultdict(list)
    flanks: DefaultDict[str, List[dict]] = defaultdict(list)
    stats = {"sam_records": 0, "primary_mapped": 0, "full_mapped": 0, "flank_mapped": 0}
    handle = sys.stdin if path == "-" else open(path, "r", encoding="utf-8")
    try:
        for raw_line in handle:
            if raw_line.startswith("@"):
                continue
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 11:
                raise ValueError("Malformed human SAM record")
            stats["sam_records"] += 1
            flag = int(fields[1])
            if flag & (0x4 | 0x100):
                continue
            sequence_id, kind, fragment_start0, fragment_end0 = query_name_parts(fields[0])
            if sequence_id not in metadata or (flag & 0x800 and kind != "FULL"):
                continue
            fragment_length = fragment_end0 - fragment_start0
            if fragment_length <= 0:
                raise ValueError("Invalid STAR fragment coordinates for %s" % fields[0])
            reverse = bool(flag & 0x10)
            metrics = cigar_metrics(fields[5], fragment_length, reverse)
            ref_start1 = int(fields[3])
            ref_end1 = ref_start1 + metrics.ref_bases - 1
            tags = parse_sam_tags(fields)
            row = {
                "sequence_id": sequence_id,
                "kind": kind,
                "fragment_start0": fragment_start0,
                "fragment_end0": fragment_end0,
                "human_chr": fields[2],
                "flag": flag,
                "human_strand": "-" if reverse else "+",
                "reverse": reverse,
                "mapq": int(fields[4]),
                "cigar": fields[5],
                "human_match_bases": metrics.match_bases,
                "human_aligned_query_bases": metrics.aligned_query_bases,
                "human_ref_start1": ref_start1,
                "human_ref_end1": ref_end1,
                "human_query_start0": fragment_start0 + metrics.query_start0,
                "human_query_end0": fragment_start0 + metrics.query_end0,
                "nh": int(tags.get("NH", "1")),
                "edit_distance": int(tags["NM"]) if tags.get("NM", "").isdigit() else None,
                "md": tags.get("MD", ""),
                "nm": tags.get("NM", ""),
                "quality": (calculate_alignment_metrics(
                    fields[5], tags.get("MD"), tags.get("NM"), fragment_length, reverse,
                    metadata[sequence_id]["sequence"][fragment_start0:fragment_end0]
                ) if kind != "FULL" or flag & 0x800 else None),
                "alignment_score": int(tags.get("AS", str(metrics.match_bases))),
            }
            if flag & 0x800:
                supplementary[sequence_id].append(row)
                continue
            stats["primary_mapped"] += 1
            if kind == "FULL":
                stats["full_mapped"] += 1
                previous = full_best.get(sequence_id)
                if previous is None or alignment_rank(row) > alignment_rank(previous):
                    full_best[sequence_id] = row
            else:
                stats["flank_mapped"] += 1
                flanks[sequence_id].append(row)
    finally:
        if handle is not sys.stdin:
            handle.close()
    if args is not None:
        for sid, primary in full_best.items():
            primary["coverage"] = full_human_fractions(primary, supplementary.get(sid, ()),
                                                       len(metadata[sid]["sequence"]), args.min_human_mapq,
                                                       args.human_min_identity)
    return full_best, dict(flanks), stats


def normalized_hpv_position(position1: int, reference_length: int) -> int:
    if reference_length <= 0:
        return position1
    return ((position1 - 1) % reference_length) + 1


def event_identifier(key: Sequence[object]) -> str:
    encoded = "\t".join(str(value) for value in key).encode("utf-8")
    return "EVT_" + hashlib.sha256(encoded).hexdigest()[:20]


def bool_int(value: bool) -> int:
    return 1 if value else 0


def write_outputs(
    args: argparse.Namespace,
    thresholds: List[int],
    hpv_rows: Dict[str, List[dict]],
    metadata: Dict[str, dict],
    type_map: Dict[str, str],
    gene_index: GenePointIndex,
    full_best: Dict[str, dict],
    flank_rows: Dict[str, List[dict]],
    stats: dict,
) -> None:
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    min_threshold = min(thresholds)
    selected_method = length_method(args)
    evidence_by_key: Dict[Tuple[object, ...], dict] = {}

    for sequence_id, alignments in hpv_rows.items():
        for hpv in alignments:
            full = full_best.get(sequence_id)
            full_human_fraction = 0.0
            if full is not None and hpv["query_length"] > 0:
                full_human_fraction = full["human_match_bases"] / float(hpv["query_length"])
            coverage = full.get("coverage", (0.0, 0.0, 0.0, "NO_PRIMARY")) if full else (0.0, 0.0, 0.0, "NO_PRIMARY")
            full_human_like = full_human_fraction >= args.full_human_fraction
            hpv_reverse = hpv["hpv_strand"] == "-"
            meta = metadata[sequence_id]
            hpv_quality = calculate_alignment_metrics(hpv["cigar"], hpv["md"], hpv["nm"],
                                                       hpv["query_length"], hpv_reverse, meta["sequence"])

            for human in flank_rows.get(sequence_id, []):
                side = human["kind"]
                bounds = (human["fragment_start0"], human["fragment_end0"])
                if side == "L" and bounds != (0, hpv["hpv_query_start0"]):
                    continue
                if side == "R" and bounds != (hpv["hpv_query_end0"], hpv["query_length"]):
                    continue
                if side == "L":
                    junction_gap = hpv["hpv_query_start0"] - human["human_query_end0"]
                    human_query_side = "end"
                    hpv_query_side = "start"
                    orientation = "human(L)->HPV"
                elif side == "R":
                    junction_gap = human["human_query_start0"] - hpv["hpv_query_end0"]
                    human_query_side = "start"
                    hpv_query_side = "end"
                    orientation = "HPV->human(R)"
                else:
                    continue
                if junction_gap < 0 or junction_gap > args.max_junction_gap:
                    continue
                if hpv["hpv_match_bases"] < min_threshold or human["human_match_bases"] < min_threshold:
                    continue

                human_breakpoint1 = reference_boundary(
                    human["human_ref_start1"], human["human_ref_end1"], human["reverse"], human_query_side
                )
                hpv_raw_breakpoint1 = reference_boundary(
                    hpv["hpv_ref_start1"], hpv["hpv_ref_end1"], hpv_reverse, hpv_query_side
                )
                hpv_breakpoint1 = normalized_hpv_position(hpv_raw_breakpoint1, hpv["hpv_ref_length"])
                human_ref_side = (
                    "ref_start" if human_breakpoint1 == human["human_ref_start1"] else "ref_end"
                )
                hpv_ref_side = "ref_start" if hpv_raw_breakpoint1 == hpv["hpv_ref_start1"] else "ref_end"
                hpv_accession = hpv["hpv_ref"]
                hpv_type = type_map.get(hpv_accession, type_map.get(hpv_accession.split(".")[0], hpv_accession))
                genes = gene_index.genes_at(human["human_chr"], human_breakpoint1)
                event_key = (
                    hpv_type, hpv_accession, hpv_breakpoint1, hpv["hpv_strand"], hpv_ref_side,
                    human["human_chr"], human_breakpoint1, human["human_strand"], human_ref_side,
                    orientation,
                )
                event_id = event_identifier(event_key)
                hpv_technical_overlap = interval_overlap(
                    hpv["hpv_query_start0"], hpv["hpv_query_end0"], meta["technical_intervals"]
                )
                human_technical_overlap = interval_overlap(
                    human["human_query_start0"], human["human_query_end0"], meta["technical_intervals"]
                )
                hpv_effective_match = max(0, hpv["hpv_match_bases"] - hpv_technical_overlap)
                human_effective_match = max(0, human["human_match_bases"] - human_technical_overlap)
                mapping_confident = (
                    not full_human_like
                    and human["mapq"] >= args.min_human_mapq
                    and human["nh"] == 1
                    and hpv_technical_overlap == 0
                    and human_technical_overlap == 0
                )
                hpv_arm = arm_quality(hpv_quality, 0, meta["technical_intervals"], hpv_query_side,
                                      hpv_technical_overlap)
                human_arm = arm_quality(human["quality"], human["fragment_start0"], meta["technical_intervals"],
                                        human_query_side, human_technical_overlap)
                identity_pass, anchor_pass = alignment_quality_decisions(args, hpv_arm, human_arm)
                row = {
                    "sample": args.sample,
                    "event_id": event_id,
                    "sequence_id": sequence_id,
                    "hpv_type": hpv_type,
                    "hpv_ref": hpv_accession,
                    "hpv_ref_length": hpv["hpv_ref_length"],
                    "hpv_breakpoint_1based": hpv_breakpoint1,
                    "hpv_strand": hpv["hpv_strand"],
                    "hpv_breakend_side": hpv_ref_side,
                    "human_chr": human["human_chr"],
                    "human_breakpoint_1based": human_breakpoint1,
                    "human_breakpoint_start0": human_breakpoint1 - 1,
                    "human_breakpoint_end0": human_breakpoint1,
                    "human_strand": human["human_strand"],
                    "human_breakend_side": human_ref_side,
                    "genes": "|".join(genes) if genes else "INTERGENIC",
                    "query_orientation": orientation,
                    "junction_gap_bases": junction_gap,
                    "junction_gap_sequence": meta["sequence"][
                        (human["human_query_end0"] if side == "L" else hpv["hpv_query_end0"]):
                        (hpv["hpv_query_start0"] if side == "L" else human["human_query_start0"])
                    ],
                    "full_human_primary_fraction": coverage[0],
                    "full_human_compatible_union_fraction": coverage[1],
                    "full_human_best_chain_fraction": coverage[2],
                    "full_human_alignment_class": coverage[3],
                    "full_human_union_filter_pass": int(coverage[1] < args.full_human_fraction),
                    "hpv_match_bases": hpv["hpv_match_bases"],
                    "human_match_bases": human["human_match_bases"],
                    "hpv_technical_overlap_bases": hpv_technical_overlap,
                    "human_technical_overlap_bases": human_technical_overlap,
                    "hpv_effective_match_bases": hpv_effective_match,
                    "human_effective_match_bases": human_effective_match,
                    "hpv_mapq": hpv["mapq"],
                    "hpv_mapq_pass": int(hpv["mapq"] >= args.min_hpv_mapq),
                    "pass_hpv_mapq_strict": int(args.strict_hpv_min_mapq <= hpv["mapq"] < 255),
                    "hpv_alignment_id": hpv["hpv_alignment_id"],
                    "hpv_query_start0": hpv["hpv_query_start0"],
                    "hpv_query_end0": hpv["hpv_query_end0"],
                    "hpv_alignment_score": hpv["alignment_score"],
                    "hpv_best_alignment_score": hpv["hpv_best_alignment_score"],
                    "hpv_alignment_score_delta": hpv["hpv_alignment_score_delta"],
                    "hpv_edit_distance": hpv["edit_distance"],
                    "hpv_md": hpv["md"], "hpv_nm": hpv["nm"],
                    "human_md": human["md"], "human_nm": human["nm"],
                    "pass_identity": int(identity_pass), "pass_junction_anchor": int(anchor_pass),
                    "hpv_sam_flag": hpv["flag"],
                    "human_query_start0": human["human_query_start0"],
                    "human_query_end0": human["human_query_end0"],
                    "human_mapq": human["mapq"],
                    "human_nh": human["nh"],
                    "hpv_cigar": hpv["cigar"],
                    "human_cigar": human["cigar"],
                    "full_human_aligned_fraction": "%.6f" % full_human_fraction,
                    "full_human_like": bool_int(full_human_like),
                    "mapping_confident": bool_int(mapping_confident),
                    "raw_read_count": meta["raw_read_count"],
                    "umi_eligible_read_count": meta["umi_eligible_read_count"],
                    "unique_umi_family_count": meta["unique_umi_family_count"],
                }
                row.update({field: hpv.get(field, "") for field in COMPETITION_FIELDS})
                for prefix, arm in (("hpv", hpv_arm), ("human", human_arm)):
                    row.update({prefix + "_" + key: value for key, value in arm.items()})
                for threshold in thresholds:
                    legacy_length = hpv_effective_match >= threshold and human_effective_match >= threshold
                    exact_length = all(arm_value_at_least(arm["effective_exact_match_bases"], threshold)
                                       for arm in (hpv_arm, human_arm))
                    legacy_pass = legacy_length and mapping_confident
                    exact_pass = exact_length and identity_pass and mapping_confident and (
                        not args.enable_junction_anchor_filter or anchor_pass)
                    row["pass_length_%dbp" % threshold] = int(legacy_length)
                    row["pass_length_legacy_%dbp" % threshold] = int(legacy_length)
                    row["pass_exact_length_%dbp" % threshold] = int(exact_length)
                    row["pass_highconf_%dbp" % threshold] = int(legacy_pass)
                    row["pass_highconf_legacy_%dbp" % threshold] = int(legacy_pass)
                    row["pass_highconf_exact_%dbp" % threshold] = int(exact_pass)
                    row["pass_highconf_selected_%dbp" % threshold] = int(
                        exact_pass if selected_method == "exact" else legacy_pass)
                    for mode, decision in (("legacy", legacy_pass), ("exact", exact_pass)):
                        row["pass_highconf_%s_hpv_mapq_strict_%dbp" % (mode, threshold)] = int(
                            decision and row["pass_hpv_mapq_strict"])
                    row["pass_highconf_hpv_mapq_strict_%dbp" % threshold] = row[
                        "pass_highconf_legacy_hpv_mapq_strict_%dbp" % threshold]
                    row["pass_highconf_selected_hpv_mapq_strict_%dbp" % threshold] = row[
                        "pass_highconf_%s_hpv_mapq_strict_%dbp" % (selected_method, threshold)]

                evidence_key = (event_id, sequence_id, hpv["hpv_alignment_id"])
                previous = evidence_by_key.get(evidence_key)
                row_rank = (row["mapping_confident"], human["alignment_score"], human["mapq"], human["human_match_bases"])
                if previous is None or row_rank > previous["_rank"]:
                    row["_rank"] = row_rank
                    evidence_by_key[evidence_key] = row

    evidence_rows = sorted(evidence_by_key.values(), key=lambda row: (row["event_id"], row["sequence_id"], row["hpv_alignment_id"]))
    for row in evidence_rows:
        row.pop("_rank", None)

    base_evidence_columns = [
        "sample", "event_id", "sequence_id", "hpv_type", "hpv_ref", "hpv_ref_length",
        "hpv_breakpoint_1based", "hpv_strand", "hpv_breakend_side", "human_chr",
        "human_breakpoint_1based", "human_breakpoint_start0", "human_breakpoint_end0",
        "human_strand", "human_breakend_side", "genes", "query_orientation",
        "junction_gap_bases", "hpv_match_bases", "human_match_bases", "hpv_mapq",
        "hpv_technical_overlap_bases", "human_technical_overlap_bases",
        "hpv_effective_match_bases", "human_effective_match_bases",
        "human_mapq", "human_nh", "hpv_cigar", "human_cigar",
        "full_human_aligned_fraction", "full_human_like", "mapping_confident",
        "raw_read_count", "umi_eligible_read_count", "unique_umi_family_count",
        "hpv_alignment_id", "hpv_query_start0", "hpv_query_end0", "hpv_alignment_score",
        "hpv_best_alignment_score", "hpv_alignment_score_delta", "hpv_edit_distance",
        "hpv_sam_flag", "hpv_mapq_pass", "pass_hpv_mapq_strict",
    ]
    evidence_columns = base_evidence_columns + [
        "hpv_md", "hpv_nm", "human_md", "human_nm", "pass_identity", "pass_junction_anchor"
    ] + list(COMPETITION_FIELDS + JUNCTION_FIELDS) + [prefix + "_" + key for prefix in ("hpv", "human") for key in ARM_QUALITY_FIELDS] + [
        name % threshold for threshold in thresholds for name in (
            "pass_length_%dbp", "pass_length_legacy_%dbp", "pass_exact_length_%dbp",
            "pass_highconf_%dbp", "pass_highconf_legacy_%dbp", "pass_highconf_exact_%dbp",
            "pass_highconf_selected_%dbp", "pass_highconf_hpv_mapq_strict_%dbp",
            "pass_highconf_legacy_hpv_mapq_strict_%dbp", "pass_highconf_exact_hpv_mapq_strict_%dbp",
            "pass_highconf_selected_hpv_mapq_strict_%dbp",
        )
    ]
    evidence_path = out_dir / (args.sample + ".fusion_evidence.tsv.gz")
    with gzip.open(evidence_path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=evidence_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(evidence_rows)

    if args.audit_only:
        event_ids = set(row["event_id"] for row in evidence_rows)
        sequence_ids = set(row["sequence_id"] for row in evidence_rows)
        stats.update({
            "candidate_sequences": len(hpv_rows),
            "fusion_evidence_rows": len(evidence_rows),
            "fusion_events_in_audit": len(event_ids),
            "fusion_unique_sequences_in_audit": len(sequence_ids),
            "gene_intervals_loaded": gene_index.interval_count,
            "thresholds": thresholds,
            "alignment_length_mode": args.alignment_length_mode,
            "audit_only": True,
            "coordinate_conventions": {
                "breakpoint_1based": "1-based inclusive reference base adjacent to the junction",
                "human_breakpoint_start0_end0": "0-based half-open one-base BED interval",
                "query_intervals": "0-based half-open in original merged-read orientation",
            },
        })
        summary_path = out_dir / (args.sample + ".fusion_summary.json")
        with open(summary_path, "w", encoding="utf-8") as handle:
            json.dump(stats, handle, ensure_ascii=False, indent=2, sort_keys=True)
            handle.write("\n")
        print("[OK] audit evidence=%d events=%d unique_sequences=%d" % (
            len(evidence_rows), len(event_ids), len(sequence_ids)
        ), flush=True)
        print("[OUT] %s" % evidence_path, flush=True)
        print("[OUT] %s" % summary_path, flush=True)
        return

    best_by_event_sequence = {}
    for row in evidence_rows:
        key = row["event_id"], row["sequence_id"]
        rank = tuple(row["pass_highconf_selected_%dbp" % t] for t in reversed(thresholds)) + (row["hpv_mapq"],)
        if key not in best_by_event_sequence or rank > best_by_event_sequence[key][0]:
            best_by_event_sequence[key] = rank, row
    evidence_rows = [item[1] for item in best_by_event_sequence.values()]
    grouped: DefaultDict[str, List[dict]] = defaultdict(list)
    for row in evidence_rows:
        grouped[row["event_id"]].append(row)
    event_rows: List[dict] = []
    for event_id, rows in grouped.items():
        first = rows[0]
        event = dict((key, first[key]) for key in (
            "sample", "event_id", "hpv_type", "hpv_ref", "hpv_ref_length",
            "hpv_breakpoint_1based", "hpv_strand", "hpv_breakend_side", "human_chr",
            "human_breakpoint_1based", "human_breakpoint_start0", "human_breakpoint_end0",
            "human_strand", "human_breakend_side", "query_orientation",
        ))
        all_genes: Set[str] = set()
        for row in rows:
            all_genes.update(row["genes"].split("|"))
        if len(all_genes) > 1:
            all_genes.discard("INTERGENIC")
        event["genes"] = "|".join(sorted(all_genes))
        event["max_junction_gap_bases"] = max(row["junction_gap_bases"] for row in rows)

        for threshold in thresholds:
            passing = [row for row in rows if row["pass_length_%dbp" % threshold]]
            highconf = [row for row in rows if row["pass_highconf_%dbp" % threshold]]
            families: Set[str] = set()
            highconf_families: Set[str] = set()
            for row in passing:
                families.update(metadata[row["sequence_id"]]["family_counts"])
            for row in highconf:
                highconf_families.update(metadata[row["sequence_id"]]["family_counts"])
            event["unique_sequences_%dbp" % threshold] = len(passing)
            event["raw_reads_%dbp" % threshold] = sum(row["raw_read_count"] for row in passing)
            event["umi_eligible_reads_%dbp" % threshold] = sum(
                row["umi_eligible_read_count"] for row in passing
            )
            event["unique_umi_families_%dbp" % threshold] = len(families)
            event["highconf_unique_sequences_%dbp" % threshold] = len(highconf)
            event["highconf_raw_reads_%dbp" % threshold] = sum(row["raw_read_count"] for row in highconf)
            event["highconf_unique_umi_families_%dbp" % threshold] = len(highconf_families)
        event["recommended_pass_30bp"] = bool_int(event.get("highconf_unique_sequences_30bp", 0) > 0)
        event_rows.append(event)

    event_rows.sort(key=lambda row: (
        -row.get("highconf_raw_reads_30bp", 0), row["human_chr"], row["human_breakpoint_1based"],
        row["hpv_type"], row["hpv_breakpoint_1based"],
    ))
    event_base_columns = [
        "sample", "event_id", "hpv_type", "hpv_ref", "hpv_ref_length",
        "hpv_breakpoint_1based", "hpv_strand", "hpv_breakend_side", "human_chr",
        "human_breakpoint_1based", "human_breakpoint_start0", "human_breakpoint_end0",
        "human_strand", "human_breakend_side", "genes", "query_orientation",
        "max_junction_gap_bases",
    ]
    event_count_columns = [
        name for threshold in thresholds
        for name in (
            "unique_sequences_%dbp" % threshold, "raw_reads_%dbp" % threshold,
            "umi_eligible_reads_%dbp" % threshold, "unique_umi_families_%dbp" % threshold,
            "highconf_unique_sequences_%dbp" % threshold, "highconf_raw_reads_%dbp" % threshold,
            "highconf_unique_umi_families_%dbp" % threshold,
        )
    ]
    event_columns = event_base_columns + event_count_columns + ["recommended_pass_30bp"]
    events_path = out_dir / (args.sample + ".fusion_events.tsv")
    with open(events_path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=event_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(event_rows)

    sequence_to_events: DefaultDict[str, Set[str]] = defaultdict(set)
    for row in evidence_rows:
        sequence_to_events[row["sequence_id"]].add(row["event_id"])
    sequence_columns = [
        "sample", "sequence_id", "event_ids", "event_count", "sequence_length",
        "raw_read_count", "umi_eligible_read_count", "unique_umi_count",
        "unique_umi_family_count", "umi_family_counts", "tube_A_read_count",
        "tube_B_read_count", "unknown_tube_read_count", "missing_raw_id_count",
        "ambiguous_read_id_count", "sequence",
        "technical_intervals0", "technical_bases",
    ]
    sequences_path = out_dir / (args.sample + ".fusion_unique_sequences.tsv.gz")
    with gzip.open(sequences_path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=sequence_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sequence_id in sorted(sequence_to_events):
            meta = metadata[sequence_id]
            out = dict((key, meta[key]) for key in sequence_columns if key not in ("event_ids", "event_count"))
            out["event_ids"] = ";".join(sorted(sequence_to_events[sequence_id]))
            out["event_count"] = len(sequence_to_events[sequence_id])
            writer.writerow(out)

    stats.update({
        "candidate_sequences": len(hpv_rows),
        "fusion_evidence_rows": len(evidence_rows),
        "fusion_events": len(event_rows),
        "fusion_unique_sequences": len(sequence_to_events),
        "gene_intervals_loaded": gene_index.interval_count,
        "thresholds": thresholds,
        "coordinate_conventions": {
            "breakpoint_1based": "1-based inclusive reference base adjacent to the junction",
            "human_breakpoint_start0_end0": "0-based half-open one-base BED interval",
            "query_intervals": "0-based half-open in original merged-read orientation",
        },
    })
    summary_path = out_dir / (args.sample + ".fusion_summary.json")
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(stats, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")

    print("[OK] fusion evidence=%d events=%d unique_sequences=%d" % (
        len(evidence_rows), len(event_rows), len(sequence_to_events)
    ), flush=True)
    print("[OUT] %s" % events_path, flush=True)
    print("[OUT] %s" % sequences_path, flush=True)


def main() -> None:
    args = parse_args()
    validate_alignment_quality_arguments(args)
    thresholds = sorted(set(int(value) for value in args.thresholds.split(",") if value.strip()))
    if not thresholds or any(value <= 0 for value in thresholds):
        raise ValueError("Thresholds must be positive integers")
    if 30 not in thresholds:
        raise ValueError("Threshold list must include 30 for recommended_pass_30bp")
    hpv_rows = read_hpv_alignments(args.hpv_alignments)
    metadata = read_sequence_metadata(args.sequence_metadata, set(hpv_rows))
    type_map = load_hpv_types(args.hpv_type_map)
    gene_index = GenePointIndex(args.gene_bed)
    full_best, flank_rows, stats = read_human_alignments(args.human_sam, metadata, args)
    write_outputs(
        args, thresholds, hpv_rows, metadata, type_map, gene_index,
        full_best, flank_rows, stats,
    )


if __name__ == "__main__":
    main()
