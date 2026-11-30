#!/usr/bin/env python3
"""Call corrected HPV-human breakpoints and aggregate merged-read support."""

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

from fusion_common import (HPV_COMPETITION_FIELDS, JUNCTION_AUDIT_FIELDS, calculate_alignment_metrics,
                           cigar_metrics, interval_overlap, junction_exact_anchor, parse_sam_tags, reference_boundary)
from full_human import fractions as full_human_fractions


# Long sequence fields can exceed Python's conservative CSV field limit.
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
    parser.add_argument("--hpv-min-identity", type=float, default=0.98)
    parser.add_argument("--human-min-identity", type=float, default=0.98)
    parser.add_argument("--min-human-mapq", type=int, default=20)
    parser.add_argument("--min-hpv-mapq", type=int, default=0)
    parser.add_argument("--strict-hpv-min-mapq", type=int, default=20)
    parser.add_argument("--enable-junction-anchor-filter", type=int, choices=(0, 1), default=0)
    parser.add_argument("--min-junction-exact-anchor", type=int, default=10)
    parser.add_argument("--enable-full-human-union-filter", type=int, choices=(0, 1), default=0)
    parser.add_argument("--max-junction-gap", type=int, default=20)
    parser.add_argument("--full-human-fraction", type=float, default=0.98)
    parser.add_argument(
        "--audit-only",
        action="store_true",
        help="Write the complete evidence audit and summary only; final compact tables are made later.",
    )
    args = parser.parse_args()
    for value in (args.hpv_min_identity, args.human_min_identity):
        if not 0 <= value <= 1:
            parser.error("minimum identities must be between 0 and 1")
    if not 0 <= args.strict_hpv_min_mapq < 255 or args.min_junction_exact_anchor < 0:
        parser.error("invalid strict MAPQ or junction anchor threshold")
    return args


def read_hpv_alignments(path: str) -> Dict[str, List[dict]]:
    rows: DefaultDict[str, List[dict]] = defaultdict(list)
    integer_fields = {
        "query_length", "hpv_ref_length", "flag", "mapq", "hpv_match_bases",
        "hpv_aligned_query_bases", "hpv_ref_start1", "hpv_ref_end1",
        "hpv_query_start0", "hpv_query_end0", "left_flank_bases", "right_flank_bases",
        "hpv_exact_match_bases", "alignment_score",
    }
    with open(path, "r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for key in integer_fields:
                row[key] = int(row[key])
            row["hpv_alignment_identity"] = float(row["hpv_alignment_identity"])
            rows[row["sequence_id"]].append(row)
    return rows


def read_sequence_metadata(path: str, needed: Set[str]) -> Dict[str, dict]:
    rows: Dict[str, dict] = {}
    if not needed:
        return rows
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sequence_id = row["sequence_id"]
            if sequence_id not in needed:
                continue
            for key in ("sequence_length", "raw_read_count", "technical_bases"):
                row[key] = int(row[key])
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


def load_hpv_types(path: str) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    with open(path, "r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"GenBank ID", "Virus name"}
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise ValueError("HPV type CSV must contain GenBank ID and Virus name")
        for row in reader:
            accession = row["GenBank ID"].strip()
            name = row["Virus name"].strip()
            if accession:
                mapping[accession] = name
                mapping[accession.split(".")[0]] = name
    return mapping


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
    return fields[0], fields[1], int(fields[2]), int(fields[3])


def alignment_rank(row: dict) -> Tuple[int, int, int, int]:
    return (row["alignment_score"], row["mapq"], row["human_match_bases"], -row["edit_distance"])


def read_human_alignments(path: str, metadata: Dict[str, dict], args) -> Tuple[Dict[str, dict], Dict[str, List[dict]], dict]:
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
            quality = calculate_alignment_metrics(
                fields[5], tags.get("MD"), tags.get("NM"), fragment_length, reverse,
                metadata[sequence_id]["sequence"][fragment_start0:fragment_end0],
            )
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
                "quality": {"alignment_identity": quality["alignment_identity"]},
                "human_left_exact_anchor_bases": junction_exact_anchor(quality, "start"),
                "human_right_exact_anchor_bases": junction_exact_anchor(quality, "end"),
                "human_exact_match_bases": quality["exact_match_bases"] or 0,
                "human_alignment_identity": quality["alignment_identity"] or 0.0,
                "human_aligned_query_bases": metrics.aligned_query_bases,
                "human_ref_start1": ref_start1,
                "human_ref_end1": ref_end1,
                "human_query_start0": fragment_start0 + metrics.query_start0,
                "human_query_end0": fragment_start0 + metrics.query_end0,
                "nh": int(tags.get("NH", "1")),
                "edit_distance": int(tags.get("NM", "0")),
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
    evidence_by_key: Dict[Tuple[object, ...], dict] = {}

    for sequence_id, hpv_alignments in hpv_rows.items():
        for hpv in hpv_alignments:
            full = full_best.get(sequence_id)
            full_human_fraction = 0.0
            if full is not None and hpv["query_length"] > 0:
                full_human_fraction = full["human_match_bases"] / float(hpv["query_length"])
            coverage = full["coverage"] if full else (0.0, 0.0, 0.0, "NO_PRIMARY")
            union_pass = coverage[1] < args.full_human_fraction
            full_human_like = full_human_fraction >= args.full_human_fraction
            hpv_reverse = hpv["hpv_strand"] == "-"

            for human in flank_rows.get(sequence_id, []):
                side = human["kind"]
                if side == "L" and human["fragment_end0"] == hpv["hpv_query_start0"]:
                    junction_gap = hpv["hpv_query_start0"] - human["human_query_end0"]
                    human_query_side = "end"
                    hpv_query_side = "start"
                    orientation = "human(L)->HPV"
                elif side == "R" and human["fragment_start0"] == hpv["hpv_query_end0"]:
                    junction_gap = human["human_query_start0"] - hpv["hpv_query_end0"]
                    human_query_side = "start"
                    hpv_query_side = "end"
                    orientation = "HPV->human(R)"
                else:
                    continue
                if junction_gap < 0 or junction_gap > args.max_junction_gap:
                    continue
                if (hpv["hpv_exact_match_bases"] < min_threshold
                        or human["human_exact_match_bases"] < min_threshold
                        or hpv["hpv_alignment_identity"] < args.hpv_min_identity
                        or human["human_alignment_identity"] < args.human_min_identity):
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
                meta = metadata[sequence_id]
                hpv_technical_overlap = interval_overlap(
                    hpv["hpv_query_start0"], hpv["hpv_query_end0"], meta["technical_intervals"]
                )
                human_technical_overlap = interval_overlap(
                    human["human_query_start0"], human["human_query_end0"], meta["technical_intervals"]
                )
                hpv_effective_match = max(0, hpv["hpv_exact_match_bases"] - hpv_technical_overlap)
                human_effective_match = max(0, human["human_exact_match_bases"] - human_technical_overlap)
                hpv_anchor = hpv.get("hpv_right_exact_anchor_bases" if side == "R" else "hpv_left_exact_anchor_bases")
                human_anchor = human["human_left_exact_anchor_bases" if side == "R" else "human_right_exact_anchor_bases"]
                anchor_pass = all(value not in ("", None) and int(value) >= args.min_junction_exact_anchor
                                  for value in (hpv_anchor, human_anchor))
                gap_start = hpv["hpv_query_end0"] if side == "R" else human["human_query_end0"]
                gap_end = human["human_query_start0"] if side == "R" else hpv["hpv_query_start0"]
                mapping_confident = (
                    not full_human_like
                    and (union_pass or not args.enable_full_human_union_filter)
                    and (anchor_pass or not args.enable_junction_anchor_filter)
                    and human["mapq"] >= args.min_human_mapq
                    and human["nh"] == 1
                    and hpv["mapq"] >= args.min_hpv_mapq
                    and hpv_technical_overlap == 0
                    and human_technical_overlap == 0
                )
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
                    "junction_gap_sequence": meta["sequence"][gap_start:gap_end],
                    "hpv_query_start0": hpv["hpv_query_start0"], "hpv_query_end0": hpv["hpv_query_end0"],
                    "human_query_start0": human["human_query_start0"], "human_query_end0": human["human_query_end0"],
                    "hpv_junction_exact_anchor_bases": hpv_anchor, "human_junction_exact_anchor_bases": human_anchor,
                    "pass_junction_anchor": int(anchor_pass),
                    "full_human_primary_fraction": coverage[0], "full_human_compatible_union_fraction": coverage[1],
                    "full_human_best_chain_fraction": coverage[2], "full_human_alignment_class": coverage[3],
                    "full_human_union_filter_pass": int(union_pass),
                    "pass_hpv_mapq_strict": int(args.strict_hpv_min_mapq <= hpv["mapq"] < 255),
                    "hpv_match_bases": hpv["hpv_match_bases"],
                    "human_match_bases": human["human_match_bases"],
                    "hpv_technical_overlap_bases": hpv_technical_overlap,
                    "human_technical_overlap_bases": human_technical_overlap,
                    "hpv_effective_match_bases": hpv_effective_match,
                    "human_effective_match_bases": human_effective_match,
                    "hpv_alignment_id": hpv["hpv_alignment_id"],
                    "hpv_reference_view": hpv["hpv_reference_view"],
                    "hpv_alignment_identity": hpv["hpv_alignment_identity"],
                    "human_alignment_identity": human["human_alignment_identity"],
                    "hpv_mapq": hpv["mapq"],
                    "human_mapq": human["mapq"],
                    "human_nh": human["nh"],
                    "hpv_cigar": hpv["cigar"],
                    "human_cigar": human["cigar"],
                    "full_human_aligned_fraction": "%.6f" % full_human_fraction,
                    "full_human_like": bool_int(full_human_like),
                    "mapping_confident": bool_int(mapping_confident),
                    "raw_read_count": meta["raw_read_count"],
                }
                row.update({field: hpv.get(field, "") for field in HPV_COMPETITION_FIELDS})
                for threshold in thresholds:
                    length_pass = (
                        hpv_effective_match >= threshold and human_effective_match >= threshold
                    )
                    row["pass_length_%dbp" % threshold] = bool_int(length_pass)
                    row["pass_highconf_%dbp" % threshold] = bool_int(length_pass and mapping_confident)

                evidence_key = (event_id, sequence_id)
                previous = evidence_by_key.get(evidence_key)
                row_rank = (row["mapping_confident"], min(hpv_effective_match, human_effective_match),
                            hpv["alignment_score"], human["alignment_score"], human["mapq"])
                if previous is None or row_rank > previous["_rank"]:
                    row["_rank"] = row_rank
                    evidence_by_key[evidence_key] = row

    evidence_rows = sorted(evidence_by_key.values(), key=lambda row: (row["event_id"], row["sequence_id"]))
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
        "hpv_alignment_id", "hpv_reference_view", "hpv_alignment_identity", "human_alignment_identity",
        "human_mapq", "human_nh", "hpv_cigar", "human_cigar",
        "full_human_aligned_fraction", "full_human_like", "mapping_confident",
        "raw_read_count",
    ]
    evidence_columns = base_evidence_columns + list(HPV_COMPETITION_FIELDS + JUNCTION_AUDIT_FIELDS) + [
        name for threshold in thresholds
        for name in ("pass_length_%dbp" % threshold, "pass_highconf_%dbp" % threshold)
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
            event["unique_sequences_%dbp" % threshold] = len(passing)
            event["raw_reads_%dbp" % threshold] = sum(row["raw_read_count"] for row in passing)
            event["highconf_unique_sequences_%dbp" % threshold] = len(highconf)
            event["highconf_raw_reads_%dbp" % threshold] = sum(row["raw_read_count"] for row in highconf)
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
            "highconf_unique_sequences_%dbp" % threshold, "highconf_raw_reads_%dbp" % threshold,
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
        "raw_read_count", "sequence",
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
