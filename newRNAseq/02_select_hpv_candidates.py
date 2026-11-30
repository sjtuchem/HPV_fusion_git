#!/usr/bin/env python3
"""Audit HPV alignments, select candidates and emit each STAR query once."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

from fusion_common import (HPV_COMPETITION_FIELDS, calculate_alignment_metrics, cigar_metrics, iter_fasta,
                           junction_exact_anchor, parse_sam_tags, wrap_fasta)

ALIGNMENT_MODES = ("all_qualified", "best_score_ties", "near_best", "legacy_primary_only")


def query_overlap(left, right):
    """Require at least 80% reciprocal overlap of half-open intervals."""
    overlap = min(left[1], right[1]) - max(left[0], right[0])
    return overlap > 0 and 5 * overlap >= 4 * max(left[1] - left[0], right[1] - right[0])


COLUMNS = [
    "sequence_id", "hpv_alignment_id", "query_length", "hpv_ref",
    "hpv_ref_length", "flag", "is_primary", "is_secondary", "is_supplementary",
    "hpv_strand", "mapq", "cigar", "hpv_match_bases", "hpv_aligned_query_bases",
    "hpv_ref_start1", "hpv_ref_end1", "hpv_query_start0", "hpv_query_end0",
    "left_flank_bases", "right_flank_bases", "edit_distance", "alignment_score",
    "hpv_best_alignment_score", "hpv_alignment_score_delta", "md", "nm",
]

COLUMNS += list(HPV_COMPETITION_FIELDS) + [
    "hpv_reference_view", "hpv_exact_match_bases", "hpv_alignment_identity", "hpv_alignment_metrics_status",
    "hpv_left_exact_anchor_bases", "hpv_right_exact_anchor_bases",
]

def annotate_hpv_audit(fasta, mapped):
    for sid, query in iter_fasta(fasta):
        for row in mapped.get(sid, ()):
            metrics = calculate_alignment_metrics(row["cigar"], row["md"], row["nm"], len(query),
                                                  row["hpv_strand"] == "-", query)
            for field in ("exact_match_bases", "alignment_identity", "alignment_metrics_status"):
                row["hpv_" + field] = metrics[field]
            row["hpv_left_exact_anchor_bases"] = junction_exact_anchor(metrics, "start")
            row["hpv_right_exact_anchor_bases"] = junction_exact_anchor(metrics, "end")


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sam", default="-")
    parser.add_argument("--unique-fasta", required=True)
    parser.add_argument("--rotated-first", action="store_true")
    parser.add_argument("--out-alignments", required=True)
    parser.add_argument("--out-all-alignments")
    parser.add_argument("--out-star-fasta", required=True)
    parser.add_argument("--out-star-map")
    parser.add_argument("--summary", required=True)
    parser.add_argument("--prefilter-min-hpv", type=int, default=15)
    parser.add_argument("--prefilter-min-flank", type=int, default=15)
    parser.add_argument("--hpv-alignment-mode", choices=ALIGNMENT_MODES, default="all_qualified")
    parser.add_argument("--hpv-type-map")
    parser.add_argument("--hpv-min-identity", type=float, default=.98)
    parser.add_argument("--strict-hpv-min-mapq", type=int, default=20)
    parser.add_argument("--hpv-max-as-delta", type=int, default=5)
    return parser.parse_args()


def read_alignments(handle, lengths, rotated):
    mapped = defaultdict(list)
    refs = {}
    records = 0
    for line in handle:
        if line.rstrip("\r\n") == "@CO\tHPV_ORIGINAL_REFERENCE":
            rotated = False
            refs.clear()
            continue
        if line.startswith("@SQ\t"):
            tags = dict(field.split(":", 1) for field in line.rstrip("\r\n").split("\t")[1:])
            refs[tags["SN"]] = int(tags["LN"])
        if line.startswith("@"):
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            raise ValueError("Malformed BWA SAM record")
        records += 1
        sid, flag, ref, pos, mapq, cigar = fields[:6]
        flag = int(flag)
        if flag & 0x4:
            continue
        length = lengths[sid]
        reverse = bool(flag & 0x10)
        metrics = cigar_metrics(cigar, length, reverse)
        if metrics.query_end0 - metrics.query_start0 != metrics.aligned_query_bases or not metrics.ref_bases:
            raise ValueError("BWA CIGAR inconsistent with original query length: %s %s" % (sid, cigar))
        start = int(pos)
        end = start + metrics.ref_bases - 1
        if not 1 <= start <= end <= refs[ref]:
            raise ValueError("BWA alignment outside reference: %s %s" % (ref, cigar))
        tags = parse_sam_tags(fields)
        if rotated:
            midpoint = refs[ref] // 2
            origin = refs[ref] - midpoint
            if not start <= origin < end:
                continue
            start += midpoint
            end += midpoint
        view = "rotated_origin" if rotated else "original"
        identity = "\t".join((sid, ref, str(start), cigar, str(flag), mapq, tags.get("AS", ""), tags.get("NM", "")))
        aid = "HPVA_" + hashlib.sha256(identity.encode("utf-8")).hexdigest()
        secondary = bool(flag & 0x100)
        supplementary = bool(flag & 0x800)
        mapped[sid].append(dict(
            sequence_id=sid, hpv_alignment_id=aid, query_length=length,
            hpv_reference_view=view,
            hpv_ref=ref, hpv_ref_length=refs[ref], flag=flag, is_primary=int(not secondary and not supplementary),
            is_secondary=int(secondary), is_supplementary=int(supplementary),
            hpv_strand="-" if reverse else "+", mapq=int(mapq), cigar=cigar,
            hpv_match_bases=metrics.match_bases, hpv_aligned_query_bases=metrics.aligned_query_bases,
            hpv_ref_start1=start, hpv_ref_end1=end, hpv_query_start0=metrics.query_start0,
            hpv_query_end0=metrics.query_end0, left_flank_bases=metrics.query_start0,
            right_flank_bases=length - metrics.query_end0, edit_distance=int(tags["NM"]) if tags.get("NM", "").isdigit() else None,
            md=tags.get("MD", ""), nm=tags.get("NM", ""),
            alignment_score=int(tags.get("AS", metrics.match_bases)),
        ))
    if rotated:
        raise ValueError("Missing original-reference SAM stream")
    return mapped, records


def interval(row):
    return row["hpv_query_start0"], row["hpv_query_end0"]


def retain(rows, args, type_map):
    eligible = [row for row in rows if row["hpv_exact_match_bases"] is not None
                and row["hpv_exact_match_bases"] >= args.prefilter_min_hpv
                and max(row["left_flank_bases"], row["right_flank_bases"]) >= args.prefilter_min_flank]
    qualified = [row for row in eligible if row["hpv_alignment_identity"] >= args.hpv_min_identity]

    def types(alignments):
        return {type_map.get(row["hpv_ref"], type_map.get(row["hpv_ref"].split(".")[0], row["hpv_ref"]))
                for row in alignments}

    def placements(alignments):
        return {(row["hpv_ref"], row["hpv_strand"], row["hpv_ref_start1"], row["hpv_ref_end1"])
                for row in alignments}

    qualified_ids = {row["hpv_alignment_id"] for row in qualified}
    for row in rows:
        competitors = [other for other in rows if other is row or query_overlap(interval(row), interval(other))]
        best = max(other["alignment_score"] for other in competitors)
        candidates = [other for other in competitors if other["hpv_alignment_id"] in qualified_ids]
        qualified_best = max((other["alignment_score"] for other in candidates), default=best)
        near = [other for other in candidates if qualified_best - other["alignment_score"] <= args.hpv_max_as_delta]
        all_types = types(candidates)
        row.update(
            hpv_all_qualified_type_list=";".join(sorted(all_types)),
            hpv_best_score_type_list=";".join(sorted(types(other for other in candidates
                                                            if other["alignment_score"] == qualified_best))),
            hpv_near_best_type_list=";".join(sorted(types(near))),
            hpv_distinct_type_count=len(all_types),
            hpv_distinct_position_count=len(placements(candidates)),
            hpv_position_confident=int(any(other is row for other in near) and len(placements(near)) == 1
                                       and args.strict_hpv_min_mapq <= row["mapq"] < 255),
        )
        row["hpv_best_alignment_score"] = best
        row["hpv_alignment_score_delta"] = best - row["alignment_score"]
    if args.hpv_alignment_mode == "legacy_primary_only":
        primary = [row for row in eligible if row["is_primary"]]
        return sorted(primary, key=lambda row: (-row["alignment_score"], -row["mapq"], -row["hpv_match_bases"],
                                                 row["edit_distance"] is None, row["edit_distance"] or 0, row["hpv_alignment_id"]))[:1]
    if args.hpv_alignment_mode == "all_qualified":
        return eligible
    limit = 0 if args.hpv_alignment_mode == "best_score_ties" else args.hpv_max_as_delta
    return [row for row in eligible if row["hpv_alignment_score_delta"] <= limit]


def write_table(path, columns, rows):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_queries(args, candidates):
    map_columns = ["sequence_id", "hpv_alignment_id", "star_query_id", "flank_side", "flank_start0", "flank_end0"]
    counts = {"FULL": 0, "L": 0, "R": 0}
    links = []
    with open(args.out_star_fasta, "w", encoding="ascii") as out:
        for sid, sequence in iter_fasta(args.unique_fasta):
            if sid not in candidates:
                continue
            emitted = set()
            for row in candidates[sid]:
                intervals = [("FULL", 0, len(sequence))]
                if row["left_flank_bases"] >= args.prefilter_min_flank:
                    intervals.append(("L", 0, row["hpv_query_start0"]))
                if row["right_flank_bases"] >= args.prefilter_min_flank:
                    intervals.append(("R", row["hpv_query_end0"], len(sequence)))
                for side, start, end in intervals:
                    qname = "%s|%s|%d|%d" % (sid, side, start, end)
                    if qname not in emitted:
                        emitted.add(qname)
                        counts[side] += 1
                        out.write(">%s\n%s\n" % (qname, wrap_fasta(sequence[start:end])))
                    if args.out_star_map:
                        links.append(dict(zip(map_columns, (sid, row["hpv_alignment_id"], qname, side, start, end))))
    if args.out_star_map:
        write_table(args.out_star_map, map_columns, links)
    return {"star_full_queries": counts["FULL"], "star_left_flank_queries": counts["L"],
            "star_right_flank_queries": counts["R"]}


def main():
    args = parse_args()
    if args.hpv_max_as_delta < 0:
        raise ValueError("--hpv-max-as-delta must be nonnegative")
    if not 0 <= args.hpv_min_identity <= 1 or not 0 <= args.strict_hpv_min_mapq <= 254:
        raise ValueError("Invalid HPV identity or strict MAPQ")
    type_map = {}
    if args.hpv_type_map:
        with open(args.hpv_type_map, encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                accession = row["GenBank ID"].strip()
                if accession:
                    name = row["Virus name"].strip()
                    type_map[accession] = type_map[accession.split(".")[0]] = name
    for output in (args.out_alignments, args.out_all_alignments, args.out_star_fasta, args.out_star_map, args.summary):
        if output:
            Path(output).parent.mkdir(parents=True, exist_ok=True)
    lengths = {sid: len(seq) for sid, seq in iter_fasta(args.unique_fasta)}
    if args.sam == "-":
        mapped, records = read_alignments(sys.stdin, lengths, args.rotated_first)
    else:
        with open(args.sam, encoding="utf-8") as handle:
            mapped, records = read_alignments(handle, lengths, args.rotated_first)
    annotate_hpv_audit(args.unique_fasta, mapped)
    ordered = {sid: sorted(mapped[sid], key=lambda row: row["hpv_alignment_id"]) for sid in sorted(mapped)}
    candidates = {}
    for sid, rows in ordered.items():
        picks = retain(rows, args, type_map)
        if picks:
            candidates[sid] = list({row["hpv_alignment_id"]: row for row in picks}.values())
    if args.out_all_alignments:
        write_table(args.out_all_alignments, COLUMNS, (row for rows in ordered.values() for row in rows))
    write_table(args.out_alignments, COLUMNS, (row for rows in candidates.values() for row in rows))
    counts = write_queries(args, candidates)
    counts.update(sam_records=records, mapped_alignments=sum(map(len, ordered.values())),
                  candidate_sequences=len(candidates), candidate_alignments=sum(map(len, candidates.values())),
                  circular_origin_candidates=sum(any(r["hpv_reference_view"] == "rotated_origin" for r in rows)
                                                 for rows in candidates.values()),
                  hpv_alignment_mode=args.hpv_alignment_mode, hpv_max_as_delta=args.hpv_max_as_delta)
    Path(args.summary).write_text(json.dumps(counts, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("[OK] HPV candidate unique sequences: %d" % len(candidates), flush=True)


if __name__ == "__main__":
    main()
