#!/usr/bin/env python3
"""Run a separate, orientation-specific primer-anchored candidate audit."""

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tempfile
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path

from fusion_common import (
    arm_quality, calculate_alignment_metrics, cigar_metrics,
    detect_technical_intervals, iter_fastq, parse_sam_tags,
    reference_boundary, revcomp, technical_cassettes,
)
from fragment_umi import assess_pair, quality_aware_families
from primer_panel import load_panel, verify_anchor

CATEGORY = "PRIMER_ANCHORED_FUSION_CANDIDATE"
PREVIEW_FIELDS = ("junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt",
                  "junction_hpv_primer_nt", "junction_hpv_template_nt")


def junction_preview(hit, primer_length, template_length):
    gap = hit["junction_gap_bases"]
    motif = hit["full"][:primer_length + template_length]
    hpv = motif[-20:]
    template = hpv[-template_length:]
    return dict(junction_hpv_20nt=hpv, junction_gap_nt=hit["suffix"][:gap],
                junction_human_20nt=hit["suffix"][gap:gap + 20],
                junction_hpv_primer_nt=hpv[:-len(template)], junction_hpv_template_nt=template)


def pair_records(r1, r2):
    for left, right in zip_longest(iter_fastq(str(r1)), iter_fastq(str(r2))):
        if left is None or right is None or left[0] != right[0]:
            raise ValueError("Raw mate IDs/counts disagree: %s / %s" % (r1, r2))
        yield left, right


def find_anchor(sequence, motif, minimum_length):
    """Locate a single end-anchored motif in either observed orientation."""
    hits = []
    for reverse in (False, True):
        oriented = revcomp(sequence) if reverse else sequence
        positions = {0} | {end for start, end, _ in technical_cassettes(oriented) if start == 0}
        for start in sorted(positions):
            cut = start + len(motif)
            suffix = oriented[cut:]
            if oriented.startswith(motif, start) and len(suffix) >= minimum_length:
                hits.append((reverse, start, suffix, oriented[start:]))
    return hits[0] if len(hits) == 1 else None


def fragment_key(sample, tube, cluster):
    return hashlib.sha256("\t".join((sample, tube, cluster)).encode()).hexdigest()


def collect_hits(args, motif):
    merged = defaultdict(set)
    merged_input = args.paired_fastq or args.merged
    if merged_input:
        for read_id, sequence, _ in iter_fastq(str(merged_input)):
            key = read_id
            if args.paired_fastq:
                cluster, marker, label = read_id.rpartition("|HPVF|")
                tube, separator, source = label.partition("|")
                if not marker or not separator or tube not in ("A", "B") or source not in ("assembled", "R1", "R2"):
                    raise ValueError("Invalid v5 paired FASTQ read ID: " + read_id)
                if source != "assembled":
                    continue  # Raw R1 and R2 are examined below.
                key = (tube, cluster)
            hit = find_anchor(sequence, motif, args.min_human_exact)
            if hit:
                merged[key].add(hit)
    seen_merged = set()
    ambiguous_merged = set()
    for tube, r1, r2 in args.raw_pair:
        for left, right in pair_records(r1, r2):
            cluster = left[0]
            reads = []
            for mate, source in ((left, "R1"), (right, "R2")):
                seq = revcomp(mate[1]) if source == "R2" else mate[1]
                hit = find_anchor(seq, motif, args.min_human_exact)
                if hit:
                    reads.append((source, hit))
            key = (tube, cluster) if args.paired_fastq else cluster
            if key in merged:
                if key in seen_merged:
                    ambiguous_merged.add(key)
                seen_merged.add(key)
                reads.extend(("MERGED_QC", hit) for hit in sorted(merged[key]))
            if not reads:
                continue
            quality = assess_pair(left, right, args.umi_min_base_q, args.umi_min_mean_q, args.umi_max_low_bases)
            source = quality["umi_source"]
            fragment = fragment_key(args.sample, tube, cluster)
            for mate, hit in reads:
                reverse, start, suffix, full = hit
                yield dict(
                    original_read_id=cluster, fragment_id=fragment, tube=tube, mate_source=mate,
                    **quality, x7_orientation=";".join(
                        sorted({part.split(":")[1] for part in source.split(";") if ":" in part})),
                    technical_cassette_side=("right" if reverse else "left") if start else "",
                    primer_orientation="-" if reverse else "+",
                    original_query_orientation="-" if reverse ^ (mate == "R2") else "+",
                    analysis_query_orientation="human(L)->HPV" if reverse else "HPV->human(R)",
                    reverse_complement_applied=int(mate == "R2"),
                    inferred_rna_orientation="unknown", rna_orientation_confidence="unknown",
                    primer_start0=start, suffix=suffix, full=full,
                )
    if ambiguous_merged:
        raise ValueError("Merged candidate IDs occur in multiple raw pairs; supply a tube-resolved input")
    if set(merged) - seen_merged:
        raise ValueError("Merged candidates could not be associated with raw pairs")


def align_queries(args, queries, directory, audit_ids=()):
    if not queries:
        return {}, {}
    audit_ids = set(audit_ids)
    fasta = directory / "queries.fa"
    with fasta.open("w", encoding="ascii") as handle:
        for qid, sequence in queries.items():
            handle.write(">%s\n%s\n" % (qid, sequence))
    prefix = str(directory / "star.")
    subprocess.run([
        args.star, "--genomeDir", str(args.star_index), "--readFilesIn", str(fasta),
        "--runThreadN", str(args.threads), "--alignEndsType", "Local", "--outSAMtype", "SAM",
        "--outSAMattributes", "NH", "HI", "AS", "nM", "NM", "MD",
        "--outFilterMultimapNmax", "10", "--outSAMmapqUnique", "60", "--outFileNamePrefix", prefix,
    ], check=True)
    best = {}
    audit = defaultdict(set)
    with open(prefix + "Aligned.out.sam", encoding="ascii") as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            flag = int(fields[1])
            if flag & (4 | 2048):
                continue
            qid, cigar = fields[0], fields[5]
            tags = parse_sam_tags(fields)
            if qid not in audit_ids and (flag & 256 or tags.get("NH") != "1"):
                continue
            reverse = bool(flag & 16)
            sequence = queries[qid]
            geometry = cigar_metrics(cigar, len(sequence), reverse)
            quality = calculate_alignment_metrics(
                cigar, tags.get("MD"), tags.get("NM"), len(sequence), reverse, sequence
            )
            if qid in audit_ids:
                if (quality["alignment_metrics_status"] == "ok" and
                        quality["exact_match_bases"] >= .98 * len(sequence) and
                        quality["alignment_identity"] >= .98):
                    audit[qid].add(fields[2])
                if flag & 256 or tags.get("NH") != "1":
                    continue
            technical = detect_technical_intervals(sequence)
            overlap = any(geometry.query_start0 < end and start < geometry.query_end0
                          for start, end in technical)
            arm = arm_quality(quality, 0, technical, "start", overlap)
            mapq = int(fields[4])
            if (arm["effective_exact_match_bases"] is None or
                    arm["effective_exact_match_bases"] < args.min_human_exact or
                    arm["biological_identity"] < args.min_human_identity or
                    not args.min_human_mapq <= mapq < 255 or
                    geometry.query_start0 > args.max_gap or
                    (arm["junction_exact_anchor_bases"] or 0) < args.min_anchor or overlap):
                continue
            ref_start = int(fields[3])
            ref_end = ref_start + geometry.ref_bases - 1
            best[qid] = dict(
                human_chr=fields[2], human_breakpoint=reference_boundary(ref_start, ref_end, reverse, "start"),
                human_strand="-" if reverse else "+", human_breakend_side="ref_end" if reverse else "ref_start",
                human_exact_match_bases=arm["effective_exact_match_bases"], human_identity=arm["biological_identity"],
                human_junction_anchor=arm["junction_exact_anchor_bases"], human_mapq=mapq,
                junction_gap_bases=geometry.query_start0, human_cigar=cigar,
            )
    return best, audit


def query_id(sequence):
    return "Q_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()


def write_table(path, rows, fields):
    opener = gzip.open if path.suffix == ".gz" else open
    tmp = path.with_name(path.name + ".tmp")
    with opener(tmp, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--hpv-reference", type=Path, required=True)
    parser.add_argument("--star-index", type=Path, required=True)
    parser.add_argument("--raw-pair", nargs=3, action="append", metavar=("TUBE", "R1", "R2"), required=True)
    merged_input = parser.add_mutually_exclusive_group()
    merged_input.add_argument("--merged", type=Path)
    merged_input.add_argument("--paired-fastq", type=Path, help="Use assembled records from the v5 paired FASTQ")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--panel", type=Path, default=Path(__file__).with_name("primer_anchors.tsv"))
    parser.add_argument("--primer-id", default="HPV16_226")
    parser.add_argument("--nonprimer", default="AG")
    parser.add_argument("--hpv-breakpoint", type=int, default=226)
    parser.add_argument("--min-human-exact", type=int, default=50)
    parser.add_argument("--min-human-identity", type=float, default=.98)
    parser.add_argument("--min-human-mapq", type=int, default=20)
    parser.add_argument("--max-gap", type=int, default=0)
    parser.add_argument("--min-anchor", type=int, default=10)
    parser.add_argument("--umi-min-base-q", type=int, default=20)
    parser.add_argument("--umi-min-mean-q", type=float, default=25)
    parser.add_argument("--umi-max-low-bases", type=int, default=0)
    parser.add_argument("--umi-parent-min-q", type=int, default=30)
    parser.add_argument("--umi-child-max-q", type=int, default=24)
    parser.add_argument("--star", default="STAR")
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    tubes = [tube for tube, _, _ in args.raw_pair]
    if len(tubes) != len(set(tubes)) or set(tubes) - {"A", "B"}:
        parser.error("Supply each raw tube A/B at most once")
    if (not args.nonprimer or set(args.nonprimer) - set("ACGT") or
            not 0 <= args.min_human_identity <= 1 or args.min_human_exact < 1 or
            args.min_human_mapq < 0 or min(args.max_gap, args.min_anchor) < 0 or args.threads < 1):
        parser.error("Invalid alignment parameters")
    primer = load_panel(args.panel)[args.primer_id]
    accessions = verify_anchor(args.hpv_reference, primer, args.nonprimer, args.hpv_breakpoint)
    args.out_dir.mkdir(parents=True, exist_ok=False)
    hits = list(collect_hits(args, primer["primer_sequence"] + args.nonprimer))
    queries = {query_id(hit["suffix"]): hit["suffix"] for hit in hits}
    distinct_suffixes = len(queries)
    audit_queries = {query_id(hit["full"]): hit["full"] for hit in hits}
    primer_qid = query_id(primer["primer_sequence"])
    if hits:
        audit_queries[primer_qid] = primer["primer_sequence"]
    queries.update(audit_queries)
    star_work = args.out_dir / "star_work"
    star_work.mkdir(parents=True, exist_ok=True)
    alignments, human_audit = align_queries(args, queries, star_work, audit_queries)
    event_fields = (
        "sample", "event_id", "evidence_category", "primer_id", "primer_sequence",
        "primer_exact_match_bases", "primer_mismatch_bases", "primer_orientation",
        "hpv_nonprimer_exact_match_bases", "expected_hpv_breakpoint", "target_accession",
        "human_chr", "human_breakpoint", "human_strand", "human_breakend_side",
        "analysis_query_orientation", "inferred_rna_orientation", "rna_orientation_confidence",
        "primer_exact_hpv_accessions", "primer_human_alignment_hits", "full_query_human_competitor",
        "primer_specificity_status",
    )
    candidates = defaultdict(list)
    for hit in hits:
        alignment = alignments.get(query_id(hit["suffix"]))
        if alignment is None:
            continue
        reverse = hit["primer_orientation"] == "-"
        strand = alignment["human_strand"]
        if reverse:
            strand = "+" if strand == "-" else "-"
        key = (args.sample, args.primer_id, args.hpv_breakpoint, hit["primer_orientation"],
               alignment["human_chr"], alignment["human_breakpoint"], strand, alignment["human_breakend_side"])
        eid = "PA_" + hashlib.sha256(repr(key).encode()).hexdigest()[:20]
        hit.update(alignment, event_id=eid, sample=args.sample, evidence_category=CATEGORY,
                   primer_id=args.primer_id, primer_sequence=primer["primer_sequence"],
                   primer_exact_match_bases=len(primer["primer_sequence"]), primer_mismatch_bases=0,
                   hpv_nonprimer_exact_match_bases=len(args.nonprimer), expected_hpv_breakpoint=args.hpv_breakpoint,
                   target_accession=primer["target_accession"], human_strand=strand,
                   primer_exact_hpv_accessions=";".join(accessions),
                   primer_human_alignment_hits=";".join(sorted(human_audit.get(primer_qid, ()))),
                   full_query_human_competitor=";".join(sorted(human_audit.get(query_id(hit["full"]), ()))),
                   primer_specificity_status=("ALTERNATIVE_REPORTED" if len(accessions) > 1 or
                                              human_audit.get(primer_qid) or human_audit.get(query_id(hit["full"]))
                                              else "NO_ALTERNATIVE_IN_REPORTED_ALIGNMENTS"))
        hit.update(junction_preview(hit, len(primer["primer_sequence"]), len(args.nonprimer)))
        candidates[eid].append(hit)
    event_rows = []
    for _, rows in sorted(candidates.items()):
        fragments = {row["fragment_id"] for row in rows}
        raw_ends = {(row["fragment_id"], row["mate_source"]) for row in rows if row["mate_source"] != "MERGED_QC"}
        valid, corrections = quality_aware_families(rows, args.umi_parent_min_q, args.umi_child_max_q)
        for row in rows:
            row["quality_aware_parent_umi"] = corrections.get((row["tube"], row["umi_sequence"]), "")
        by_preview = defaultdict(set)
        for row in rows:
            by_preview[tuple(row[field] for field in PREVIEW_FIELDS)].add(row["fragment_id"])
        representative = min(by_preview, key=lambda preview: (-len(by_preview[preview]), preview))
        event_rows.append(dict(
            rows[0], **dict(zip(PREVIEW_FIELDS, representative)),
            junction_preview_supporting_fragments=len(by_preview[representative]),
            full_query_human_competitor=";".join(sorted({chr_name for x in rows
                for chr_name in x["full_query_human_competitor"].split(";") if chr_name})),
            primer_specificity_status=("ALTERNATIVE_REPORTED" if any(
                x["primer_specificity_status"] == "ALTERNATIVE_REPORTED" for x in rows)
                else "NO_ALTERNATIVE_IN_REPORTED_ALIGNMENTS"),
            raw_read_end_support=len(raw_ends), supporting_fragments=len(fragments),
            merged_qc_support=len({r["fragment_id"] for r in rows if r["mate_source"] == "MERGED_QC"}),
            exact_umi_families=len({(r["tube"], r["umi_sequence"]) for r in rows if r["umi_sequence"]}),
            quality_filtered_umi_families=len(valid), quality_aware_corrected_umi_families=len(valid),
            low_quality_umi_families_attached=len(corrections),
            human_exact_match_bases=max(r["human_exact_match_bases"] for r in rows),
            human_identity=max(r["human_identity"] for r in rows),
            human_junction_anchor=max(r["human_junction_anchor"] for r in rows),
        ))
    extra = ("human_exact_match_bases", "human_identity", "human_junction_anchor", *PREVIEW_FIELDS)
    write_table(args.out_dir / "fusion_events.primer_anchored.tsv", event_rows, event_fields + extra + (
        "raw_read_end_support", "supporting_fragments", "merged_qc_support", "exact_umi_families",
        "quality_filtered_umi_families", "quality_aware_corrected_umi_families", "low_quality_umi_families_attached",
        "junction_preview_supporting_fragments",
    ))
    write_table(args.out_dir / "fusion_evidence.primer_anchored.tsv.gz",
                (row for rows in candidates.values() for row in rows), event_fields + extra + (
        "original_read_id", "fragment_id", "tube", "mate_source", "original_query_orientation",
        "reverse_complement_applied", "umi_sequence", "umi_source", "umi_extraction_status",
        "umi_quality_status", "umi_base_qualities", "r1_umi_base_qualities", "r2_umi_base_qualities",
        "umi_min_quality", "umi_mean_quality", "umi_low_quality_base_count", "quality_aware_parent_umi",
        "x7_orientation", "technical_cassette_side", "primer_start0", "human_mapq",
        "human_cigar", "junction_gap_bases",
    ))
    report = dict(sample=args.sample, evidence_category=CATEGORY, reference_accession=primer["target_accession"],
                  layout_policy=primer["expected_library_position"], raw_anchor_observations=len(hits),
                  distinct_human_queries=distinct_suffixes, candidates=len(event_rows),
                  min_human_exact=args.min_human_exact,
                  human_specificity_limit="STAR reported alignments only; no hit does not establish exclusivity.",
                  interpretation="Only two template bases in the default anchor; viral provenance needs independent evidence.")
    (args.out_dir / "fusion_summary.primer_anchored.json").write_text(
        json.dumps(report, sort_keys=True, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
