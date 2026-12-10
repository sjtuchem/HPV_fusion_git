#!/usr/bin/env python3
"""Test candidate HPV and human query intervals against the competing reference."""

import argparse
import csv
import hashlib
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

from fusion_common import calculate_alignment_metrics, parse_sam_tags
from importlib import import_module

records = import_module("06_merge_breakpoint_results").records


def key(sequence):
    return "Q_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()


def alignments(handle, queries):
    retained = defaultdict(list)
    for line in handle:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        if int(fields[1]) & 4:
            continue
        sequence = queries[fields[0]]
        tags = parse_sam_tags(fields)
        metrics = calculate_alignment_metrics(fields[5], tags.get("MD"), tags.get("NM"),
                                              len(sequence), bool(int(fields[1]) & 16), sequence)
        if metrics["alignment_metrics_status"] != "ok":
            continue
        # Coverage measures paired query bases; identity and coverage are distinct.
        retained[fields[0]].append((metrics["paired_alignment_bases"] / len(sequence),
                                    metrics["alignment_identity"], fields[2]))
    return retained


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--hpv-reference", type=Path, required=True)
    parser.add_argument("--star-index", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=int, default=30)
    parser.add_argument("--min-identity", type=float, default=.98)
    parser.add_argument("--min-coverage", type=float, default=.98)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    if not 0 < args.min_identity <= 1 or not 0 < args.min_coverage <= 1 or args.threads < 1:
        parser.error("Invalid coverage, identity or thread count")
    selected = [row for row in records(args.evidence)
                if row.get("pass_highconf_%dbp" % args.threshold) == "1"]
    needed = {r["sequence_id"] for r in selected}
    sequence = {r["sequence_id"]: r["sequence"] for r in records(args.metadata) if r["sequence_id"] in needed}
    if needed - sequence.keys():
        raise ValueError("Missing query sequences from candidate metadata")
    human_queries, hpv_queries = {}, {}
    for row in selected:
        bases = sequence[row["sequence_id"]]
        for side, competitor_queries in (("hpv", human_queries), ("human", hpv_queries)):
            lo, hi = (int(row[side + "_query_" + attr]) for attr in ("start0", "end0"))
            if not 0 <= lo < hi <= len(bases):
                raise ValueError("Invalid candidate query span")
            arm = bases[lo:hi]
            row["_q_" + side] = key(arm)
            competitor_queries[key(arm)] = arm
            competitor_queries[key(bases)] = bases
        row["_full"] = key(bases)
    human, hpv = {}, {}
    if selected:
        with tempfile.TemporaryDirectory(prefix="competition-", dir=args.output.parent) as folder:
            root = Path(folder)
            for name, queries in (("human", human_queries), ("hpv", hpv_queries)):
                with (root / (name + ".fa")).open("w") as handle:
                    for qid, bases in queries.items():
                        handle.write(">%s\n%s\n" % (qid, bases))
            prefix = str(root / "STAR.")
            subprocess.run(["STAR", "--genomeDir", str(args.star_index), "--readFilesIn", str(root / "human.fa"),
                            "--outFileNamePrefix", prefix, "--outSAMtype", "SAM", "--alignEndsType", "Local",
                            "--outSAMattributes", "NH", "AS", "nM", "NM", "MD", "--runThreadN", str(args.threads)],
                           check=True)
            with open(prefix + "Aligned.out.sam") as handle:
                human = alignments(handle, human_queries)
            with (root / "bwa.sam").open("w") as handle:
                subprocess.run(["bwa", "mem", "-a", "-Y", "-t", str(args.threads), str(args.hpv_reference),
                                str(root / "hpv.fa")], stdout=handle, check=True)
            with (root / "bwa.sam").open() as handle:
                hpv = alignments(handle, hpv_queries)

    def competitor(indices, q):
        return max((item for item in indices.get(q, ()) if item[0] >= args.min_coverage
                    and item[1] >= args.min_identity), default=(0.0, 0.0, ""))

    fields = ("event_id", "sequence_id", "hpv_alignment_id", "hpv_arm_human_competitor", "human_arm_hpv_competitor",
              "full_hpv_coverage", "full_human_coverage", "alternative_alignment_identity",
              "alternative_explanation", "competitive_alignment_pass")
    with args.output.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in selected:
            a, b = competitor(human, row["_q_hpv"]), competitor(hpv, row["_q_human"])
            full_human, full_hpv = competitor(human, row["_full"]), competitor(hpv, row["_full"])
            explanations = [name for name, result in (
                ("HPV_ARM_MATCHES_HUMAN", a), ("HUMAN_ARM_MATCHES_HPV", b),
                ("FULL_HUMAN", full_human), ("FULL_HPV", full_hpv),
            ) if result[2]]
            writer.writerow(dict(
                {field: row[field] for field in fields[:3]},
                hpv_arm_human_competitor=a[2], human_arm_hpv_competitor=b[2],
                full_hpv_coverage=max((x[0] for x in hpv.get(row["_full"], ()) if x[1] >= args.min_identity), default=0.0),
                full_human_coverage=max((x[0] for x in human.get(row["_full"], ()) if x[1] >= args.min_identity), default=0.0),
                alternative_alignment_identity=max(x[1] for x in (a, b, full_human, full_hpv)),
                alternative_explanation=";".join(explanations) or "NO_QUALIFYING_REPORTED_ALIGNMENT",
                competitive_alignment_pass=int(not explanations),
            ))


if __name__ == "__main__":
    main()
