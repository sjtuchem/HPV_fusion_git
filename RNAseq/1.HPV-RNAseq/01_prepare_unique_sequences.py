#!/usr/bin/env python3
"""Collapse identical sequences in a supplied merged FASTQ."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
from collections import Counter
from pathlib import Path

from fusion_common import iter_fastq, parse_fragment_read_id, wrap_fasta


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--merged-fastq", required=True)
    parser.add_argument("--out-dir", required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    merged_fastq = Path(args.merged_fastq)
    if not merged_fastq.is_file() or merged_fastq.stat().st_size == 0:
        raise FileNotFoundError("Missing or empty merged FASTQ: %s" % merged_fastq)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = out_dir / (args.sample + ".unique_sequences.fa")
    metadata_path = out_dir / (args.sample + ".unique_sequences.tsv.gz")
    summary_path = out_dir / (args.sample + ".prepare_summary.json")
    fasta_tmp = Path(str(fasta_path) + ".tmp")
    metadata_tmp = Path(str(metadata_path) + ".tmp")
    summary_tmp = Path(str(summary_path) + ".tmp")

    # Remove only known incomplete files from an interrupted preparation.
    stale_paths = (
        fasta_tmp,
        metadata_tmp,
        summary_tmp,
    )
    for path in stale_paths:
        if path.exists():
            path.unlink()

    counts: Counter[str] = Counter()
    mate_source_counts: Counter[str] = Counter()
    merged_reads = 0
    print(
        "[MODE] Reading the supplied merged FASTQ only; raw R1/R2 are not accessed",
        flush=True,
    )
    for record_number, (read_id, sequence, _) in enumerate(iter_fastq(str(merged_fastq)), start=1):
        counts[sequence] += 1
        _, mate_source = parse_fragment_read_id(read_id)
        mate_source_counts[mate_source] += 1
        merged_reads = record_number
        if record_number % 1_000_000 == 0:
            print(
                "[COLLAPSE] merged_reads=%d unique_sequences=%d" %
                (record_number, len(counts)),
                flush=True,
            )

    header = [
        "sample", "sequence_id", "sequence_length", "raw_read_count",
        "technical_intervals0", "technical_bases", "sequence",
    ]
    print("[WRITE] Writing %d unique sequences" % len(counts), flush=True)
    with fasta_tmp.open("w", encoding="ascii") as fasta_out, gzip.open(
        metadata_tmp, "wt", encoding="utf-8", newline=""
    ) as metadata_out:
        writer = csv.writer(metadata_out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for sequence_number, (sequence, raw_count) in enumerate(counts.items(), start=1):
            digest = hashlib.sha256(sequence.encode("ascii")).hexdigest()
            sequence_id = "SEQ_" + digest
            writer.writerow([
                args.sample,
                sequence_id,
                len(sequence),
                raw_count,
                ".",
                0,
                sequence,
            ])
            fasta_out.write(
                ">%s count=%d\n%s\n" % (sequence_id, raw_count, wrap_fasta(sequence))
            )
            if sequence_number % 1_000_000 == 0:
                print(
                    "[WRITE] unique_sequences_written=%d/%d" %
                    (sequence_number, len(counts)),
                    flush=True,
                )

    summary = {
        "sample": args.sample,
        "merged_fastq": str(merged_fastq.resolve()),
        "merged_reads": merged_reads,
        "unique_sequences": len(counts),
        "mate_source_counts": dict(sorted(mate_source_counts.items())),
        "support_mode": "MERGED_READ_SUPPORT",
        "analysis_mode": "MERGED_FASTQ_READ_SUPPORT",
        "raw_r1_r2_accessed": False,
        "raw_read_count_definition": "number_of_exact_sequence_occurrences_in_merged_fastq",
    }
    with summary_tmp.open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2, sort_keys=True)
        handle.write("\n")

    os.replace(fasta_tmp, fasta_path)
    os.replace(metadata_tmp, metadata_path)
    os.replace(summary_tmp, summary_path)
    print(
        "[OK] unique_sequences=%d merged_reads=%d" % (len(counts), merged_reads),
        flush=True,
    )
    print("[OUT] %s" % fasta_path, flush=True)
    print("[OUT] %s" % metadata_path, flush=True)


if __name__ == "__main__":
    main()
