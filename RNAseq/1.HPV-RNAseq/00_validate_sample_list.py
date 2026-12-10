#!/usr/bin/env python3
"""Validate a clean no-UMI batch list and emit normalized two-column jobs."""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path
from typing import Iterable


FIELDS = ("sample", "merged_fastq")
SAFE_SAMPLE = re.compile(r"^[A-Za-z0-9._@+-]+$")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample-list", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--report", required=True)
    parser.add_argument("--no-check-files", action="store_true")
    return parser.parse_args()


def meaningful_lines(path: Path) -> Iterable[str]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        for raw in handle:
            if raw.strip() and not raw.lstrip().startswith("#"):
                yield raw


def main() -> None:
    args = parse_args()
    source = Path(args.sample_list)
    if not source.is_file() or source.stat().st_size == 0:
        raise FileNotFoundError("sample.list is missing or empty: %s" % source)

    reader = csv.DictReader(meaningful_lines(source), delimiter="\t")
    if reader.fieldnames is None:
        raise ValueError("sample.list has no header")
    reader.fieldnames = [field.strip() for field in reader.fieldnames]
    if tuple(reader.fieldnames) != FIELDS:
        raise ValueError(
            "sample.list must contain exactly two columns in this order: %s; got: %s" %
            ("\t".join(FIELDS), "\t".join(reader.fieldnames))
        )

    rows = []
    seen_samples = set()
    for line_number, row in enumerate(reader, start=2):
        if None in row:
            raise ValueError("line %d: too many tab-separated columns" % line_number)
        sample = (row.get("sample") or "").strip()
        merged_text = (row.get("merged_fastq") or "").strip()
        if not sample or sample in (".", "..") or not SAFE_SAMPLE.fullmatch(sample):
            raise ValueError(
                "line %d: unsafe sample name %r; allowed: letters, numbers, . _ @ + -" %
                (line_number, sample)
            )
        if sample in seen_samples:
            raise ValueError("line %d: duplicate sample name: %s" % (line_number, sample))
        seen_samples.add(sample)
        merged = Path(merged_text)
        if not merged_text or not merged.is_absolute():
            raise ValueError(
                "line %d: merged_fastq must be an absolute path: %s" %
                (line_number, merged_text)
            )
        if not args.no_check_files and (not merged.is_file() or merged.stat().st_size == 0):
            raise FileNotFoundError(
                "line %d: merged_fastq missing or empty: %s" % (line_number, merged)
            )
        rows.append({"sample": sample, "merged_fastq": str(merged)})

    if not rows:
        raise ValueError("sample.list contains no active sample rows")

    destination = Path(args.output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)
    temporary.replace(destination)

    report = {
        "status": "PASS",
        "analysis_mode": "MERGED_FASTQ_READ_SUPPORT",
        "sample_count": len(rows),
        "samples": [row["sample"] for row in rows],
        "source": str(source.resolve()),
        "normalized_jobs": str(destination.resolve()),
        "file_existence_checked": not args.no_check_files,
    }
    report_path = Path(args.report)
    report_tmp = report_path.with_name(report_path.name + ".tmp")
    report_tmp.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    report_tmp.replace(report_path)
    print("[OK] validated %d unique no-UMI sample rows" % len(rows), file=sys.stderr)


if __name__ == "__main__":
    main()
