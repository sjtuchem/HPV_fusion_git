#!/usr/bin/env python3
"""Prepare one RNA-seq input containing assembled reads and both unassembled mates."""

from __future__ import annotations

import argparse
import gzip
import json
import re
import subprocess
import tempfile
from collections import deque
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

from fusion_common import iter_fastq, revcomp


def write_record(handle, record):
    read_id, sequence, quality = record
    handle.write(f"@{read_id}\n{sequence}\n+\n{quality}\n")


def write_unassembled_r2(output, r2_output, r1, r2, orientation):
    if r1 is None or r2 is None or r1[0] != r2[0]:
        raise ValueError(f"Unassembled mate count or ID mismatch: {r1 and r1[0]} / {r2 and r2[0]}")
    read_id, seq, quality = r2
    if orientation == "raw":
        seq, quality = revcomp(seq), quality[::-1]
    record = (f"{read_id}|RNA_UNASSEMBLED_R2", seq, quality)
    write_record(output, record)
    if r2_output is not None:
        write_record(r2_output, record)


def append_to_legacy(args, output, r2_output):
    """Require the old file to end in the exact unassembled forward stream."""
    legacy = iter_fastq(str(args.legacy_merged))
    forward = iter_fastq(str(args.unassembled_forward))
    reverse = iter_fastq(str(args.unassembled_reverse))
    r1 = next(forward, None)
    r2 = next(reverse, None)
    assembled, unassembled = 0, 0
    in_forward_block = False
    for record in legacy:
        if not in_forward_block and (r1 is None or record[0] != r1[0]):
            write_record(output, record)
            assembled += 1
            continue
        in_forward_block = True
        if record != r1:
            raise ValueError(f"Legacy FASTQ differs from the unassembled forward block at {record[0]}")
        write_record(output, record)
        write_unassembled_r2(output, r2_output, r1, r2, args.r2_orientation)
        unassembled += 1
        r1, r2 = next(forward, None), next(reverse, None)
    if r1 is not None or r2 is not None:
        raise ValueError("Legacy FASTQ did not consume the complete synchronized unassembled mate files")
    return assembled, unassembled


def validate_raw_mates(r1, r2):
    count = 0
    for i, (left, right) in enumerate(zip_longest(iter_fastq(str(r1)), iter_fastq(str(r2))), start=1):
        if left is None or right is None or left[0] != right[0]:
            raise ValueError(f"Original R1/R2 record IDs or counts differ at record {i}")
        count += 1
    if count == 0:
        raise ValueError("Original R1/R2 FASTQs contain no read pairs")


def run_pear(args, stage):
    validate_raw_mates(args.raw_r1, args.raw_r2)
    prefix = stage / "pear"
    command = [args.pear, "-f", str(args.raw_r1.resolve()), "-r", str(args.raw_r2.resolve()),
               "-o", str(prefix), "-j", str(args.threads)]
    for value, flag in (
        (args.min_overlap, "-v"), (args.min_assembly_length, "-n"), (args.max_assembly_length, "-m"),
        (args.quality_threshold, "-q"), (args.min_trim_length, "-t"), (args.p_value, "-p"),
        (args.max_uncalled_base, "-u"), (args.test_method, "-g"),
    ):
        if value is not None:
            command.extend((flag, str(value)))
    log_path = stage / "pear.log"
    with log_path.open("w", encoding="utf-8") as log:
        result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        with log_path.open(encoding="utf-8", errors="replace") as log:
            last_lines = "".join(deque(log, maxlen=12)).strip()
        raise RuntimeError(f"PEAR failed with exit status {result.returncode}\n{last_lines}")
    return prefix, command


def write_rebuilt(output, r2_output, prefix):
    assembled = 0
    for record in iter_fastq(f"{prefix}.assembled.fastq"):
        write_record(output, record)
        assembled += 1
    forward = iter_fastq(f"{prefix}.unassembled.forward.fastq")
    reverse = iter_fastq(f"{prefix}.unassembled.reverse.fastq")
    unassembled = 0
    for r1, r2 in zip_longest(forward, reverse):
        if r1 is not None:
            write_record(output, r1)
        write_unassembled_r2(output, r2_output, r1, r2, "pear")
        unassembled += 1
    return assembled, unassembled


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--out-dir", type=Path, required=True, help="new per-sample input directory")
    parser.add_argument("--write-r2-only", action="store_true", help="also save a FASTQ of just recovered R2")
    modes = parser.add_subparsers(dest="mode", required=True)

    reuse = modes.add_parser("reuse", help="append R2 from the same PEAR run that created the legacy file")
    reuse.add_argument("--legacy-merged", type=Path, required=True)
    reuse.add_argument("--unassembled-forward", type=Path, required=True)
    reuse.add_argument("--unassembled-reverse", type=Path, required=True)
    reuse.add_argument("--r2-orientation", choices=("pear", "raw"), default="pear",
                       help="use 'raw' for PEAR -k output or a FASTQ in original R2 orientation")

    rebuild = modes.add_parser("rebuild", help="rerun PEAR on original R1/R2 and keep both unassembled mates")
    rebuild.add_argument("--raw-r1", type=Path, required=True)
    rebuild.add_argument("--raw-r2", type=Path, required=True)
    rebuild.add_argument("--pear", default="pear")
    rebuild.add_argument("--threads", type=int, default=4)
    rebuild.add_argument("--min-overlap", type=int)
    rebuild.add_argument("--min-assembly-length", type=int)
    rebuild.add_argument("--max-assembly-length", type=int)
    rebuild.add_argument("--quality-threshold", type=int)
    rebuild.add_argument("--min-trim-length", type=int)
    rebuild.add_argument("--p-value", type=float, choices=(.0001, .001, .01, .05, 1))
    rebuild.add_argument("--max-uncalled-base", type=float)
    rebuild.add_argument("--test-method", type=int, choices=(1, 2))
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9._@+-]+", args.sample) or args.sample in (".", ".."):
        parser.error("Invalid sample identifier")
    if args.mode == "rebuild":
        if args.threads < 1:
            parser.error("PEAR threads must be positive")
        if args.max_uncalled_base is not None and not 0 <= args.max_uncalled_base <= 1:
            parser.error("max-uncalled-base must be between 0 and 1")
    return args


def main():
    args = arguments()
    if args.out_dir.exists() or args.out_dir.is_symlink():
        raise FileExistsError(f"Use a new output directory: {args.out_dir}")
    args.out_dir.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".rna-r2-", dir=args.out_dir.parent) as work:
        stage = Path(work)
        publish = stage / "publish"
        publish.mkdir()
        command = None
        if args.mode == "rebuild":
            prefix, command = run_pear(args, stage)
            (stage / "pear.log").rename(publish / "pear.log")
            inputs = [args.raw_r1, args.raw_r2]
        else:
            inputs = [args.legacy_merged, args.unassembled_forward, args.unassembled_reverse]
        name = f"{args.sample}.r1_r2.fastq.gz"
        with ExitStack() as stack:
            out = stack.enter_context(gzip.open(publish / name, "wt", encoding="ascii"))
            r2_output = None
            if args.write_r2_only:
                r2_output = stack.enter_context(gzip.open(
                    publish / f"{args.sample}.recovered_r2.fastq.gz", "wt", encoding="ascii"
                ))
            if args.mode == "rebuild":
                assembled, unassembled = write_rebuilt(out, r2_output, prefix)
            else:
                assembled, unassembled = append_to_legacy(args, out, r2_output)
        if not assembled and not unassembled:
            raise ValueError("No assembled or unassembled reads available for analysis")
        summary = {
            "sample": args.sample,
            "mode": args.mode,
            "inputs": [str(path.resolve()) for path in inputs],
            "assembled_reads": assembled,
            "unassembled_r1_reads": unassembled,
            "recovered_r2_reads": unassembled,
            "analysis_fastq_records": assembled + 2 * unassembled,
            "analysis_fastq": str((args.out_dir / name).resolve()),
            "r2_input_orientation": args.r2_orientation if args.mode == "reuse" else "pear",
            "pear_command": command,
        }
        (publish / "input_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
        publish.rename(args.out_dir)
    print(f"[DONE] {summary['analysis_fastq']} | recovered R2 reads: {unassembled}")


if __name__ == "__main__":
    main()
