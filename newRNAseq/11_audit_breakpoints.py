#!/usr/bin/env python3
"""Report reference-equivalent shifts across exact zero-gap junction microhomology."""

import argparse
import csv
import subprocess
import tempfile
from importlib import import_module
from pathlib import Path

from fusion_common import iter_fasta, revcomp

records = import_module("06_merge_breakpoint_results").records


def equivalents(query, cut, left, right, max_left, max_right):
    """Functions left/right address reference bases relative to their junction bases."""
    def matches(query_position, a, b):
        return (0 <= query_position < len(query) and query[query_position] in "ACGT"
                and query[query_position] == a == b)

    lo = hi = 0
    for i in range(1, max_left + 1):
        if not matches(cut - i, left(1 - i), right(-i)):
            break
        lo = -i
    for i in range(1, max_right + 1):
        if not matches(cut + i - 1, left(i), right(i - 1)):
            break
        hi = i
    return lo, hi, query[cut + lo:cut + hi]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--hpv-reference", type=Path, required=True, help="Unpadded coordinate reference")
    parser.add_argument("--human-reference", type=Path, required=True, help="Human FASTA with existing faidx index")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threshold", type=int, default=30)
    parser.add_argument("--window", type=int, default=15)
    parser.add_argument("--circular", action="store_true")
    args = parser.parse_args()
    if not 1 <= args.window <= 100:
        parser.error("Window must be between 1 and 100")
    index = Path(str(args.human_reference) + ".fai")
    if not index.is_file():
        parser.error("Supply the existing human FASTA .fai")
    lengths = {}
    with index.open() as handle:
        for line in handle:
            name, length, *_ = line.split("\t")
            lengths[name] = int(length)
    rows = [row for row in records(args.evidence)
            if row.get("pass_highconf_%dbp" % args.threshold) == "1"]
    needed = {row["sequence_id"] for row in rows}
    seqs = {row["sequence_id"]: row["sequence"] for row in records(args.metadata) if row["sequence_id"] in needed}
    virus = dict(iter_fasta(str(args.hpv_reference)))
    windows = {}
    for row in rows:
        chrom = row["human_chr"]
        pos = int(row["human_breakpoint_1based"])
        if chrom not in lengths or not 1 <= pos <= lengths[chrom]:
            raise ValueError("Human reference does not match the breakpoint coordinates: " + chrom)
        lo, hi = max(1, pos - args.window), min(lengths[chrom], pos + args.window)
        windows[chrom, pos] = (f"{chrom}:{lo}-{hi}", lo)
        accession = row["hpv_ref"]
        if accession not in virus or len(virus[accession]) != int(row["hpv_ref_length"]):
            raise ValueError("HPV accession or length differs from the candidate reference: " + accession)
    human = {}
    if windows:
        with tempfile.TemporaryDirectory(prefix="breakpoint-", dir=args.output.parent) as folder:
            tmp = Path(folder)
            names = tmp / "regions.txt"
            names.write_text("\n".join(sorted({key for key, _ in windows.values()})) + "\n")
            extracted = tmp / "windows.fa"
            with extracted.open("w") as handle:
                subprocess.run(["samtools", "faidx", "-r", str(names), str(args.human_reference)],
                               stdout=handle, check=True)
            human = dict(iter_fasta(str(extracted)))
    fields = ("event_id", "sequence_id", "junction_gap_bases", "junction_gap_sequence", "microhomology_bases",
              "microhomology_sequence", "original_hpv_breakpoint", "original_human_breakpoint",
              "refined_hpv_breakpoint", "refined_human_breakpoint", "breakpoint_shift",
              "equivalent_breakpoint_positions", "status")
    with args.output.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        for row in rows:
            hpv, hum = int(row["hpv_breakpoint_1based"]), int(row["human_breakpoint_1based"])
            vp = virus[row["hpv_ref"]]
            region, base1 = windows[row["human_chr"], hum]
            hp = human[region]
            hv_sign = 1 if row["hpv_strand"] == "+" else -1
            hm_sign = 1 if row["human_strand"] == "+" else -1

            def coordinate(pos):
                return (pos - 1) % len(vp) + 1 if args.circular else pos

            def at(seq, offset, sign):
                if not 0 <= offset < len(seq):
                    return ""
                return seq[offset] if sign == 1 else revcomp(seq[offset])

            def viral(offset):
                return at(vp, coordinate(hpv + hv_sign * offset) - 1, hv_sign)

            def host(offset):
                return at(hp, hum + hm_sign * offset - base1, hm_sign)

            gap = int(row["junction_gap_bases"])
            options, sequence, status = f"{hpv}:{hum}", "", "NONZERO_GAP_UNRESOLVED"
            if gap == 0:
                left = "hpv" if row["query_orientation"] == "HPV->human(R)" else "human"
                right = "human" if left == "hpv" else "hpv"
                funcs = {"hpv": viral, "human": host}
                anchors = {side: int(row[side + "_junction_exact_anchor_bases"] or 0) for side in funcs}
                lo, hi, sequence = equivalents(
                    seqs[row["sequence_id"]], int(row[left + "_query_end0"]), funcs[left], funcs[right],
                    min(args.window, anchors[left]), min(args.window, anchors[right]),
                )
                status = "EQUIVALENT_SHIFTS" if sequence else "NO_EXACT_LOCAL_SHIFT"
                options = ";".join(f"{coordinate(hpv + hv_sign * j)}:{hum + hm_sign * j}" for j in range(lo, hi + 1))
            writer.writerow((row["event_id"], row["sequence_id"], gap, row.get("junction_gap_sequence", ""),
                             len(sequence), sequence, hpv, hum, hpv, hum, 0, options, status))


if __name__ == "__main__":
    main()
