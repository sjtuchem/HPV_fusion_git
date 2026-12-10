#!/usr/bin/env python3
"""Prepare QC-passing PEAR fragments plus per-end provenance for paired experiments."""

import argparse
import csv
import gzip
import hashlib
import json
import random
import sqlite3
import subprocess
import tempfile
from collections import Counter
from contextlib import closing
from itertools import zip_longest
from pathlib import Path

from fusion_common import iter_fastq, revcomp


def write_record(handle, record):
    handle.write("@%s\n%s\n+\n%s\n" % record)


def orient_r2(sequence, quality, already_oriented):
    return (sequence, quality) if already_oriented else (revcomp(sequence), quality[::-1])


def validate_mates(left_path, right_path):
    for left, right in zip_longest(iter_fastq(str(left_path)), iter_fastq(str(right_path))):
        if left is None or right is None or left[0] != right[0]:
            raise ValueError("Unsynchronized mate IDs: %s / %s" % (left_path, right_path))
        yield left, right


def run_pear(pear, r1, r2, prefix, threads, log):
    with log.open("w") as handle:
        subprocess.run([pear, "-f", str(r1), "-r", str(r2), "-o", str(prefix),
                        "-v", "30", "-m", "604", "-n", "30", "-q", "20",
                        "-t", "30", "-u", "0.01", "-j", str(threads)],
                       stdout=handle, stderr=subprocess.STDOUT, check=True)


def probe_pear(pear, tmp):
    rng = random.Random(513)
    sequence = lambda n: "".join(rng.choices("ACGT", k=n))
    assembly = sequence(110)
    left, right = sequence(80), sequence(80)
    q = "BCDEFGHI" * 10
    r1, r2 = tmp / "probe.R1.fq", tmp / "probe.R2.fq"
    for path, reads in ((r1, (assembly[:80], left)), (r2, (revcomp(assembly[-80:]), right))):
        with path.open("w") as handle:
            for name, bases in zip(("assembled", "unmerged"), reads):
                write_record(handle, (name, bases, q))
    prefix = tmp / "probe"
    run_pear(pear, r1, r2, prefix, 1, tmp / "probe.log")
    assembled, = iter_fastq(str(prefix) + ".assembled.fastq")
    unmerged_left, unmerged_right = next(validate_mates(str(prefix) + ".unassembled.forward.fastq",
                                                       str(prefix) + ".unassembled.reverse.fastq"))
    if assembled[:2] != ("assembled", assembly) or unmerged_left != ("unmerged", left, q):
        raise ValueError("PEAR is not producing assembled/R1 in the expected direction")
    if unmerged_right == ("unmerged", revcomp(right), q[::-1]):
        return True
    if unmerged_right == ("unmerged", right, q):
        return False
    raise ValueError("Unable to verify PEAR reverse output sequence and quality directions")


def pear_files(prefix):
    files = []
    for name in ("assembled", "unassembled.forward", "unassembled.reverse"):
        base = str(prefix) + "." + name + ".fastq"
        matches = [Path(path) for path in (base, base + ".gz") if Path(path).is_file()]
        if len(matches) != 1:
            raise ValueError("Expected exactly one PEAR file for " + base)
        files.append(matches[0])
    return files


def matches_raw(observed, sequence, quality):
    bases, scores = observed[1:]
    offset = sequence.find(bases)
    while offset >= 0:
        segment = quality[offset:offset + len(bases)]
        # PEAR can cap Phred33 quality at Q40.
        capped = "".join(min(char, "I") for char in segment)
        if scores in (segment, capped):
            return True
        offset = sequence.find(bases, offset + 1)
    return False


def verify_reused_mates(r1, r2, forward, reverse):
    """Check ordered PEAR mate records against the supplied raw input."""
    unmerged = iter(validate_mates(forward, reverse))
    pair = next(unmerged, None)
    directions = {False, True}
    raw_count = matched = 0
    for left, right in validate_mates(r1, r2):
        raw_count += 1
        if pair is None or left[0] != pair[0][0]:
            continue
        if not matches_raw(pair[0], *left[1:]):
            raise ValueError("PEAR forward sequence/quality disagrees with raw R1: " + left[0])
        directions &= {value for value, seq, qual in (
            (False, right[1], right[2]), (True, revcomp(right[1]), right[2][::-1]),
        ) if matches_raw(pair[1], seq, qual)}
        if not directions:
            raise ValueError("Inconsistent PEAR reverse sequence/quality at " + right[0])
        matched += 1
        pair = next(unmerged, None)
    if pair is not None:
        raise ValueError("PEAR unassembled IDs are missing from or out of order in the raw input")
    if matched and len(directions) != 1:
        raise ValueError("Could not determine PEAR reverse orientation")
    return raw_count, matched, matched > 0 and True in directions


def qc(fastp, path, tmp, name, threads):
    out = tmp / (name + ".qc.fastq")
    if path.stat().st_size == 0:
        out.touch()
        return out
    subprocess.run([fastp, "-i", str(path), "-o", str(out), "-w", str(min(threads, 16)),
                    "--qualified_quality_phred", "20", "--unqualified_percent_limit", "20",
                    "--length_required", "30", "--length_limit", "604", "--disable_adapter_trimming",
                    "--html", str(tmp / (name + ".html")), "--json", str(tmp / (name + ".json"))], check=True)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--raw-pair", nargs=3, action="append", required=True, metavar=("TUBE", "R1", "R2"))
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--pear-prefix", nargs=2, action="append", default=[], metavar=("TUBE", "PREFIX"),
                        help="Reuse existing assembled, unassembled.forward and unassembled.reverse FASTQ files")
    parser.add_argument("--pear", default="pear")
    parser.add_argument("--fastp", default="fastp")
    args = parser.parse_args()
    tubes = [tube for tube, _, _ in args.raw_pair]
    if args.threads < 1 or len(set(tubes)) != len(tubes) or set(tubes) - {"A", "B"}:
        parser.error("Specify a positive thread count and each raw tube A/B at most once")
    if args.sample in {"", ".", ".."} or "/" in args.sample:
        parser.error("Unsafe sample name")
    reuse = dict(args.pear_prefix)
    if len(reuse) != len(args.pear_prefix) or reuse.keys() - set(tubes):
        parser.error("--pear-prefix must identify a supplied raw tube at most once")
    reused_files = {tube: pear_files(prefix) for tube, prefix in reuse.items()}
    args.out_dir.mkdir(parents=True, exist_ok=False)
    output = args.out_dir / (args.sample + ".paired.fastq.gz")
    provenance = args.out_dir / (args.sample + ".paired_provenance.tsv.gz")
    counts = {}
    with tempfile.TemporaryDirectory(prefix="pear-", dir=args.out_dir) as folder:
        tmp = Path(folder)
        new_pear_orientation = probe_pear(args.pear, tmp) if set(tubes) - reuse.keys() else None
        with closing(sqlite3.connect(str(tmp / "qc_fragments.sqlite"))) as db, \
                gzip.open(output, "wt") as fastq, gzip.open(provenance, "wt", newline="") as table:
            db.execute("CREATE TABLE ends(tube TEXT, cluster TEXT, source TEXT, PRIMARY KEY(tube,cluster,source)) WITHOUT ROWID")
            fields = ("sample", "tube", "original_read_id", "fragment_id", "read_id", "mate_source",
                      "sequence_id", "original_query_orientation", "analysis_query_orientation",
                      "reverse_complement_applied", "inferred_rna_orientation", "rna_orientation_confidence")
            writer = csv.writer(table, delimiter="\t")
            writer.writerow(fields)
            for tube, r1, r2 in args.raw_pair:
                stats = Counter()
                counts[tube] = stats
                if tube in reused_files:
                    assembled, r1_unmerged, r2_unmerged = reused_files[tube]
                    raw_count, unmerged_count, oriented = verify_reused_mates(r1, r2, r1_unmerged, r2_unmerged)
                    stats["pear_reused"] = True
                    stats["pear_input_files"] = [str(path.resolve()) for path in reused_files[tube]]
                else:
                    raw_count = sum(1 for _ in validate_mates(r1, r2))
                    prefix = tmp / tube
                    run_pear(args.pear, r1, r2, prefix, args.threads, args.out_dir / (tube + ".pear.log"))
                    assembled, r1_unmerged, r2_unmerged = pear_files(prefix)
                    unmerged_count = sum(1 for _ in validate_mates(r1_unmerged, r2_unmerged))
                    oriented = new_pear_orientation
                stats["raw_pairs"] = raw_count
                stats["unassembled_pairs"] = unmerged_count
                stats["pear_already_orients_r2"] = oriented
                for source, path in (("assembled", assembled), ("R1", r1_unmerged), ("R2", r2_unmerged)):
                    stats[source + "_before_qc"] = sum(1 for _ in iter_fastq(str(path)))
                    for cluster, seq, quality in iter_fastq(str(qc(args.fastp, path, tmp, tube + "_" + source, args.threads))):
                        if source == "R2":
                            seq, quality = orient_r2(seq, quality, oriented)
                        rid = "%s|HPVF|%s|%s" % (cluster, tube, source)
                        fragment = hashlib.sha256("\t".join((args.sample, tube, cluster)).encode()).hexdigest()
                        sid = "SEQ_" + hashlib.sha256(seq.encode("ascii")).hexdigest()
                        write_record(fastq, (rid, seq, quality))
                        writer.writerow((args.sample, tube, cluster, fragment, rid, source, sid,
                                         "R2" if source == "R2" else "R1", "R1", int(source == "R2"),
                                         "unknown", "unknown"))
                        db.execute("INSERT INTO ends VALUES (?,?,?)", (tube, cluster, source))
                        stats[source + "_qc"] += 1
                stats["qc_fragments"] = db.execute(
                    "SELECT count(DISTINCT cluster) FROM ends WHERE tube=?", (tube,)
                ).fetchone()[0]
                if db.execute("SELECT 1 FROM ends WHERE tube=? GROUP BY cluster "
                              "HAVING count(*)>1 AND max(source='assembled')=1 LIMIT 1", (tube,)).fetchone():
                    raise ValueError("Found a cluster represented by both assembled and unassembled ends")
                db.commit()
    (args.out_dir / (args.sample + ".paired_qc.json")).write_text(json.dumps(
        {"sample": args.sample, "pear_already_orients_r2": new_pear_orientation, "tubes": counts},
        sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
