#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build 2.HPV-target-compatible paired FASTQ + provenance directly from 1.OTR PEAR outputs.

For each tube (A and B), verifies PEAR unassembled forward/reverse orientation against the
corresponding raw R1/R2 FASTQ, filters assembled / unassembled R1 / unassembled R2 through
fastp with identical single-end parameters, orients R2 into the R1 strand direction, and
writes atomically to <out-dir>:
  - <sample>.paired.fastq.gz         (@<cluster>|HPVF|<tube>|<assembled|R1|R2>)
  - <sample>.paired_provenance.tsv.gz
  - <sample>.paired_qc.json
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from collections import Counter
from contextlib import closing
from itertools import zip_longest
from pathlib import Path
from typing import Dict, Iterator, List, Tuple


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def normalize_read_id(header: str) -> str:
    read_id = header.strip().split()[0]
    if read_id.startswith("@"):
        read_id = read_id[1:]
    return re.sub(r"/[12]$", "", read_id)


def iter_fastq(path: Path) -> Iterator[Tuple[str, str, str]]:
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="ascii", errors="strict") as handle:
        rec_no = 0
        while True:
            header = handle.readline()
            if not header:
                break
            rec_no += 1
            seq = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            qual = handle.readline().rstrip("\r\n")
            if not seq or not plus or not qual:
                raise ValueError(f"Incomplete FASTQ record {rec_no} in {path}")
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"Malformed FASTQ record {rec_no} in {path}")
            if len(seq) != len(qual):
                raise ValueError(f"Sequence/quality length mismatch at record {rec_no} in {path}")
            yield normalize_read_id(header), seq.upper(), qual


def validate_mates(left_path: Path, right_path: Path) -> Iterator[Tuple[Tuple[str, str, str], Tuple[str, str, str]]]:
    for left, right in zip_longest(iter_fastq(left_path), iter_fastq(right_path)):
        if left is None or right is None or left[0] != right[0]:
            raise ValueError(f"Unsynchronized mate IDs: {left_path} / {right_path}")
        yield left, right


def pear_files(prefix: Path) -> List[Path]:
    files: List[Path] = []
    for name in ("assembled", "unassembled.forward", "unassembled.reverse"):
        base = f"{prefix}.{name}.fastq"
        matches = [Path(p) for p in (base, base + ".gz") if Path(p).is_file()]
        if len(matches) != 1:
            raise FileNotFoundError(f"Expected exactly one PEAR file for {base} (found {len(matches)})")
        files.append(matches[0])
    return files


def matches_raw(observed: Tuple[str, str, str], sequence: str, quality: str) -> bool:
    bases, scores = observed[1], observed[2]
    offset = sequence.find(bases)
    while offset >= 0:
        segment = quality[offset:offset + len(bases)]
        # PEAR can cap Phred33 quality at Q40 ('I').
        capped = "".join(min(ch, "I") for ch in segment)
        if scores in (segment, capped):
            return True
        offset = sequence.find(bases, offset + 1)
    return False


def verify_reused_mates(r1: Path, r2: Path, forward: Path, reverse: Path) -> Tuple[int, int, bool]:
    """Verify ordered PEAR unassembled mates against raw R1/R2 and detect R2 orientation."""
    unmerged = iter(validate_mates(forward, reverse))
    pair = next(unmerged, None)
    directions = {False, True}
    raw_count = 0
    matched = 0
    for left, right in validate_mates(r1, r2):
        raw_count += 1
        if pair is None or left[0] != pair[0][0]:
            continue
        if not matches_raw(pair[0], left[1], left[2]):
            raise ValueError(f"PEAR forward sequence/quality disagrees with raw R1: {left[0]}")
        directions &= {
            value
            for value, seq, qual in (
                (False, right[1], right[2]),
                (True, revcomp(right[1]), right[2][::-1]),
            )
            if matches_raw(pair[1], seq, qual)
        }
        if not directions:
            raise ValueError(f"Inconsistent PEAR reverse sequence/quality at {right[0]}")
        matched += 1
        pair = next(unmerged, None)
    if pair is not None:
        raise ValueError("PEAR unassembled IDs are missing from or out of order in the raw input")
    if matched and len(directions) != 1:
        raise ValueError("Could not determine PEAR reverse orientation")
    return raw_count, matched, matched > 0 and (True in directions)


def orient_r2(sequence: str, quality: str, already_oriented: bool) -> Tuple[str, str]:
    return (sequence, quality) if already_oriented else (revcomp(sequence), quality[::-1])


def run_fastp(
    fastp_bin: str,
    src_path: Path,
    tmp_dir: Path,
    report_dir: Path,
    name: str,
    threads: int,
    q_phred: int,
    unqual_pct: int,
    len_req: int,
    len_lim: int,
) -> Path:
    out_path = tmp_dir / f"{name}.qc.fastq"
    if src_path.stat().st_size == 0:
        out_path.touch()
        return out_path
    # Check if gzipped input is empty (0 records) before invoking fastp to avoid empty-input issues.
    try:
        next(iter_fastq(src_path))
    except StopIteration:
        out_path.touch()
        return out_path
    report_dir.mkdir(parents=True, exist_ok=True)
    html_path = report_dir / f"{name}_fastp.html"
    json_path = report_dir / f"{name}_fastp.json"
    log_path = report_dir / f"{name}_fastp.log"
    cmd = [
        fastp_bin,
        "-i", str(src_path),
        "-o", str(out_path),
        "-w", str(min(threads, 16)),
        "--qualified_quality_phred", str(q_phred),
        "--unqualified_percent_limit", str(unqual_pct),
        "--length_required", str(len_req),
        "--length_limit", str(len_lim),
        "--disable_adapter_trimming",
        "-h", str(html_path),
        "-j", str(json_path),
    ]
    with log_path.open("w", encoding="utf-8") as log_fh:
        subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT, check=True)
    return out_path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", required=True)
    p.add_argument("--raw-pair", nargs=3, action="append", required=True, metavar=("TUBE", "R1", "R2"))
    p.add_argument("--pear-prefix", nargs=2, action="append", required=True, metavar=("TUBE", "PREFIX"))
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--fastp", default="fastp")
    p.add_argument("--qualified-quality-phred", type=int, default=20)
    p.add_argument("--unqualified-percent-limit", type=int, default=20)
    p.add_argument("--length-required", type=int, default=30)
    p.add_argument("--length-limit", type=int, default=604)
    p.add_argument("--force", action="store_true")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    tubes = [tube for tube, _, _ in args.raw_pair]
    if args.threads < 1 or len(set(tubes)) != len(tubes) or set(tubes) - {"A", "B"}:
        raise ValueError("Specify positive threads and each raw tube A/B at most once")
    if args.sample in {"", ".", ".."} or "/" in args.sample:
        raise ValueError(f"Unsafe sample name: {args.sample}")

    pear_map = dict(args.pear_prefix)
    if len(pear_map) != len(args.pear_prefix) or set(pear_map) != set(tubes):
        raise ValueError("--pear-prefix tubes must match --raw-pair tubes exactly")
    reused_files = {tube: pear_files(Path(prefix)) for tube, prefix in pear_map.items()}

    out_dir = args.out_dir
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    final_fastq = out_dir / f"{args.sample}.paired.fastq.gz"
    final_prov = out_dir / f"{args.sample}.paired_provenance.tsv.gz"
    final_qc = out_dir / f"{args.sample}.paired_qc.json"

    def file_sig(path: Path) -> Dict[str, object]:
        resolved = path.resolve()
        st = resolved.stat()
        return {"path": str(resolved), "size": st.st_size, "mtime_ns": st.st_mtime_ns}

    fastp_params = {
        "qualified_quality_phred": args.qualified_quality_phred,
        "unqualified_percent_limit": args.unqualified_percent_limit,
        "length_required": args.length_required,
        "length_limit": args.length_limit,
        "disable_adapter_trimming": True,
    }
    input_signature = {
        "sample": args.sample,
        "raw_pairs": {
            tube: {"r1": file_sig(Path(r1_str)), "r2": file_sig(Path(r2_str))}
            for tube, r1_str, r2_str in sorted(args.raw_pair)
        },
        "pear_files": {
            tube: [file_sig(p) for p in reused_files[tube]]
            for tube in sorted(reused_files)
        },
        "fastp_params": fastp_params,
    }

    if (
        not args.force
        and final_fastq.is_file() and final_fastq.stat().st_size > 0
        and final_prov.is_file() and final_prov.stat().st_size > 0
        and final_qc.is_file() and final_qc.stat().st_size > 0
    ):
        try:
            old_qc = json.loads(final_qc.read_text(encoding="utf-8"))
        except Exception as exc:
            raise ValueError(f"Corrupt existing paired_qc.json for {args.sample}: {final_qc}") from exc
        if "input_signature" in old_qc:
            if old_qc["input_signature"] == input_signature:
                print(f"[SKIP] Paired input already exists and input signature matches: {final_fastq}")
                return 0
            raise ValueError(
                f"Existing paired input for {args.sample} was created from different raw FASTQs, PEAR files, or fastp params: {final_fastq}. "
                f"Use a new RESULT_DIR or rerun intentionally with FORCE_RERUN_PAIRED=1."
            )
        # Legacy paired_qc.json without input_signature: verify PEAR file paths & fastp_params
        legacy_ok = (
            old_qc.get("fastp_params") == fastp_params
            and set(old_qc.get("tubes", {}).keys()) == set(reused_files.keys())
            and all(
                old_qc["tubes"][t].get("pear_input_files") == [str(p.resolve()) for p in reused_files[t]]
                for t in reused_files
            )
        )
        if legacy_ok:
            print(f"[SKIP] Paired input already exists (legacy signature matched): {final_fastq}")
            return 0
        raise ValueError(
            f"Existing legacy paired input for {args.sample} does not match current PEAR/fastp inputs: {final_fastq}. "
            f"Use a new RESULT_DIR or rerun intentionally with FORCE_RERUN_PAIRED=1."
        )

    stage_dir = Path(tempfile.mkdtemp(prefix=f".{args.sample}.paired_stage.", dir=out_dir.parent))
    try:
        publish = stage_dir / "publish"
        publish.mkdir()
        report_dir = publish / "fastp_reports"
        # Preserve per-tube fastp QC FASTQs and fragment sqlite inside <sample>.paired_input/work/
        tmp_work = publish / "work"
        tmp_work.mkdir()

        out_fastq = publish / f"{args.sample}.paired.fastq.gz"
        out_prov = publish / f"{args.sample}.paired_provenance.tsv.gz"
        out_qc = publish / f"{args.sample}.paired_qc.json"

        counts: Dict[str, Dict[str, object]] = {}
        fields = (
            "sample", "tube", "original_read_id", "fragment_id", "read_id", "mate_source",
            "sequence_id", "original_query_orientation", "analysis_query_orientation",
            "reverse_complement_applied", "inferred_rna_orientation", "rna_orientation_confidence",
        )
        with closing(sqlite3.connect(str(tmp_work / "qc_fragments.sqlite"))) as db, \
                gzip.open(out_fastq, "wt", encoding="ascii") as fastq_fh, \
                gzip.open(out_prov, "wt", encoding="utf-8", newline="") as prov_fh:
            db.execute("PRAGMA journal_mode=OFF")
            db.execute("PRAGMA synchronous=OFF")
            db.execute(
                "CREATE TABLE ends(tube TEXT, cluster TEXT, source TEXT, PRIMARY KEY(tube, cluster, source)) WITHOUT ROWID"
            )
            writer = csv.writer(prov_fh, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)

            for tube, r1_str, r2_str in args.raw_pair:
                r1_path, r2_path = Path(r1_str), Path(r2_str)
                assembled, r1_unmerged, r2_unmerged = reused_files[tube]
                raw_count, unmerged_count, already_oriented = verify_reused_mates(
                    r1_path, r2_path, r1_unmerged, r2_unmerged
                )
                stats: Dict[str, object] = {
                    "pear_reused": True,
                    "pear_input_files": [str(p.resolve()) for p in reused_files[tube]],
                    "raw_pairs": raw_count,
                    "unassembled_pairs": unmerged_count,
                    "pear_already_orients_r2": already_oriented,
                }
                counts[tube] = stats
                for source, path in (("assembled", assembled), ("R1", r1_unmerged), ("R2", r2_unmerged)):
                    before_cnt = sum(1 for _ in iter_fastq(path))
                    stats[f"{source}_before_qc"] = before_cnt
                    qc_path = run_fastp(
                        args.fastp, path, tmp_work, report_dir, f"{args.sample}_{tube}_{source}",
                        args.threads, args.qualified_quality_phred, args.unqualified_percent_limit,
                        args.length_required, args.length_limit,
                    )
                    after_cnt = 0
                    for cluster, seq, qual in iter_fastq(qc_path):
                        if source == "R2":
                            seq, qual = orient_r2(seq, qual, already_oriented)
                        rid = f"{cluster}|HPVF|{tube}|{source}"
                        fragment = hashlib.sha256("\t".join((args.sample, tube, cluster)).encode("utf-8")).hexdigest()
                        sid = "SEQ_" + hashlib.sha256(seq.encode("ascii")).hexdigest()
                        fastq_fh.write(f"@{rid}\n{seq}\n+\n{qual}\n")
                        writer.writerow((
                            args.sample, tube, cluster, fragment, rid, source, sid,
                            "R2" if source == "R2" else "R1", "R1", int(source == "R2"),
                            "unknown", "unknown",
                        ))
                        db.execute("INSERT INTO ends VALUES (?, ?, ?)", (tube, cluster, source))
                        after_cnt += 1
                    stats[f"{source}_qc"] = after_cnt

                stats["qc_fragments"] = db.execute(
                    "SELECT count(DISTINCT cluster) FROM ends WHERE tube=?", (tube,)
                ).fetchone()[0]
                conflict = db.execute(
                    "SELECT 1 FROM ends WHERE tube=? GROUP BY cluster "
                    "HAVING count(*) > 1 AND max(source='assembled') = 1 LIMIT 1",
                    (tube,),
                ).fetchone()
                if conflict:
                    raise ValueError(f"Tube {tube}: cluster represented by both assembled and unassembled ends")
                db.commit()

        qc_summary = {
            "sample": args.sample,
            "input_signature": input_signature,
            "fastp_params": fastp_params,
            "tubes": counts,
        }
        out_qc.write_text(json.dumps(qc_summary, sort_keys=True, indent=2) + "\n", encoding="utf-8")

        if out_dir.exists() or out_dir.is_symlink():
            shutil.rmtree(out_dir)
        publish.rename(out_dir)
        print(f"[DONE] Paired input built: {final_fastq}")
    finally:
        if stage_dir.exists():
            shutil.rmtree(stage_dir, ignore_errors=True)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        raise
