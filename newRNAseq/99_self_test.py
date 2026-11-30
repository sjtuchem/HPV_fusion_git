#!/usr/bin/env python3
"""Dependency-free tests for collapse, breakpoints, tiering and final validation."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List

from fusion_common import cigar_metrics, detect_technical_intervals, reference_boundary


HERE = Path(__file__).resolve().parent


def run(*arguments: str) -> subprocess.CompletedProcess:
    result = subprocess.run([sys.executable, *arguments], text=True, capture_output=True)
    if result.returncode:
        raise AssertionError(
            "command failed (%d): %s\nstdout:\n%s\nstderr:\n%s" %
            (result.returncode, " ".join(arguments), result.stdout, result.stderr)
        )
    return result


def write_fastq(path: Path, sequences: List[str]) -> None:
    with gzip.open(path, "wt", encoding="ascii") as handle:
        for index, sequence in enumerate(sequences, start=1):
            handle.write("@read%d\n%s\n+\n%s\n" % (index, sequence, "I" * len(sequence)))


def test_coordinates_and_technical_intervals() -> None:
    forward = cigar_metrics("30S70M", 100, False)
    reverse = cigar_metrics("30S70M", 100, True)
    assert (forward.query_start0, forward.query_end0) == (30, 100)
    assert (reverse.query_start0, reverse.query_end0) == (0, 70)
    assert reference_boundary(101, 170, False, "end") == 170
    assert reference_boundary(101, 170, True, "start") == 170
    cassette = "A" * 15 + "GTGCAAG" + "N" * 11
    assert detect_technical_intervals(cassette) == [(0, len(cassette))]


def strict_row(sequence_id: str, sample: str = "SYN") -> dict:
    row = {
        "sample": sample,
        "event_id": "EV_SYNTHETIC",
        "sequence_id": sequence_id,
        "hpv_type": "HPV16",
        "hpv_ref": "NC_001526.4",
        "hpv_ref_length": "7906",
        "hpv_breakpoint_1based": "1234",
        "hpv_strand": "+",
        "hpv_breakend_side": "right",
        "human_chr": "chr1",
        "human_breakpoint_1based": "10001",
        "human_breakpoint_start0": "10000",
        "human_breakpoint_end0": "10001",
        "human_strand": "+",
        "human_breakend_side": "left",
        "genes": "GENE1",
        "query_orientation": "HPV_THEN_HUMAN",
        "junction_gap_bases": "0",
        "hpv_match_bases": "50",
        "human_match_bases": "50",
        "hpv_technical_overlap_bases": "0",
        "human_technical_overlap_bases": "0",
        "hpv_effective_match_bases": "50",
        "human_effective_match_bases": "50",
        "hpv_mapq": "60",
        "human_mapq": "60",
        "human_nh": "1",
        "hpv_cigar": "50M50S",
        "human_cigar": "50S50M",
        "full_human_aligned_fraction": "0.500000",
        "full_human_like": "0",
        "mapping_confident": "1",
        "raw_read_count": "0",
    }
    for threshold in (20, 30, 40, 50):
        row["pass_length_%dbp" % threshold] = "1"
        row["pass_highconf_%dbp" % threshold] = "1"
    return row


def test_end_to_end_compaction(root: Path) -> None:
    merged = root / "merged.fastq.gz"
    sequence_a = "A" * 50 + "C" * 50
    sequence_b = "G" * 50 + "T" * 50
    write_fastq(merged, [sequence_a, sequence_a, sequence_b])
    work = root / "work"
    run(
        str(HERE / "01_prepare_unique_sequences.py"),
        "--sample", "SYN", "--merged-fastq", str(merged), "--out-dir", str(work),
    )
    summary = json.loads((work / "SYN.prepare_summary.json").read_text(encoding="utf-8"))
    assert summary["merged_reads"] == 3
    assert summary["unique_sequences"] == 2
    assert summary["raw_r1_r2_accessed"] is False

    metadata_path = work / "SYN.unique_sequences.tsv.gz"
    with gzip.open(metadata_path, "rt", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames is not None
        assert not any("umi" in field.lower() for field in reader.fieldnames)
        metadata = list(reader)
    assert sorted(int(row["raw_read_count"]) for row in metadata) == [1, 2]

    strict = root / "strict.tsv.gz"
    rows = [dict(strict_row(row["sequence_id"]), query_orientation="HPV->human(R)",
                 hpv_query_start0=0, hpv_query_end0=50, human_query_start0=50, human_query_end0=100,
                 hpv_junction_exact_anchor_bases=50, human_junction_exact_anchor_bases=50)
            for row in metadata]
    with gzip.open(strict, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    final = root / "final"
    run(
        str(HERE / "05_finalize_fusion_results.py"),
        "--sample", "SYN",
        "--strict-evidence", str(strict),
        "--sequence-metadata", str(metadata_path),
        "--out-dir", str(final),
        "--pipeline-version", "self-test",
    )
    validation = run(
        str(HERE / "98_validate_results.py"),
        "--sample", "SYN", "--final-dir", str(final),
    )
    report = json.loads(validation.stdout)
    assert report["status"] == "PASS"
    assert report["main_events"] == 1
    with (final / "SYN.fusion_events.final.tsv").open(newline="") as handle:
        event_reader = csv.DictReader(handle, delimiter="\t")
        assert event_reader.fieldnames is not None
        assert not any("umi" in field.lower() for field in event_reader.fieldnames)
        events = list(event_reader)
    assert events[0]["raw_reads_30bp"] == "3"
    assert events[0]["unique_sequences_30bp"] == "2"
    assert events[0]["result_tier"] == "MAIN"
    for name in ("main", "breakpoint_merged"):
        with (final / ("SYN.fusion_events." + name + ".tsv")).open(newline="") as handle:
            preview, = list(csv.DictReader(handle, delimiter="\t"))
        assert preview["junction_sequence"] == "A" * 30 + "C" * 30
        assert preview["representative_raw_reads"] == "2"
        assert preview["representative_status"] == "OBSERVED"
    assert not list(final.glob("*[Uu][Mm][Ii]*"))


def test_circular_candidates_and_breakpoints(root: Path) -> None:
    sequence = "A" * 60 + "C" * 40
    merged = root / "circular.fastq.gz"
    write_fastq(merged, [sequence, sequence])
    sample = "CIRC"
    run(str(HERE / "01_prepare_unique_sequences.py"), "--sample", sample,
        "--merged-fastq", str(merged), "--out-dir", str(root))
    sid = "SEQ_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()
    fasta = root / (sample + ".unique_sequences.fa")
    hpv_sam = root / "hpv.sam"
    hpv_sam.write_text(
        "@SQ\tSN:HPV_A\tLN:201\n"
        f"{sid}\t0\tHPV_A\t72\t60\t60M40S\t*\t0\t0\t{sequence}\t*\tMD:Z:60\tNM:i:0\tAS:i:60\n"
        "@CO\tHPV_ORIGINAL_REFERENCE\n"
        "@SQ\tSN:HPV_B\tLN:201\n"
        f"{sid}\t256\tHPV_B\t20\t0\t60M40S\t*\t0\t0\t*\t*\tMD:Z:29G30\tNM:i:1\tAS:i:55\n",
        encoding="ascii",
    )
    candidates = root / "candidates.tsv"
    queries = root / "star.fa"
    run(str(HERE / "02_select_hpv_candidates.py"), "--sam", str(hpv_sam), "--rotated-first",
        "--unique-fasta", str(fasta), "--out-alignments", str(candidates),
        "--out-star-fasta", str(queries), "--summary", str(root / "hpv.json"))
    with candidates.open(newline="") as handle:
        rows = {row["hpv_ref"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert rows["HPV_A"]["hpv_ref_end1"] == "231"
    assert rows["HPV_B"]["hpv_exact_match_bases"] == "59"
    assert queries.read_text().count(">") == 2

    human_sam = root / "human.sam"
    human_sam.write_text(
        f"{sid}|R|60|100\t0\tchr1\t10\t60\t40M\t*\t0\t0\t"
        + "C" * 40 + "\t*\tMD:Z:40\tNM:i:0\tNH:i:1\n",
        encoding="ascii",
    )
    genes = root / "genes.tab"
    genes.write_text("chr1\t0\t100\tGENE1\n", encoding="ascii")
    run(str(HERE / "03_call_and_aggregate_fusions.py"), "--sample", sample,
        "--human-sam", str(human_sam), "--hpv-alignments", str(candidates),
        "--sequence-metadata", str(root / (sample + ".unique_sequences.tsv.gz")),
        "--hpv-type-map", str(HERE / "hpv_GenBankID_fromIHPRC.csv"),
        "--gene-bed", str(genes), "--out-dir", str(root), "--audit-only")
    evidence_path = root / (sample + ".fusion_evidence.tsv.gz")
    with gzip.open(evidence_path, "rt", newline="") as handle:
        rows = {row["hpv_ref"]: row for row in csv.DictReader(handle, delimiter="\t")}
    assert rows["HPV_A"]["hpv_breakpoint_1based"] == "30"
    assert rows["HPV_A"]["hpv_reference_view"] == "rotated_origin"
    assert rows["HPV_B"]["hpv_mapq"] == "0"
    assert rows["HPV_B"]["hpv_effective_match_bases"] == "59"
    assert all(row["pass_highconf_30bp"] == "1" and row["raw_read_count"] == "2"
               for row in rows.values())


def test_sequence_id_stability() -> None:
    sequence = "ACGT" * 25
    expected = "SEQ_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()
    assert expected.startswith("SEQ_") and len(expected) == 68


def test_breakpoint_direction_union() -> None:
    from importlib import import_module
    report = import_module("06_merge_breakpoint_results").merged_report
    settings = dict(primary_threshold=30, strict_hpv_min_mapq=20, main_min_raw_reads=3,
                    main_min_unique_sequences=2, candidate_min_raw_reads=2, candidate_min_unique_sequences=1)

    def evidence(event, sid, reads, **overrides):
        row = strict_row(sid)
        row.update(event_id=event, raw_read_count=reads, hpv_breakend_side="ref_end",
                   human_breakend_side="ref_start")
        row.update(overrides)
        return row

    rows = [
        evidence("A", "s1", 2),
        evidence("B", "s1", 2, hpv_strand="-", human_strand="-", query_orientation="human(L)->HPV", hpv_mapq=255),
        evidence("B", "s2", 1, hpv_strand="-", human_strand="-", query_orientation="human(L)->HPV", hpv_mapq=255),
        evidence("C", "s3", 4, hpv_breakend_side="ref_start"),
        evidence("D", "s4", 2, hpv_ref="OTHER", pass_highconf_30bp=0, pass_highconf_40bp=0, pass_highconf_50bp=0),
    ]
    merged, _ = report(rows, [20, 30, 40, 50], settings)
    main, separate, below = merged
    assert (main["member_event_ids"], main["raw_reads_30bp"], main["unique_sequences_30bp"]) == ("A;B", 3, 2)
    assert main["raw_reads_hpv_mapq_strict_30bp"] == 2 and main["direction_count"] == 2
    assert separate["member_event_ids"] == "C"
    assert below["result_tier"] == "BELOW_PRIMARY" and below["result_tier_20bp"] == "CANDIDATE"


def test_junction_display() -> None:
    from junction_display import select_representatives
    from fusion_common import revcomp
    sequence = "AC" * 20 + "GT" + "CA" * 20
    row = dict(event_id="E", sequence_id="S", query_orientation="human(L)->HPV",
               hpv_query_start0=42, hpv_query_end0=82, human_query_start0=0, human_query_end0=40,
               junction_gap_bases=2, pass_highconf_30bp=1, raw_read_count=3)
    sequences = {"S": {"sequence": sequence}}
    normal = select_representatives([row], sequences, lambda r: r["event_id"], 30, "pass_highconf_30bp")["E"]
    merged = select_representatives([row], sequences, lambda r: r["event_id"], 30,
                                    "pass_highconf_30bp", hpv_first=True)["E"]
    assert normal["junction_sequence"] == sequence[10:72]
    assert (normal["junction_left_arm"], normal["junction_gap_sequence"]) == ("HUMAN", "GT")
    assert merged["junction_sequence"] == revcomp(normal["junction_sequence"])
    assert (merged["junction_left_arm"], merged["junction_gap_sequence"]) == ("HPV", "AC")
    assert merged["junction_display_reverse_complemented"] == 1
    assert normal["representative_raw_reads"] == merged["representative_raw_reads"] == 3


def main() -> None:
    test_junction_display()
    test_breakpoint_direction_union()
    test_coordinates_and_technical_intervals()
    test_sequence_id_stability()
    with tempfile.TemporaryDirectory(prefix="hpv_fusion_v5_selftest_") as temporary:
        test_end_to_end_compaction(Path(temporary))
        test_circular_candidates_and_breakpoints(Path(temporary))
    print("[PASS] merged-only collapse, circular coordinates, exact matches, multimapping and read tiers")


if __name__ == "__main__":
    main()
