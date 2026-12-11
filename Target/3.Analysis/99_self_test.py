#!/usr/bin/env python3
"""Self-test for Target/3.Analysis (Target-only, zero RNA-seq dependency)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent


def write_tsv(path: Path, fields, rows, gz: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if gz else open
    mode = "wt" if gz else "w"
    with opener(path, mode, encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def seq_id(seq: str) -> str:
    return "SEQ_" + hashlib.sha256(seq.encode("ascii")).hexdigest()


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        target_root = root / "target_run"
        sample = "CellPatient6"
        sdir = target_root / sample
        for sub in ("final", "work", "hpv16_226", "logs"):
            (sdir / sub).mkdir(parents=True)

        hpv1 = "ACGTTGCATC" * 5
        hum1 = "GCTAGCTTAC" * 5
        seq1 = hpv1 + hum1
        sid1 = seq_id(seq1)

        hpv2 = "GATTACAGAT" * 5
        hum2 = "CTAGTCAGTC" * 5
        seq2 = hpv2 + hum2
        sid2 = seq_id(seq2)

        prov = root / f"{sample}.paired_provenance.tsv.gz"
        write_tsv(
            prov,
            ("sample", "tube", "original_read_id", "fragment_id", "read_id", "mate_source", "sequence_id"),
            [
                {"sample": sample, "tube": "A", "original_read_id": "c1", "fragment_id": "F1", "read_id": "c1|HPVF|A|R1", "mate_source": "R1", "sequence_id": sid1},
                {"sample": sample, "tube": "A", "original_read_id": "c1", "fragment_id": "F1", "read_id": "c1|HPVF|A|R2", "mate_source": "R2", "sequence_id": sid1},
                {"sample": sample, "tube": "A", "original_read_id": "c2", "fragment_id": "F2", "read_id": "c2|HPVF|A|assembled", "mate_source": "assembled", "sequence_id": sid1},
                {"sample": sample, "tube": "B", "original_read_id": "c3", "fragment_id": "F3", "read_id": "c3|HPVF|B|assembled", "mate_source": "assembled", "sequence_id": sid1},
                # seq2 has 4 read-ends from only 2 fragments -> must be filtered out of Target.MAIN.tsv
                {"sample": sample, "tube": "A", "original_read_id": "c4", "fragment_id": "F4", "read_id": "c4|HPVF|A|R1", "mate_source": "R1", "sequence_id": sid2},
                {"sample": sample, "tube": "A", "original_read_id": "c4", "fragment_id": "F4", "read_id": "c4|HPVF|A|R2", "mate_source": "R2", "sequence_id": sid2},
                {"sample": sample, "tube": "B", "original_read_id": "c5", "fragment_id": "F5", "read_id": "c5|HPVF|B|R1", "mate_source": "R1", "sequence_id": sid2},
                {"sample": sample, "tube": "B", "original_read_id": "c5", "fragment_id": "F5", "read_id": "c5|HPVF|B|R2", "mate_source": "R2", "sequence_id": sid2},
            ],
            gz=True,
        )
        (sdir / "logs" / f"{sample}.run_manifest.json").write_text(
            json.dumps({"sample": sample, "inputs": {"paired_provenance": {"path": str(prov)}}}), encoding="utf-8"
        )
        q_hi = "35,35,35,35,35,35,35,35"
        write_tsv(
            sdir / "work" / f"{sample}.unique_sequences.tsv.gz",
            ("sequence_id", "umi_quality_profiles"),
            [
                {"sequence_id": sid1, "umi_quality_profiles": json.dumps([
                    ["A", "F1", "AAAAAAAA", "PASS", q_hi], ["A", "F2", "AAAAAAAA", "PASS", q_hi], ["B", "F3", "CCCCCCCC", "PASS", q_hi],
                ])},
                {"sequence_id": sid2, "umi_quality_profiles": json.dumps([
                    ["A", "F4", "TTTTTTTT", "PASS", q_hi], ["B", "F5", "GGGGGGGG", "PASS", q_hi],
                ])},
            ],
            gz=True,
        )
        ev_fields = (
            "sample", "event_id", "hpv_type", "hpv_ref", "hpv_ref_length", "hpv_breakpoint_1based",
            "hpv_breakend_side", "human_chr", "human_breakpoint_1based", "human_breakend_side", "genes",
            "raw_reads_30bp", "raw_reads_40bp", "raw_reads_50bp",
            "unique_sequences_30bp", "unique_sequences_40bp", "unique_sequences_50bp",
            "unique_umi_families_30bp", "unique_umi_families_40bp", "unique_umi_families_50bp",
            "corrected_umi_families_30bp", "corrected_umi_families_40bp", "corrected_umi_families_50bp",
        )
        write_tsv(sdir / "final" / f"{sample}.fusion_events.final.tsv", ev_fields, [
            {"sample": sample, "event_id": "EV1", "hpv_type": "HPV16", "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
             "hpv_breakpoint_1based": "1234", "hpv_breakend_side": "ref_end", "human_chr": "chr8",
             "human_breakpoint_1based": "100001", "human_breakend_side": "ref_start", "genes": "MYC",
             "raw_reads_30bp": "4", "raw_reads_40bp": "4", "raw_reads_50bp": "4",
             "unique_sequences_30bp": "1", "unique_sequences_40bp": "1", "unique_sequences_50bp": "1",
             "unique_umi_families_30bp": "2", "unique_umi_families_40bp": "2", "unique_umi_families_50bp": "2",
             "corrected_umi_families_30bp": "2", "corrected_umi_families_40bp": "2", "corrected_umi_families_50bp": "2"},
            {"sample": sample, "event_id": "EV2", "hpv_type": "HPV16", "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
             "hpv_breakpoint_1based": "3000", "hpv_breakend_side": "ref_end", "human_chr": "chr2",
             "human_breakpoint_1based": "300001", "human_breakend_side": "ref_start", "genes": "FRAG2",
             "raw_reads_30bp": "4", "raw_reads_40bp": "4", "raw_reads_50bp": "4",
             "unique_sequences_30bp": "1", "unique_sequences_40bp": "1", "unique_sequences_50bp": "1",
             "unique_umi_families_30bp": "2", "unique_umi_families_40bp": "2", "unique_umi_families_50bp": "2",
             "corrected_umi_families_30bp": "2", "corrected_umi_families_40bp": "2", "corrected_umi_families_50bp": "2"},
        ])
        write_tsv(
            sdir / "final" / f"{sample}.fusion_evidence.final.tsv.gz",
            ("sample", "event_id", "sequence_id", "hpv_ref", "hpv_ref_length", "hpv_breakend_side",
             "hpv_breakpoint_1based", "human_chr", "human_breakend_side", "human_breakpoint_1based",
             "query_orientation", "hpv_query_start0", "hpv_query_end0", "human_query_start0", "human_query_end0",
             "junction_gap_bases", "hpv_junction_exact_anchor_bases", "human_junction_exact_anchor_bases",
             "raw_read_count", "pass_highconf_selected_50bp"),
            [
                {"sample": sample, "event_id": "EV1", "sequence_id": sid1, "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234", "human_chr": "chr8",
                 "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                 "query_orientation": "HPV->human(R)", "hpv_query_start0": "0", "hpv_query_end0": "50", "human_query_start0": "50", "human_query_end0": "100",
                 "junction_gap_bases": "0", "hpv_junction_exact_anchor_bases": "20", "human_junction_exact_anchor_bases": "20",
                 "raw_read_count": "4", "pass_highconf_selected_50bp": "1"},
                {"sample": sample, "event_id": "EV2", "sequence_id": sid2, "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "3000", "human_chr": "chr2",
                 "human_breakend_side": "ref_start", "human_breakpoint_1based": "300001",
                 "query_orientation": "HPV->human(R)", "hpv_query_start0": "0", "hpv_query_end0": "50", "human_query_start0": "50", "human_query_end0": "100",
                 "junction_gap_bases": "0", "hpv_junction_exact_anchor_bases": "20", "human_junction_exact_anchor_bases": "20",
                 "raw_read_count": "4", "pass_highconf_selected_50bp": "1"},
            ],
            gz=True,
        )
        write_tsv(
            sdir / "final" / f"{sample}.fusion_unique_sequences.final.tsv.gz",
            ("sequence_id", "raw_read_count", "sequence"),
            [{"sequence_id": sid1, "raw_read_count": "4", "sequence": seq1},
             {"sequence_id": sid2, "raw_read_count": "4", "sequence": seq2}],
            gz=True,
        )
        write_tsv(
            sdir / "final" / f"{sample}.fusion_event_original_support.tsv.gz",
            ("event_id", "original_sequence_id", "raw_read_count", "umi_family_counts", "pass_highconf_selected_50bp"),
            [{"event_id": "EV1", "original_sequence_id": sid1, "raw_read_count": "4", "umi_family_counts": "A|AAAAAAAA:3;B|CCCCCCCC:1", "pass_highconf_selected_50bp": "1"},
             {"event_id": "EV2", "original_sequence_id": sid2, "raw_read_count": "4", "umi_family_counts": "A|TTTTTTTT:2;B|GGGGGGGG:2", "pass_highconf_selected_50bp": "1"}],
            gz=True,
        )
        write_tsv(
            sdir / "hpv16_226" / "fusion_events.primer_anchored.tsv",
            ("sample", "event_id", "target_accession", "target_type", "expected_hpv_breakpoint",
             "human_chr", "human_breakpoint", "human_breakend_side", "primer_orientation",
             "human_exact_match_bases", "raw_read_end_support", "supporting_fragments", "merged_qc_support",
             "exact_umi_families", "quality_aware_corrected_umi_families", "low_quality_umi_families_attached",
             "primer_specificity_status", "junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt",
             "junction_hpv_primer_nt", "junction_hpv_template_nt", "junction_preview_supporting_fragments"),
            [{"sample": sample, "event_id": "PA1", "target_accession": "NC_001526.4", "target_type": "HPV16",
              "expected_hpv_breakpoint": "226", "human_chr": "chr1", "human_breakpoint": "55555",
              "human_breakend_side": "ref_start", "primer_orientation": "+", "human_exact_match_bases": "60",
              "raw_read_end_support": "5", "supporting_fragments": "4", "merged_qc_support": "4",
              "exact_umi_families": "3", "quality_aware_corrected_umi_families": "3", "low_quality_umi_families_attached": "0",
              "primer_specificity_status": "NO_ALTERNATIVE_IN_REPORTED_ALIGNMENTS",
              "junction_hpv_20nt": "AAAACCCCGGGGTTTTAAAA", "junction_gap_nt": "", "junction_human_20nt": "TTTTGGGGCCCCAAAATTTT",
              "junction_hpv_primer_nt": "AAAACCCCGGGGTTTTAA", "junction_hpv_template_nt": "AA", "junction_preview_supporting_fragments": "4"}],
        )
        write_tsv(sdir / "hpv16_226" / "fusion_evidence.primer_anchored.tsv.gz", ("sample", "event_id"), [], gz=True)
        (sdir / "hpv16_226" / "fusion_summary.primer_anchored.json").write_text(
            json.dumps({"sample": sample, "candidates": 1, "raw_anchor_observations": 5, "distinct_human_queries": 1, "min_human_exact": 50}),
            encoding="utf-8",
        )

        empty_sample = "CellPatient7"
        write_tsv(target_root / empty_sample / "final" / f"{empty_sample}.fusion_events.final.tsv", ev_fields, [])

        out = root / "out"
        env = os.environ.copy()
        env.update(TARGET_RESULT_DIR=str(target_root), OUT_DIR=str(out), TARGET_ANALYSIS_WORKERS="4")
        proc = subprocess.run(["bash", str(HERE / "00_run_analysis.sh")], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr
        assert "[ANALYSIS WORKERS] 2 for 2 samples" in proc.stdout, proc.stdout
        assert f"{empty_sample} 0" in proc.stdout, proc.stdout

        serial = root / "serial"
        env.update(OUT_DIR=str(serial), TARGET_ANALYSIS_WORKERS="1")
        proc = subprocess.run(["bash", str(HERE / "00_run_analysis.sh")], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr
        for name in ("Target.v5.breakpoints_50bp.tsv", "Target.MAIN.tsv", "target_summary.json"):
            assert (out / name).read_bytes() == (serial / name).read_bytes(), name

        summary = json.loads((out / "target_summary.json").read_text(encoding="utf-8"))
        assert summary["all_50bp_total"] == 3, summary
        assert summary["main_total"] == 2, summary  # EV1 (v5_only) + PA1 (primer_only); EV2 excluded (2 fragments)
        assert summary["main_by_source"] == {"primer_only": 1, "v5_only": 1}, summary

        html = (out / "index.html").read_text(encoding="utf-8")
        assert "<th>226 专项校正 UMI</th>" in html
        assert "CellPatient6" in html and "TissueCellPatient6" not in html
        assert (out / "Target.MAIN.tsv").is_file()
        assert (out / "Target.v5.breakpoints_50bp.tsv").is_file()
        assert (out / "HPV16_226.all.events.tsv").is_file()

    print("[PASS] Target/3.Analysis self-test passed!")


if __name__ == "__main__":
    main()
