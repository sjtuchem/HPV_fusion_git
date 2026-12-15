#!/usr/bin/env python3
"""Standalone self-test for Compare/ (pure TSV input, zero dependency on Target/ or RNAseq/)."""

from __future__ import annotations

import csv
import json
import os
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent


def write_tsv(path: Path, fields, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        target_dir = root / "target_analysis"
        rna_dir = root / "rna_analysis"
        out_dir = root / "compare_out"

        v5_fields = (
            "sample", "hpv_ref", "hpv_breakend_side", "human_chr", "human_breakend_side",
            "hpv_breakpoint_1based", "human_breakpoint_1based", "hpv_type", "hpv_ref_length",
            "genes", "event_id", "breakpoint_id",
            "raw_reads_30bp", "raw_reads_40bp", "raw_reads_50bp",
            "unique_sequences_30bp", "unique_sequences_40bp", "unique_sequences_50bp",
            "unique_umi_families_30bp", "unique_umi_families_40bp", "unique_umi_families_50bp",
            "corrected_umi_families_30bp", "corrected_umi_families_40bp", "corrected_umi_families_50bp",
            "supporting_fragments_50bp", "low_quality_umi_families_attached_50bp",
            "evidence_50bp_status", "junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt",
        )
        write_tsv(target_dir / "Target.v5.breakpoints_50bp.tsv", v5_fields, [
            {"sample": "TissueC2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
             "human_chr": "chr8", "human_breakend_side": "ref_start",
             "hpv_breakpoint_1based": "1234", "human_breakpoint_1based": "100001",
             "hpv_type": "HPV16", "hpv_ref_length": "7906", "genes": "MYC", "event_id": "EV1", "breakpoint_id": "",
             "raw_reads_30bp": "5", "raw_reads_40bp": "5", "raw_reads_50bp": "5",
             "unique_sequences_30bp": "2", "unique_sequences_40bp": "2", "unique_sequences_50bp": "2",
             "unique_umi_families_30bp": "3", "unique_umi_families_40bp": "3", "unique_umi_families_50bp": "3",
             "corrected_umi_families_30bp": "3", "corrected_umi_families_40bp": "3", "corrected_umi_families_50bp": "3",
             "supporting_fragments_50bp": "4", "low_quality_umi_families_attached_50bp": "1",
             "evidence_50bp_status": "VERIFIED",
             "junction_hpv_20nt": "ACGTTGCATCACGTTGCATC", "junction_gap_nt": "", "junction_human_20nt": "GCTAGCTTACGCTAGCTTAC"},
            # Circular boundary: 7906 vs 1 on 7906 bp genome
            {"sample": "TissueC2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
             "human_chr": "chr17", "human_breakend_side": "ref_start",
             "hpv_breakpoint_1based": "7906", "human_breakpoint_1based": "400001",
             "hpv_type": "HPV16", "hpv_ref_length": "7906", "genes": "ERBB2", "event_id": "EV_CIRC", "breakpoint_id": "",
             "raw_reads_30bp": "4", "raw_reads_40bp": "4", "raw_reads_50bp": "4",
             "unique_sequences_30bp": "2", "unique_sequences_40bp": "2", "unique_sequences_50bp": "2",
             "unique_umi_families_30bp": "2", "unique_umi_families_40bp": "2", "unique_umi_families_50bp": "2",
             "corrected_umi_families_30bp": "2", "corrected_umi_families_40bp": "2", "corrected_umi_families_50bp": "2",
             "supporting_fragments_50bp": "3", "low_quality_umi_families_attached_50bp": "0",
             "evidence_50bp_status": "VERIFIED",
             "junction_hpv_20nt": "CATGCATGCACATGCATGCA", "junction_gap_nt": "", "junction_human_20nt": "TGACTGACTGTGACTGACTG"},
        ])
        write_tsv(
            target_dir / "HPV16_226.all.events.tsv",
            ("sample", "event_id", "target_accession", "target_type", "expected_hpv_breakpoint",
             "human_chr", "human_breakpoint", "human_breakend_side", "primer_orientation",
             "human_exact_match_bases", "raw_read_end_support", "supporting_fragments", "merged_qc_support",
             "exact_umi_families", "quality_aware_corrected_umi_families",
             "primer_specificity_status", "junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt",
             "junction_hpv_primer_nt", "junction_hpv_template_nt", "junction_preview_supporting_fragments"),
            [{"sample": "TissueC2@2", "event_id": "PA1", "target_accession": "NC_001526.4", "target_type": "HPV16",
              "expected_hpv_breakpoint": "226", "human_chr": "chr1", "human_breakpoint": "55555",
              "human_breakend_side": "ref_start", "primer_orientation": "+", "human_exact_match_bases": "55",
              "raw_read_end_support": "5", "supporting_fragments": "4", "merged_qc_support": "4",
              "exact_umi_families": "3", "quality_aware_corrected_umi_families": "3",
              "primer_specificity_status": "NO_ALTERNATIVE_IN_REPORTED_ALIGNMENTS",
              "junction_hpv_20nt": "AAAACCCCGGGGTTTTAAAA", "junction_gap_nt": "", "junction_human_20nt": "TTTTGGGGCCCCAAAATTTT",
              "junction_hpv_primer_nt": "AAAACCCCGGGGTTTTAA", "junction_hpv_template_nt": "AA", "junction_preview_supporting_fragments": "4"}],
        )
        write_tsv(
            target_dir / "HPV16_226.sample_summary.tsv",
            ("sample", "status", "candidates"),
            [{"sample": "TissueC2@2", "status": "WITH_CANDIDATES", "candidates": "1"}],
        )

        rna_fields = (
            "sample", "hpv_ref", "hpv_breakend_side", "human_chr", "human_breakend_side",
            "hpv_breakpoint_1based", "human_breakpoint_1based", "hpv_type", "hpv_ref_length",
            "genes", "event_id", "breakpoint_id",
            "raw_reads_30bp", "raw_reads_40bp", "raw_reads_50bp",
            "unique_sequences_30bp", "unique_sequences_40bp", "unique_sequences_50bp",
            "supporting_fragments_50bp", "evidence_50bp_status",
            "junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt",
        )
        write_tsv(rna_dir / "RNAseq.breakpoints_50bp.tsv", rna_fields, [
            {"sample": "C2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
             "human_chr": "chr8", "human_breakend_side": "ref_start",
             "hpv_breakpoint_1based": "1234", "human_breakpoint_1based": "100001",
             "hpv_type": "HPV16", "hpv_ref_length": "7906", "genes": "MYC", "event_id": "", "breakpoint_id": "BP1",
             "raw_reads_30bp": "4", "raw_reads_40bp": "4", "raw_reads_50bp": "4",
             "unique_sequences_30bp": "2", "unique_sequences_40bp": "2", "unique_sequences_50bp": "2",
             "supporting_fragments_50bp": "4", "evidence_50bp_status": "VERIFIED",
             "junction_hpv_20nt": "ACGTTGCATCACGTTGCATC", "junction_gap_nt": "", "junction_human_20nt": "GCTAGCTTACGCTAGCTTAC"},
            {"sample": "C2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
             "human_chr": "chr17", "human_breakend_side": "ref_start",
             "hpv_breakpoint_1based": "1", "human_breakpoint_1based": "400001",
             "hpv_type": "HPV16", "hpv_ref_length": "7906", "genes": "ERBB2", "event_id": "", "breakpoint_id": "BP_CIRC",
             "raw_reads_30bp": "3", "raw_reads_40bp": "3", "raw_reads_50bp": "3",
             "unique_sequences_30bp": "2", "unique_sequences_40bp": "2", "unique_sequences_50bp": "2",
             "supporting_fragments_50bp": "3", "evidence_50bp_status": "VERIFIED",
             "junction_hpv_20nt": "CATGCATGCACATGCATGCA", "junction_gap_nt": "", "junction_human_20nt": "TGACTGACTGTGACTGACTG"},
        ])

        write_tsv(target_dir / "samples.analyzed.tsv", ("sample",), [
            {"sample": "TissueC2@2"}, {"sample": "TissueZero"}, {"sample": "TissueLeft"}
        ])
        write_tsv(rna_dir / "samples.analyzed.tsv", ("sample",), [
            {"sample": "C2@2"}, {"sample": "Zero"}, {"sample": "Right"}
        ])

        env = os.environ.copy()
        env.update(TARGET_ANALYSIS_DIR=str(target_dir), RNA_ANALYSIS_DIR=str(rna_dir), OUT_DIR=str(out_dir))
        proc = subprocess.run(["bash", str(HERE / "00_run_compare.sh")], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr

        summary = json.loads((out_dir / "comparison_summary.json").read_text(encoding="utf-8"))
        assert summary["main_counts"] == {"left_only": 1, "shared_exact": 1, "shared_near_sequence": 1}, summary
        assert summary["comparisons"]["main"]["v5_vs_rna"]["target_validated_by_rna_rate"] == 1.0
        html = (out_dir / "index.html").read_text(encoding="utf-8")
        assert "<th>226 专项校正 UMI</th>" in html
        assert (out_dir / "Comparison.MAIN.tsv").is_file()
        assert (out_dir / "Comparison.v5_vs_RNA.MAIN.tsv").is_file()
        assert (out_dir / "Comparison.226_vs_RNA.MAIN.tsv").is_file()

        assert [row[0] for row in summary["sample_pairing"]["paired"]] == ["C2@2", "Zero"]

        left_dir = root / "purify_a"
        right_dir = root / "purify_b"
        left_path = left_dir / "Target.MAIN.purified.tsv"
        right_path = right_dir / "Target.MAIN.purified.tsv"
        primer = {
            "sample": "TissueC2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
            "human_chr": "chr8", "human_breakend_side": "ref_start",
            "hpv_breakpoint_1based": "1234", "human_breakpoint_1based": "100001",
            "hpv": "HPV16", "target_source_class": "primer_only", "genes": "MYC",
            "primer_event_ids": "PA1", "primer_fragments_by_event": "PA1:4",
            "primer_corrected_umis_by_event": "PA1:3",
            "primer_junction_previews_by_event": "PA1:ACGTTGCATCACGTTGCATC||GCTAGCTTACGCTAGCTTAC",
            "purify_status": "PASS",
        }
        regular = {
            **primer, "target_source_class": "v5_only", "primer_event_ids": "",
            "v5_event_ids": "V5", "v5_reads_50bp": "5", "v5_supporting_fragments_50bp": "4",
            "v5_corrected_umi_50bp": "2", "v5_low_quality_umi_attached_50bp": "0",
        }
        fields = tuple(regular)
        write_tsv(left_path, fields, [
            primer,
            {**regular, "sample": "TissueZero", "human_breakpoint_1based": "100102"},
            {**regular, "sample": "TissueLeft"},
            {**regular, "human_breakpoint_1based": "999", "purify_status": "FILTERED_UMI_CONTAM"},
        ])
        write_tsv(right_path, fields, [
            {**primer, "sample": "C2@2", "human_breakpoint_1based": "100002"},
            {**regular, "sample": "Right"},
        ])
        for directory, samples in ((left_dir, ("TissueC2@2", "TissueZero", "TissueLeft")),
                                   (right_dir, ("C2@2", "Zero", "Right"))):
            write_tsv(directory / "samples.analyzed.tsv", ("sample",), [{"sample": name} for name in samples])

        def run_new(output, **settings):
            cmd_env = {**env, "OUT_DIR": str(output), "TARGET_PURIFIED_TSV": str(left_path), **settings}
            return subprocess.run(["bash", str(HERE / "00_run_compare.sh")], env=cmd_env, text=True, capture_output=True)

        rna_out = root / "purified_vs_rna"
        proc = run_new(rna_out)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        summary = json.loads((rna_out / "comparison_summary.json").read_text())
        assert summary["main"]["counts"] == {
            "left_only": 1, "left_unpaired": 1, "right_only": 1, "shared_exact": 1,
        }, summary
        assert summary["main"]["method1_paired_breakpoints"] == 2
        dual_out = root / "purified_vs_purified"
        batch_names = root / "sample_names.txt"
        batch_names.write_text("C2@2\nZero\nRight\n", encoding="utf-8")
        proc = run_new(dual_out, METHOD2_PURIFY_DIR=str(right_dir), METHOD2_SAMPLES_TSV=str(batch_names))
        assert proc.returncode == 0, proc.stdout + proc.stderr
        with (dual_out / "Comparison.MAIN.tsv").open() as handle:
            events = {row["classification"]: row for row in csv.DictReader(handle, delimiter="\t")}
        assert set(events) == {"left_only", "left_unpaired", "right_unpaired", "shared_near_sequence"}, events
        assert events["left_only"]["method2_sample"] == "Zero"
        assert events["left_unpaired"]["method2_sample"] == ""
        assert events["shared_near_sequence"]["method1_primer_event_ids"] == "PA1"
        assert events["shared_near_sequence"]["method2_primer_event_ids"] == "PA1"
        assert events["right_unpaired"]["method2_corrected_umi_50bp"] == "2"
        assert not (dual_out / "Comparison.50bp.tsv").exists()
        assert (dual_out / "Comparison.sample_pairing.tsv").read_text().splitlines() == [
            "sample\tmethod1_sample\tmethod2_sample\tpairing_status",
            "C2@2\tTissueC2@2\tC2@2\tpaired", "Zero\tTissueZero\tZero\tpaired",
            "Left\tTissueLeft\t\tleft_unpaired", "Right\t\tRight\tright_unpaired",
        ]
        html = (dual_out / "index.html").read_text()
        assert "样本配对" in html and "方法2 专项校正 UMI" in html

        missing_manifest = run_new(root / "missing_manifest", METHOD2_SAMPLES_TSV=str(root / "missing.tsv"))
        assert missing_manifest.returncode != 0 and "sample TSV missing" in missing_manifest.stderr + missing_manifest.stdout

    print("[PASS] Compare standalone self-test passed!")


if __name__ == "__main__":
    main()
