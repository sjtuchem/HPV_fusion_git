#!/usr/bin/env python3
"""Standalone self-test for Compare/ (pure TSV input, zero dependency on Target/ or RNAseq/)."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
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
            {"sample": "TissueC2@2"}, {"sample": "TissueTargetTissue27"}, {"sample": "TissueLeft"},
            {"sample": "TargetTissueB1@"}, {"sample": "CellControL11"},
        ])
        for name in ("C2@2", "Tissue27", "Right", "B1", "CellControL11"):
            final = root / "1.HPV-RNAseq" / name / "final"
            final.mkdir(parents=True)
            (final / f"{name}.fusion_events.breakpoint_merged.tsv").touch()

        env = os.environ.copy()
        env.update(TARGET_ANALYSIS_DIR=str(target_dir), RNA_ANALYSIS_DIR=str(rna_dir), OUT_DIR=str(out_dir))
        proc = subprocess.run(["bash", str(HERE / "00_run_compare.sh")], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr

        summary = json.loads((out_dir / "comparison_summary.json").read_text(encoding="utf-8"))
        assert summary["main_counts"] == {"left_only": 1, "shared_exact": 1, "shared_near_sequence": 1}, summary
        assert ["ControL11", "CellControL11"] in summary["sample_pairing"]["left_unpaired"]
        assert summary["comparisons"]["main"]["v5_vs_rna"]["target_validated_by_rna_rate"] == 1.0
        html = (out_dir / "index.html").read_text(encoding="utf-8")
        assert "<th>226 专项校正 UMI</th>" in html
        assert (out_dir / "Comparison.MAIN.tsv").is_file()
        assert (out_dir / "Comparison.v5_vs_RNA.MAIN.tsv").is_file()
        assert (out_dir / "Comparison.226_vs_RNA.MAIN.tsv").is_file()

        assert [row[0] for row in summary["sample_pairing"]["paired"]] == ["Patient27", "PatientB1", "PatientC2@2"]

        left_dir = root / "purify_a"
        right_dir = root / "purify_b"
        left_path = left_dir / "Target.MAIN.purified.tsv"
        right_path = right_dir / "Target.MAIN.purified.tsv"
        primer = {
            "sample": "TargetTissueC2@2", "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end",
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
            {**regular, "sample": "CellPatient27", "human_breakpoint_1based": "100102"},
            {**regular, "sample": "TissueLeft"},
            {**regular, "human_breakpoint_1based": "999", "purify_status": "FILTERED_UMI_CONTAM"},
        ])
        write_tsv(right_path, fields, [
            {**primer, "sample": "C2@2", "human_breakpoint_1based": "100002"},
            {**regular, "sample": "Right"},
        ])
        for directory, samples in ((left_dir, ("TargetTissueC2@2", "CellPatient27", "TissueLeft")),
                                   (right_dir, ("C2@2", "Tissue27", "Right"))):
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
        batch_names.write_text("C2@2\nTissue27\nRight\n", encoding="utf-8")
        proc = run_new(dual_out, METHOD2_PURIFY_DIR=str(right_dir), METHOD2_SAMPLES_TSV=str(batch_names))
        assert proc.returncode == 0, proc.stdout + proc.stderr
        with (dual_out / "Comparison.MAIN.tsv").open() as handle:
            events = {row["classification"]: row for row in csv.DictReader(handle, delimiter="\t")}
        assert set(events) == {"left_only", "left_unpaired", "right_unpaired", "shared_near_sequence"}, events
        assert events["left_only"]["method2_sample"] == "Tissue27"
        assert events["left_unpaired"]["method2_sample"] == ""
        assert events["shared_near_sequence"]["method1_primer_event_ids"] == "PA1"
        assert events["shared_near_sequence"]["method2_primer_event_ids"] == "PA1"
        assert events["right_unpaired"]["method2_corrected_umi_50bp"] == "2"
        assert not (dual_out / "Comparison.50bp.tsv").exists()
        assert (dual_out / "Comparison.sample_pairing.tsv").read_text().splitlines() == [
            "sample\tmethod1_sample\tmethod2_sample\tpairing_status",
            "Patient27\tCellPatient27\tTissue27\tpaired", "PatientC2@2\tTargetTissueC2@2\tC2@2\tpaired",
            "Left\tTissueLeft\t\tleft_unpaired", "Right\t\tRight\tright_unpaired",
        ]
        html = (dual_out / "index.html").read_text()
        assert "样本配对" in html and "方法2 专项校正 UMI" in html

        missing_manifest = run_new(root / "missing_manifest", METHOD2_SAMPLES_TSV=str(root / "missing.tsv"))
        assert missing_manifest.returncode != 0 and "sample TSV missing" in missing_manifest.stderr + missing_manifest.stdout

        audit = left_dir / "Target.MAIN.umi_contamination.tsv"
        audit_fields = (*fields, "total_umi_count", "shared_umi_count", "exclusive_umi_count", "shared_umi_pct")
        with left_path.open() as handle:
            audit_rows = list(csv.DictReader(handle, delimiter="\t"))
        for row in audit_rows:
            filtered = row["purify_status"] != "PASS"
            row.update(total_umi_count="10", shared_umi_count="3" if filtered else "0",
                       exclusive_umi_count="7" if filtered else "10", shared_umi_pct="30" if filtered else "0")
        write_tsv(audit, audit_fields, audit_rows)
        audit_out = root / "audit_vs_rna"
        proc = run_new(audit_out, TARGET_PURIFIED_TSV="", TARGET_ANALYSIS_DIR="", TARGET_PURIFY_DIR=str(left_dir))
        assert proc.returncode == 0, proc.stdout + proc.stderr
        audit_html = (audit_out / "index.html").read_text()
        def browser_payload(report):
            return {
                name: json.loads(re.search(fr'<script id="{name}" type="application/json">(.*?)</script>', report).group(1))
                for name in ("settings", "data")
            }

        payloads = browser_payload(audit_html)
        payloads["dual"] = browser_payload(html)
        assert any(node["purity"]["pct"] == 30 for node in payloads["data"]["sides"][0])
        with right_path.open() as handle:
            right_audit_rows = list(csv.DictReader(handle, delimiter="\t"))
        right_audit_rows = [
            {**row, "total_umi_count": "10", "shared_umi_count": "4",
             "exclusive_umi_count": "6", "shared_umi_pct": "40"}
            for row in right_audit_rows
        ]
        right_audit_rows[0]["purify_status"] = "FILTERED_UMI_CONTAM"
        write_tsv(right_dir / audit.name, audit_fields, right_audit_rows)
        for directory in (left_dir, right_dir):
            manifest = directory / "samples.analyzed.tsv"
            fusion = directory / "fusion"
            for name in manifest.read_text().splitlines()[1:]:
                final = fusion / name / "final"
                final.mkdir(parents=True)
                (final / f"{name}.fusion_events.final.tsv").touch()
            manifest.unlink()
            (directory / "umi_purify_summary.json").write_text(json.dumps({"target_result_dir": str(fusion)}))
        dual_audit_out = root / "dual_audit"
        proc = run_new(
            dual_audit_out, TARGET_PURIFIED_TSV="", TARGET_ANALYSIS_DIR="",
            TARGET_PURIFY_DIR=str(left_dir), METHOD2_PURIFY_DIR=str(right_dir),
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        payloads["dualAudit"] = browser_payload((dual_audit_out / "index.html").read_text())
        assert any(node["purity"]["pct"] == 40 for node in payloads["dualAudit"]["data"]["sides"][1])
        node = os.environ.get("COMPARE_TEST_NODE") or shutil.which("node")
        if node:
            javascript = (HERE / "interactive_compare.js").read_text() + r"""
const assert = require("node:assert/strict");
const {data, settings, dual, dualAudit} = JSON.parse(require("node:fs").readFileSync(0, "utf8"));
const filters = {main:true, reads:0, umi:0, sharedPct:null};
const run = (first={},second={}) => compareFilteredBreakpoints(
  data,settings.pairing,[{...filters,...first},{...filters,...second}],false
);
const kinds = rows => rows.map(r=>r.kind).sort();
assert.deepEqual(kinds(run()), ["left_only","left_unpaired","right_only","shared_exact"]);
assert.deepEqual(kinds(run({sharedPct:30})), ["left_only","left_only","left_unpaired","right_only","shared_exact"]);
assert.deepEqual(kinds(run({sharedPct:29})), kinds(run()));
assert.deepEqual(kinds(run({}, {reads:5})), ["left_only","left_only","left_unpaired"]);
assert.deepEqual(kinds(run({umi:4})), ["right_only","right_only"]);
assert.deepEqual(kinds(run({reads:1})), ["left_only","left_unpaired","right_only","right_only"]);
const twoTargets = (first,second) => compareFilteredBreakpoints(
  dual.data,dual.settings.pairing,[{...filters,...first},{...filters,...second}],true
);
assert.deepEqual(kinds(twoTargets({}, {})), ["left_only","left_unpaired","right_unpaired","shared_near_sequence"]);
assert.deepEqual(kinds(twoTargets({}, {umi:4})), ["left_only","left_only","left_unpaired"]);
assert.deepEqual(kinds(twoTargets({umi:4}, {})), ["right_only","right_unpaired"]);

const compareAudits = (cellPct,tissuePct) => compareFilteredBreakpoints(
  dualAudit.data,dualAudit.settings.pairing,
  [{...filters,sharedPct:cellPct},{...filters,sharedPct:tissuePct}],true
);
const shares = rows => rows.filter(r=>r.kind==="shared_near_sequence");
assert.equal(shares(compareAudits(30,39)).length,0);
assert.equal(shares(compareAudits(29,40)).length,1);
assert.equal(compareAudits(29,40).some(r=>r.target?.[1]===999),false);
assert.equal(compareAudits(30,40).some(r=>r.target?.[1]===999),true);

// In the filtered result, a previously ambiguous near match becomes unique.
const a = data.sides[0].find(node=>node.key[0]==="PatientC2@2" && node.key[6]===100001);
const b = data.sides[1].find(node=>node.key[0]==="PatientC2@2" && node.key[6]===100001);
const neighbor = (delta, reads) => ({
  ...b, key:[...b.key.slice(0,-1),b.key[6]+delta],
  evidence:b.evidence.map(item=>({...item,reads,main:reads>=3})),
});
const candidates = {
  sides:[[a],[neighbor(-1,2),neighbor(1,5)]],
  edges:[[0,0,false,[[0,0]]],[0,1,false,[[0,0]]]]
};
const near = second => compareFilteredBreakpoints(candidates,settings.pairing,[filters,{...filters,...second}],false);
assert.deepEqual(kinds(near({main:false})), ["left_unresolved","right_unresolved","right_unresolved"]);
assert.deepEqual(kinds(near({main:true})), ["shared_near_sequence"]);
assert.deepEqual(kinds(near({main:false,reads:3})), ["shared_near_sequence"]);
"""
            subprocess.run([node, "-e", javascript], input=json.dumps(payloads), text=True, check=True)

    print("[PASS] Compare standalone self-test passed!")


if __name__ == "__main__":
    main()
