#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-test for Target/4.Purify_UMI/ cross-sample MAIN UMI contamination analysis & HTML report."""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
TARGET_ROOT = HERE.parent
RUNNER = HERE / "00_run_purify_umi.sh"

MAIN_FIELDS = (
    "sample", "target_source_class", "hpv", "hpv_ref", "hpv_breakend_side", "hpv_breakpoint_1based",
    "human_chr", "human_breakend_side", "human_breakpoint_1based", "genes",
    "v5_reads_50bp", "v5_supporting_fragments_50bp", "v5_corrected_umi_50bp",
    "v5_low_quality_umi_attached_50bp", "v5_event_ids",
    "primer_candidate_count", "primer_event_ids",
    "primer_fragments_by_event", "primer_corrected_umis_by_event", "primer_junction_previews_by_event",
)

V5_FINAL_EVENT_FIELDS = (
    "sample", "event_id", "hpv_type", "hpv_ref", "hpv_ref_length", "hpv_breakend_side",
    "human_chr", "human_breakend_side", "hpv_breakpoint_1based", "human_breakpoint_1based",
    "genes", "raw_reads_50bp",
)

V5_ORIG_SUPPORT_FIELDS = (
    "event_id", "original_sequence_id", "pass_highconf_selected_50bp", "umi_family_counts",
)

PRIMER_EV_FIELDS = (
    "sample", "event_id", "fragment_id", "tube", "umi_sequence", "umi_quality_status",
)


def make_umi(idx: int) -> str:
    bases = "ACGT"
    chars = []
    n = idx
    for _ in range(15):
        chars.append(bases[n % 4])
        n //= 4
    return "".join(reversed(chars))


Q_PASS = ",".join(["35"] * 15)


def write_tsv(path: Path, fields, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path):
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_v5_sample(
    fusion_root: Path,
    sample: str,
    events_spec: list,
    use_work_profiles: bool = True,
) -> None:
    """Create minimal Target/2.HPV-target/fusion/<sample> v5 outputs for testing."""
    final_dir = fusion_root / sample / "final"
    work_dir = fusion_root / sample / "work"
    final_rows = []
    support_rows = []
    work_rows = []
    corrected_rows = []

    for ek_idx, (eid, hpv_ref, hpv_side, hchr, hside, hbp, gbp, genes, umi_specs) in enumerate(events_spec):
        final_rows.append({
            "sample": sample, "event_id": eid, "hpv_type": "HPV16", "hpv_ref": hpv_ref,
            "hpv_ref_length": "7906", "hpv_breakend_side": hpv_side,
            "human_chr": hchr, "human_breakend_side": hside,
            "hpv_breakpoint_1based": str(hbp), "human_breakpoint_1based": str(gbp),
            "genes": genes, "raw_reads_50bp": str(len(umi_specs) * 2),
        })
        orig_sid = f"SEQ_{sample}_{ek_idx}"
        counts_str = ";".join(f"{tube}|{umi}:1" for tube, umi in umi_specs)
        support_rows.append({
            "event_id": eid,
            "original_sequence_id": orig_sid,
            "pass_highconf_selected_50bp": "1",
            "umi_family_counts": counts_str,
        })
        profiles = [
            [tube, f"FRAG_{sample}_{ek_idx}_{u_i}", umi, "PASS", Q_PASS]
            for u_i, (tube, umi) in enumerate(umi_specs)
        ]
        work_rows.append({
            "sequence_id": orig_sid,
            "umi_quality_profiles": json.dumps(profiles),
        })
        for tube, umi in umi_specs:
            corrected_rows.append({
                "event_id": eid,
                "tube": tube,
                "corrected_umi": umi,
                "member_exact_umis": umi,
            })

    write_tsv(final_dir / f"{sample}.fusion_events.final.tsv", V5_FINAL_EVENT_FIELDS, final_rows)
    write_tsv(final_dir / f"{sample}.fusion_event_original_support.tsv.gz", V5_ORIG_SUPPORT_FIELDS, support_rows)
    if use_work_profiles:
        write_tsv(work_dir / f"{sample}.unique_sequences.tsv.gz", ("sequence_id", "umi_quality_profiles"), work_rows)
    else:
        write_tsv(
            final_dir / f"{sample}.fusion_umi_families.corrected.tsv.gz",
            ("event_id", "tube", "corrected_umi", "member_exact_umis"),
            corrected_rows,
        )


def build_primer_sample(fusion_root: Path, sample: str, events_spec: list) -> None:
    ev_dir = fusion_root / sample / "hpv16_226"
    rows = []
    for eid, umi_specs in events_spec:
        for idx, (tube, umi, qstatus) in enumerate(umi_specs):
            rows.append({
                "sample": sample,
                "event_id": eid,
                "fragment_id": f"PFRAG_{sample}_{idx}",
                "tube": tube,
                "umi_sequence": umi,
                "umi_quality_status": qstatus,
            })
    write_tsv(ev_dir / "fusion_evidence.primer_anchored.tsv.gz", PRIMER_EV_FIELDS, rows)


def test_default_configs() -> None:
    checks = (
        (HERE / "config.sh", "OUT_DIR", TARGET_ROOT / "result" / "4.Purify_UMI"),
        (HERE / "config.sh", "MAIN_TSV", TARGET_ROOT / "result" / "3.Analysis" / "Target.MAIN.tsv"),
        (HERE / "config.sh", "TARGET_RESULT_DIR", TARGET_ROOT / "result" / "2.HPV-target" / "fusion"),
    )
    for cfg, var_name, expected in checks:
        out = subprocess.check_output(
            ["bash", "-c", f'source "{cfg}" && printf "%s" "${{{var_name}}}"'],
            text=True,
        )
        assert Path(out).resolve() == expected.resolve(), (cfg, var_name, out, expected)


def test_purify_umi_workflow() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fusion_root = root / "fusion"
        analysis_dir = root / "3.Analysis"
        out_dir = root / "4.Purify_UMI_out"

        umis = [make_umi(i) for i in range(1, 40)]

        # Event E1 (v5_only): shared by SampleDonor (10 UMIs), SampleContamHigh (4 UMIs, 3 shared -> 75%),
        # SampleContamCrossTube (3 tube-B UMIs matching tube-A UMIs of SampleDonor -> 100% umi_only, 0% tube_umi).
        donor_e1 = [("A", u) for u in umis[0:10]]
        contam_high_e1 = [("A", umis[0]), ("A", umis[1]), ("A", umis[2]), ("B", umis[15])]
        contam_cross_e1 = [("B", umis[3]), ("B", umis[4]), ("B", umis[5])]

        # Event E2 (v5_only): recurrent breakpoint in 2 samples with ZERO shared UMIs
        donor_e2 = [("A", umis[16]), ("A", umis[17]), ("A", umis[18])]
        clean_e2 = [("A", umis[19]), ("A", umis[20])]

        # Event E4 (v5_only): single-sample unique event (test fallback corrected table without work/)
        unique_e4 = [("A", umis[21]), ("B", umis[22])]

        build_v5_sample(fusion_root, "SampleDonor", [
            ("EV_D1", "NC_001526.4", "ref_end", "chr8", "ref_start", 1234, 100001, "MYC", donor_e1),
            ("EV_D2", "NC_001526.4", "ref_start", "chr3", "ref_end", 3500, 200002, "TP63", donor_e2),
        ], use_work_profiles=True)
        build_v5_sample(fusion_root, "SampleContamHigh", [
            ("EV_C1", "NC_001526.4", "ref_end", "chr8", "ref_start", 1234, 100001, "MYC", contam_high_e1),
        ], use_work_profiles=True)
        build_v5_sample(fusion_root, "SampleContamCrossTube", [
            ("EV_X1", "NC_001526.4", "ref_end", "chr8", "ref_start", 1234, 100001, "MYC", contam_cross_e1),
        ], use_work_profiles=True)
        build_v5_sample(fusion_root, "SampleClean2", [
            ("EV_CL2", "NC_001526.4", "ref_start", "chr3", "ref_end", 3500, 200002, "TP63", clean_e2),
            ("EV_UNQ4", "NC_001526.4", "ref_end", "chr17", "ref_start", 5000, 300003, "ERBB2", unique_e4),
        ], use_work_profiles=False)

        # Event E3 (primer_only): SampleDonor has 5 PASS UMIs, SampleContam226 has 2 PASS UMIs (both shared) + 1 LOW_QUALITY ignored
        donor_e3 = [("A", u, "PASS") for u in umis[23:28]]
        contam_226_e3 = [("A", umis[23], "PASS"), ("A", umis[24], "PASS"), ("A", umis[29], "LOW_QUALITY")]
        build_primer_sample(fusion_root, "SampleDonor", [("PA_D3", donor_e3)])
        build_primer_sample(fusion_root, "SampleContam226", [("PA_C3", contam_226_e3)])

        main_rows = [
            {
                "sample": "SampleDonor", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234",
                "human_chr": "chr8", "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                "genes": "MYC", "v5_reads_50bp": "30", "v5_supporting_fragments_50bp": "30",
                "v5_corrected_umi_50bp": "10", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_D1",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleContamHigh", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234",
                "human_chr": "chr8", "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                "genes": "MYC", "v5_reads_50bp": "6", "v5_supporting_fragments_50bp": "6",
                "v5_corrected_umi_50bp": "4", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_C1",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleContamCrossTube", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234",
                "human_chr": "chr8", "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                "genes": "MYC", "v5_reads_50bp": "4", "v5_supporting_fragments_50bp": "4",
                "v5_corrected_umi_50bp": "3", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_X1",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleDonor", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_start", "hpv_breakpoint_1based": "3500",
                "human_chr": "chr3", "human_breakend_side": "ref_end", "human_breakpoint_1based": "200002",
                "genes": "TP63", "v5_reads_50bp": "8", "v5_supporting_fragments_50bp": "8",
                "v5_corrected_umi_50bp": "3", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_D2",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleClean2", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_start", "hpv_breakpoint_1based": "3500",
                "human_chr": "chr3", "human_breakend_side": "ref_end", "human_breakpoint_1based": "200002",
                "genes": "TP63", "v5_reads_50bp": "5", "v5_supporting_fragments_50bp": "5",
                "v5_corrected_umi_50bp": "2", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_CL2",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleClean2", "target_source_class": "v5_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "5000",
                "human_chr": "chr17", "human_breakend_side": "ref_start", "human_breakpoint_1based": "300003",
                "genes": "ERBB2", "v5_reads_50bp": "4", "v5_supporting_fragments_50bp": "4",
                "v5_corrected_umi_50bp": "2", "v5_low_quality_umi_attached_50bp": "0", "v5_event_ids": "EV_UNQ4",
                "primer_candidate_count": "0", "primer_event_ids": "",
                "primer_fragments_by_event": "", "primer_corrected_umis_by_event": "", "primer_junction_previews_by_event": "",
            },
            {
                "sample": "SampleDonor", "target_source_class": "primer_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "226",
                "human_chr": "chr8", "human_breakend_side": "ref_start", "human_breakpoint_1based": "400004",
                "genes": "", "v5_reads_50bp": "", "v5_supporting_fragments_50bp": "",
                "v5_corrected_umi_50bp": "", "v5_low_quality_umi_attached_50bp": "", "v5_event_ids": "",
                "primer_candidate_count": "1", "primer_event_ids": "PA_D3",
                "primer_fragments_by_event": "PA_D3:12", "primer_corrected_umis_by_event": "PA_D3:5",
                "primer_junction_previews_by_event": "PA_D3:ATCG|AG|GCTA",
            },
            {
                "sample": "SampleContam226", "target_source_class": "primer_only", "hpv": "HPV16",
                "hpv_ref": "NC_001526.4", "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "226",
                "human_chr": "chr8", "human_breakend_side": "ref_start", "human_breakpoint_1based": "400004",
                "genes": "", "v5_reads_50bp": "", "v5_supporting_fragments_50bp": "",
                "v5_corrected_umi_50bp": "", "v5_low_quality_umi_attached_50bp": "", "v5_event_ids": "",
                "primer_candidate_count": "1", "primer_event_ids": "PA_C3",
                "primer_fragments_by_event": "PA_C3:4", "primer_corrected_umis_by_event": "PA_C3:2",
                "primer_junction_previews_by_event": "PA_C3:ATCG|AG|GCTA",
            },
        ]
        main_tsv = analysis_dir / "Target.MAIN.tsv"
        write_tsv(main_tsv, MAIN_FIELDS, main_rows)

        env = os.environ.copy()
        env.update({
            "TARGET_RESULT_DIR": str(fusion_root),
            "TARGET_ANALYSIS_DIR": str(analysis_dir),
            "MAIN_TSV": str(main_tsv),
            "OUT_DIR": str(out_dir),
            "DEFAULT_MAX_SHARED_PCT": "50",
            "DEFAULT_MATCH_MODE": "umi_only",
            "REQUIRE_MIN_EXCLUSIVE_UMI": "0",
            "PURIFY_UMI_WORKERS": "16",
        })
        proc = subprocess.run(["bash", str(RUNNER)], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stderr + proc.stdout
        sample_count = len({row["sample"] for row in main_rows})
        assert f"[PURIFY EXTRACT] workers={sample_count} samples={sample_count}" in proc.stdout, proc.stdout
        progress_lines = [line for line in proc.stdout.splitlines() if line.startswith("[PURIFY PROGRESS]")]
        assert len(progress_lines) == sample_count and progress_lines[-1].endswith("remaining=0"), progress_lines

        serial_dir = root / "4.Purify_UMI_serial"
        serial_env = dict(env, OUT_DIR=str(serial_dir), PURIFY_UMI_WORKERS="1")
        serial = subprocess.run(["bash", str(RUNNER)], env=serial_env, text=True, capture_output=True)
        assert serial.returncode == 0, serial.stderr + serial.stdout

        for fn in (
            "index.html", "app.js", "style.css",
            "Target.MAIN.umi_contamination.tsv", "Target.MAIN.purified.tsv",
            "Target.MAIN.umi_shared_pairs.tsv", "umi_purify_summary.json",
        ):
            assert (out_dir / fn).is_file(), f"missing output {fn}"
            assert (out_dir / fn).read_bytes() == (serial_dir / fn).read_bytes(), fn

        audit = read_tsv(out_dir / "Target.MAIN.umi_contamination.tsv")
        assert len(audit) == 8
        by_key = {(r["sample"], r["human_breakpoint_1based"]): r for r in audit}

        # Donor at E1: 10 UMIs, 6 shared (3 with ContamHigh + 3 with CrossTube) -> 60% shared -> FILTERED at 50%
        d_e1 = by_key[("SampleDonor", "100001")]
        assert d_e1["total_umi_count"] == "10" and d_e1["shared_umi_count"] == "6"
        assert d_e1["shared_umi_pct"] == "60.00" and d_e1["umi_role"] == "dominant_donor"
        assert d_e1["purify_status"] == "FILTERED_UMI_CONTAM"

        # ContamHigh at E1: 4 UMIs, 3 shared -> 75% shared -> FILTERED
        c_e1 = by_key[("SampleContamHigh", "100001")]
        assert c_e1["shared_umi_pct"] == "75.00" and c_e1["umi_role"] == "shared_recipient"
        assert c_e1["purify_status"] == "FILTERED_UMI_CONTAM"

        # ContamCrossTube at E1: 3 UMIs, 3 shared -> 100% under umi_only
        x_e1 = by_key[("SampleContamCrossTube", "100001")]
        assert x_e1["shared_umi_pct"] == "100.00" and x_e1["purify_status"] == "FILTERED_UMI_CONTAM"

        # E2 multi-sample clean -> 0% shared -> PASS
        assert by_key[("SampleDonor", "200002")]["umi_role"] == "multi_no_share"
        assert by_key[("SampleClean2", "200002")]["shared_umi_pct"] == "0.00"
        assert by_key[("SampleClean2", "200002")]["purify_status"] == "PASS"

        # E4 unique event (fallback corrected table) -> PASS
        assert by_key[("SampleClean2", "300003")]["umi_role"] == "unique_event"
        assert by_key[("SampleClean2", "300003")]["total_umi_count"] == "2"
        assert by_key[("SampleClean2", "300003")]["purify_status"] == "PASS"

        # E3 primer-anchored: Donor 5 PASS UMIs (2 shared -> 40% PASS at <=50%), Contam226 2 PASS UMIs (2 shared -> 100% FILTERED)
        assert by_key[("SampleDonor", "400004")]["shared_umi_pct"] == "40.00"
        assert by_key[("SampleDonor", "400004")]["purify_status"] == "PASS"
        assert by_key[("SampleContam226", "400004")]["shared_umi_pct"] == "100.00"
        assert by_key[("SampleContam226", "400004")]["purify_status"] == "FILTERED_UMI_CONTAM"

        purified = read_tsv(out_dir / "Target.MAIN.purified.tsv")
        assert len(purified) == 4  # Donor_E2, Clean2_E2, Clean2_E4, Donor_E3

        pairs = read_tsv(out_dir / "Target.MAIN.umi_shared_pairs.tsv")
        assert len(pairs) == 3  # (Donor, ContamHigh), (Donor, CrossTube), (Donor, Contam226)

        html_text = (out_dir / "index.html").read_text(encoding="utf-8")
        m = re.search(r'<script id="purify-data" type="application/json">(.*?)</script>', html_text, re.S)
        assert m is not None
        html_rows = json.loads(m.group(1))
        assert len(html_rows) == 8
        cross_html = next(r for r in html_rows if r["sample"] == "SampleContamCrossTube")
        assert cross_html["modes"]["umi_only"]["shared_pct"] == 100.0
        assert cross_html["modes"]["tube_umi"]["shared_pct"] == 0.0

        # Edge case: 0-row Target.MAIN.tsv
        empty_main = analysis_dir / "Empty.MAIN.tsv"
        write_tsv(empty_main, MAIN_FIELDS, [])
        empty_out = root / "4.Purify_UMI_empty"
        env_empty = dict(env)
        env_empty["MAIN_TSV"] = str(empty_main)
        env_empty["OUT_DIR"] = str(empty_out)
        proc_empty = subprocess.run(["bash", str(RUNNER)], env=env_empty, text=True, capture_output=True)
        assert proc_empty.returncode == 0, proc_empty.stderr + proc_empty.stdout
        assert "[PURIFY EXTRACT] workers=0 samples=0" in proc_empty.stdout, proc_empty.stdout
        assert json.loads((empty_out / "umi_purify_summary.json").read_text(encoding="utf-8"))["total_main_events"] == 0


def main() -> None:
    test_default_configs()
    test_purify_umi_workflow()
    print("[PASS] Target/4.Purify_UMI self-test passed!")


if __name__ == "__main__":
    main()
