#!/usr/bin/env python3
"""Self-test for RNAseq/2.Analysis (RNA-seq-only, zero Target dependency)."""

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
        rna_root = root / "rna_run"
        sample = "C2@2"
        sdir = rna_root / sample
        for sub in ("final", "logs"):
            (sdir / sub).mkdir(parents=True)

        seq1a = "ACGTTGCATC" * 5 + "GCTAGCTTAC" * 5
        seq1b = "ACGTTGCATC" * 5 + "GCTAGCTTAC" * 5 + "AA"
        sid1a, sid1b = seq_id(seq1a), seq_id(seq1b)

        seq2 = "GATTACAGAT" * 5 + "CTAGTCAGTC" * 5
        sid2 = seq_id(seq2)

        write_tsv(
            sdir / "final" / f"{sample}.fusion_events.breakpoint_merged.tsv",
            ("sample", "breakpoint_id", "hpv_type", "hpv_ref", "hpv_ref_length", "hpv_breakpoint_1based",
             "hpv_breakend_side", "human_chr", "human_breakpoint_1based", "human_breakend_side", "genes",
             "raw_reads_30bp", "raw_reads_40bp", "raw_reads_50bp",
             "read_end_support_50bp", "unique_sequences_30bp", "unique_sequences_40bp", "unique_sequences_50bp"),
            [
                {"sample": sample, "breakpoint_id": "BP1", "hpv_type": "HPV16", "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakpoint_1based": "1234", "hpv_breakend_side": "ref_end", "human_chr": "chr8",
                 "human_breakpoint_1based": "100001", "human_breakend_side": "ref_start", "genes": "MYC",
                 "raw_reads_30bp": "3", "raw_reads_40bp": "3", "raw_reads_50bp": "3",
                 "read_end_support_50bp": "4", "unique_sequences_30bp": "2", "unique_sequences_40bp": "2", "unique_sequences_50bp": "2"},
                {"sample": sample, "breakpoint_id": "BP2", "hpv_type": "HPV16", "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakpoint_1based": "2500", "hpv_breakend_side": "ref_end", "human_chr": "chr3",
                 "human_breakpoint_1based": "200001", "human_breakend_side": "ref_start", "genes": "LOW1",
                 "raw_reads_30bp": "2", "raw_reads_40bp": "2", "raw_reads_50bp": "2",
                 "read_end_support_50bp": "2", "unique_sequences_30bp": "1", "unique_sequences_40bp": "1", "unique_sequences_50bp": "1"},
            ],
        )
        write_tsv(
            sdir / "final" / f"{sample}.fusion_evidence.final.tsv.gz",
            ("sample", "event_id", "sequence_id", "hpv_ref", "hpv_ref_length", "hpv_breakend_side", "hpv_breakpoint_1based",
             "human_chr", "human_breakend_side", "human_breakpoint_1based",
             "query_orientation", "hpv_query_start0", "hpv_query_end0", "human_query_start0", "human_query_end0",
             "junction_gap_bases", "hpv_junction_exact_anchor_bases", "human_junction_exact_anchor_bases",
             "raw_read_count", "pass_highconf_50bp"),
            [
                {"sample": sample, "event_id": "REV1", "sequence_id": sid1a, "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234", "human_chr": "chr8",
                 "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                 "query_orientation": "HPV->human(R)", "hpv_query_start0": "0", "hpv_query_end0": "50", "human_query_start0": "50", "human_query_end0": "100",
                 "junction_gap_bases": "0", "hpv_junction_exact_anchor_bases": "20", "human_junction_exact_anchor_bases": "20",
                 "raw_read_count": "2", "pass_highconf_50bp": "1"},
                {"sample": sample, "event_id": "REV1", "sequence_id": sid1b, "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "1234", "human_chr": "chr8",
                 "human_breakend_side": "ref_start", "human_breakpoint_1based": "100001",
                 "query_orientation": "HPV->human(R)", "hpv_query_start0": "0", "hpv_query_end0": "50", "human_query_start0": "50", "human_query_end0": "102",
                 "junction_gap_bases": "0", "hpv_junction_exact_anchor_bases": "20", "human_junction_exact_anchor_bases": "20",
                 "raw_read_count": "2", "pass_highconf_50bp": "1"},
                {"sample": sample, "event_id": "REV2", "sequence_id": sid2, "hpv_ref": "NC_001526.4", "hpv_ref_length": "7906",
                 "hpv_breakend_side": "ref_end", "hpv_breakpoint_1based": "2500", "human_chr": "chr3",
                 "human_breakend_side": "ref_start", "human_breakpoint_1based": "200001",
                 "query_orientation": "HPV->human(R)", "hpv_query_start0": "0", "hpv_query_end0": "50", "human_query_start0": "50", "human_query_end0": "100",
                 "junction_gap_bases": "0", "hpv_junction_exact_anchor_bases": "20", "human_junction_exact_anchor_bases": "20",
                 "raw_read_count": "2", "pass_highconf_50bp": "1"},
            ],
            gz=True,
        )
        write_tsv(
            sdir / "final" / f"{sample}.fusion_unique_sequences.final.tsv.gz",
            ("sequence_id", "raw_read_count", "sequence"),
            [{"sequence_id": sid1a, "raw_read_count": "2", "sequence": seq1a},
             {"sequence_id": sid1b, "raw_read_count": "2", "sequence": seq1b},
             {"sequence_id": sid2, "raw_read_count": "2", "sequence": seq2}],
            gz=True,
        )
        write_tsv(
            sdir / "final" / f"{sample}.fusion_fragments.final.tsv.gz",
            ("original_sequence_id", "fragment_id", "read_end_count"),
            [
                {"original_sequence_id": sid1a, "fragment_id": "RF1", "read_end_count": "1"},
                {"original_sequence_id": sid1a, "fragment_id": "RF2", "read_end_count": "1"},
                {"original_sequence_id": sid1b, "fragment_id": "RF1", "read_end_count": "1"},  # shares RF1!
                {"original_sequence_id": sid1b, "fragment_id": "RF3", "read_end_count": "1"},
                {"original_sequence_id": sid2, "fragment_id": "RF4", "read_end_count": "1"},
                {"original_sequence_id": sid2, "fragment_id": "RF5", "read_end_count": "1"},
            ],
            gz=True,
        )
        (sdir / "logs" / f"{sample}.run_manifest.json").write_text(
            json.dumps({"sample": sample, "parameters": {"fragment_deduplication": "cluster_id"}}), encoding="utf-8"
        )

        out = root / "out"
        env = os.environ.copy()
        env.update(RNA_RESULT_DIR=str(rna_root), OUT_DIR=str(out))
        proc = subprocess.run(["bash", str(HERE / "00_run_analysis.sh")], env=env, text=True, capture_output=True)
        assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr

        summary = json.loads((out / "rnaseq_summary.json").read_text(encoding="utf-8"))
        assert summary["all_50bp_total"] == 2, summary
        assert summary["main_total"] == 1, summary
        assert (out / "index.html").is_file()
        assert (out / "RNAseq.MAIN.tsv").is_file()
        assert (out / "RNAseq.breakpoints_50bp.tsv").is_file()

    print("[PASS] RNAseq/2.Analysis self-test passed!")


if __name__ == "__main__":
    main()
