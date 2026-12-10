#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-test for Target/0.Prepare/scan_samples.py and Target stage config defaults."""

from __future__ import annotations

import csv
import gzip
import os
import subprocess
import sys
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
TARGET_ROOT = HERE.parent


def make_fastq_pair(directory: Path, prefix: str, with_md5: bool = True, create_r2: bool = True) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    for mate, enabled in ((1, True), (2, create_r2)):
        if not enabled:
            continue
        fq = directory / f"{prefix}_combined_R{mate}.fastq.gz"
        with gzip.open(fq, "wt", encoding="ascii") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")
        if with_md5:
            fq.with_name(fq.name + ".md5").write_text(f"deadbeef  {fq.name}\n", encoding="utf-8")


def test_default_configs() -> None:
    checks = (
        (TARGET_ROOT / "1.OTR" / "config.sh", "RESULT_DIR", TARGET_ROOT / "result" / "1.OTR"),
        (TARGET_ROOT / "2.HPV-target" / "config.sh", "RESULT_DIR", TARGET_ROOT / "result" / "2.HPV-target" / "fusion"),
        (TARGET_ROOT / "2.HPV-target" / "config.sh", "SAMPLE_LIST", TARGET_ROOT / "result" / "1.OTR" / "hpv_target.sample.list"),
        (TARGET_ROOT / "3.Analysis" / "config.sh", "TARGET_RESULT_DIR", TARGET_ROOT / "result" / "2.HPV-target" / "fusion"),
        (TARGET_ROOT / "3.Analysis" / "config.sh", "OUT_DIR", TARGET_ROOT / "result" / "3.Analysis"),
    )
    for cfg, var_name, expected in checks:
        assert "/runs/" not in cfg.read_text(encoding="utf-8"), f"stale /runs/ in {cfg}"
        out = subprocess.check_output(
            ["bash", "-c", f'source "{cfg}" && printf "%s" "${{{var_name}}}"'],
            text=True,
        )
        assert Path(out).resolve() == expected.resolve(), (cfg, var_name, out, expected)


def main() -> None:
    # 1. Regression on all 103 real sample pairs in Target/1.OTR/samples.tsv
    sys.path.insert(0, str(HERE))
    from scan_samples import parse_target_dirname
    with (TARGET_ROOT / "1.OTR" / "samples.tsv").open(encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            assert parse_target_dirname(row["A_dir"]) == (row["sample_id"], "A")
            assert parse_target_dirname(row["B_dir"]) == (row["sample_id"], "B")

    test_default_configs()
    test_scan_samples()
    print("[PASS] Target/0.Prepare self-test passed!")


def test_scan_samples() -> None:
    scan_sh = HERE / "01_scan_samples.sh"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        raw = root / "libExpression"
        raw.mkdir()
        make_fastq_pair(raw / "LibCellControL11A", "LibCellControL11A")
        make_fastq_pair(raw / "LibCellControL11B", "LibCellControL11B")
        make_fastq_pair(raw / "Sample_JZ26222917-LibExpression20260827-LibTissueC2@2A", "C2A")
        make_fastq_pair(raw / "Sample_JZ26319566-Lib20261117Expression-LibTissueC2@2B", "C2B")
        make_fastq_pair(raw / "LibCellMissingBA", "MissingBA")
        old_b = raw / "Sample_JZ1-Lib20260827-LibDup1B"
        new_b = raw / "Sample_JZ2-Lib20261117-LibDup1B"
        make_fastq_pair(raw / "Sample_JZ1-Lib20260827-LibDup1A", "Dup1A")
        make_fastq_pair(old_b, "Dup1B_old")
        make_fastq_pair(new_b, "Dup1B_new")
        os.utime(old_b, (1700000000, 1700000000))
        os.utime(new_b, (1800000000, 1800000000))

        out_tsv = root / "samples.tsv"
        # 1. --dry-run must not write files
        subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv), "--dry-run"],
            check=True, capture_output=True, text=True,
        )
        assert not out_tsv.exists()

        # 2. Fresh scan writes 4-column TSV + audit TSV
        subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv)],
            check=True, capture_output=True, text=True,
        )
        assert out_tsv.is_file()
        assert (root / "samples.audit.tsv").is_file()
        raw_text = out_tsv.read_text(encoding="utf-8")
        assert "# [MISSING_TUBE_B] CellMissingB" in raw_text
        assert "# [DUPLICATE_TUBE_B] Dup1" in raw_text
        with out_tsv.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader((l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"))
        assert [r["sample_id"] for r in rows] == ["CellControL11", "TissueC2@2"]

        # 3. Re-run without --overwrite / --append must fail cleanly
        proc_block = subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv)],
            capture_output=True, text=True,
        )
        assert proc_block.returncode != 0
        assert "--append" in (proc_block.stderr + proc_block.stdout)

        # 4. Append new sample (even if existing file lacks trailing newline)
        make_fastq_pair(raw / "LibCellNew99A", "New99A")
        make_fastq_pair(raw / "LibCellNew99B", "New99B")
        out_tsv.write_bytes(out_tsv.read_bytes().rstrip(b"\n"))
        subprocess.run(
            ["bash", str(scan_sh), "--target-raw-dir", str(raw), "--out", str(out_tsv), "--append"],
            check=True, capture_output=True, text=True,
        )
        with out_tsv.open(encoding="utf-8") as fh:
            rows_after = list(csv.DictReader((l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"))
        assert [r["sample_id"] for r in rows_after] == ["CellControL11", "TissueC2@2", "CellNew99"], rows_after

        # 5. Overwrite + prefer-latest creates backup and resolves duplicate B tube
        subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv), "--overwrite", "--prefer-latest"],
            check=True, capture_output=True, text=True,
        )
        baks = list(root.glob("samples.tsv.bak.*"))
        assert len(baks) == 1, baks
        with out_tsv.open(encoding="utf-8") as fh:
            by_id = {
                r["sample_id"]: r for r in csv.DictReader(
                    (l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"
                )
            }
        assert "Dup1" in by_id and by_id["Dup1"]["B_dir"] == "Sample_JZ2-Lib20261117-LibDup1B", by_id


if __name__ == "__main__":
    main()
