#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Self-tests for RNAseq/0.Prepare/scan_samples.py, 00_run_step1_batch.sh, and RNAseq stage configs."""

from __future__ import annotations

import csv
import gzip
import json
import os
import stat
import subprocess
import tempfile
from pathlib import Path


HERE = Path(__file__).resolve().parent
RNASEQ_ROOT = HERE.parent
STEP1_BATCH = HERE / "00_run_step1_batch.sh"


def make_fake_pear(fake_bin: Path, count_file: Path) -> None:
    pear = fake_bin / "pear"
    pear.write_text(
        f"""#!/usr/bin/env python3
import sys
from pathlib import Path

args = sys.argv[1:]
out_prefix = args[args.index("-o") + 1]
count_path = Path({str(count_file)!r})
prev = int(count_path.read_text()) if count_path.exists() else 0
count_path.write_text(str(prev + 1))

Path(out_prefix + ".assembled.fastq").write_text("@F1 1:N:0:1\\nACGTACGTAC\\n+\\nIIIIIIIIII\\n")
Path(out_prefix + ".unassembled.forward.fastq").write_text("@F2 1:N:0:1\\nACGT\\n+\\nIIII\\n")
Path(out_prefix + ".unassembled.reverse.fastq").write_text("@F2 2:N:0:1\\nTGCA\\n+\\nIIII\\n")
Path(out_prefix + ".discarded.fastq").write_text("@F3 1:N:0:1\\nNNNN\\n+\\nIIII\\n")
print("Assembled reads ...................: 1 / 2 (50.000%)")
""",
        encoding="utf-8",
    )
    pear.chmod(pear.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def test_default_configs() -> None:
    checks = (
        (HERE / "config.sh", "OUT_LOC_ALL", RNASEQ_ROOT / "result" / "step1_pear"),
        (HERE / "config.sh", "SAMPLE_LIST_OUT", RNASEQ_ROOT / "result" / "step1_pear" / "rnaseq.sample.list"),
        (RNASEQ_ROOT / "1.HPV-RNAseq" / "config.sh", "RESULT_DIR", RNASEQ_ROOT / "result" / "1.HPV-RNAseq"),
        (RNASEQ_ROOT / "1.HPV-RNAseq" / "config.sh", "SAMPLE_LIST", RNASEQ_ROOT / "result" / "step1_pear" / "rnaseq.sample.list"),
        (RNASEQ_ROOT / "2.Analysis" / "config.sh", "RNA_RESULT_DIR", RNASEQ_ROOT / "result" / "1.HPV-RNAseq"),
        (RNASEQ_ROOT / "2.Analysis" / "config.sh", "OUT_DIR", RNASEQ_ROOT / "result" / "2.Analysis"),
    )
    for cfg, var_name, expected in checks:
        assert "/runs/" not in cfg.read_text(encoding="utf-8"), f"stale /runs/ in {cfg}"
        out = subprocess.check_output(
            ["bash", "-c", f'source "{cfg}" && printf "%s" "${{{var_name}}}"'],
            text=True,
        )
        assert Path(out).resolve() == expected.resolve(), (cfg, var_name, out, expected)


def test_step1_batch() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fake_bin = root / "bin"
        fake_bin.mkdir()
        pear_count_file = root / "pear_calls.txt"
        make_fake_pear(fake_bin, pear_count_file)

        data_loc = root / "raw"
        (data_loc / "S1").mkdir(parents=True)
        for fn in ("S1_1.fq.gz", "S1_2.fq.gz"):
            with gzip.open(data_loc / "S1" / fn, "wt", encoding="ascii") as fh:
                fh.write("@r1\nACGT\n+\nIIII\n")

        explicit_dir = root / "explicit"
        explicit_dir.mkdir()
        s2_r1 = explicit_dir / "S2_R1.fastq.gz"
        s2_r2 = explicit_dir / "S2_R2.fastq.gz"
        for p in (s2_r1, s2_r2):
            with gzip.open(p, "wt", encoding="ascii") as fh:
                fh.write("@r1\nACGT\n+\nIIII\n")

        samples_tsv = root / "samples.tsv"
        samples_tsv.write_text(
            "sample_id\traw_r1\traw_r2\tenabled\n"
            "S1\t.\t.\t1\n"
            f"S2\t{s2_r1}\t{s2_r2}\t1\n"
            "S3_disabled\t.\t.\t0\n",
            encoding="utf-8",
        )

        out_root = root / "step1_out"
        sample_list = out_root / "rnaseq.sample.list"
        cfg = root / "custom_config.sh"
        cfg.write_text(
            f'SAMPLES_TABLE="${{SAMPLES_TABLE:-{samples_tsv}}}"\n'
            f'DATA_LOC="{data_loc}"\n'
            f'OUT_LOC_ALL="{out_root}"\n'
            f'SAMPLE_LIST_OUT="{sample_list}"\n'
            "PARALLEL_JOBS=1\n"
            "THREADS=1\n"
            "FORCE_RERUN_PEAR=0\n",
            encoding="utf-8",
        )

        env = dict(os.environ)
        env["PATH"] = str(fake_bin) + ":" + env["PATH"]

        proc1 = subprocess.run(
            ["bash", str(STEP1_BATCH), str(cfg)],
            env=env, text=True, capture_output=True,
        )
        assert proc1.returncode == 0, proc1.stderr + proc1.stdout
        assert int(pear_count_file.read_text()) == 2
        assert sample_list.is_file()

        with sample_list.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        assert [(r["sample"], Path(r["merged_fastq"]).name) for r in rows] == [
            ("S1", "libS1_merged.fastq.gz"),
            ("S2", "libS2_merged.fastq.gz"),
        ]

        for sid in ("S1", "S2"):
            mdir = out_root / sid / "merged_fastq"
            with gzip.open(mdir / f"lib{sid}_merged.fastq.gz", "rt", encoding="ascii") as fh:
                headers = fh.read().splitlines()[0::4]
            assert headers == ["@F1|RNA_ASSEMBLED", "@F2|RNA_UNASSEMBLED_R1", "@F2|RNA_UNASSEMBLED_R2"]
            for suffix in (
                "assembled.fastq.gz",
                "unassembled.forward.fastq.gz",
                "unassembled.reverse.fastq.gz",
                "discarded.fastq.gz",
            ):
                assert (mdir / f"lib{sid}.{suffix}").is_file(), f"missing {sid} {suffix}"
            summary = json.loads((mdir / f"lib{sid}_merge_summary.json").read_text(encoding="utf-8"))
            assert summary["raw_r1_size"] > 0

        # Second run with unchanged inputs should [SKIP] without calling pear again
        proc2 = subprocess.run(
            ["bash", str(STEP1_BATCH), str(cfg)],
            env=env, text=True, capture_output=True,
        )
        assert proc2.returncode == 0, proc2.stderr + proc2.stdout
        assert "[SKIP]" in proc2.stdout
        assert int(pear_count_file.read_text()) == 2

        # Modify S1 R1 and expect mismatch error when FORCE_RERUN_PEAR=0
        with gzip.open(data_loc / "S1" / "S1_1.fq.gz", "wt", encoding="ascii") as fh:
            fh.write("@r1\nACGTACGT\n+\nIIIIIIII\n")
        proc3 = subprocess.run(
            ["bash", str(STEP1_BATCH), str(cfg)],
            env=env, text=True, capture_output=True,
        )
        assert proc3.returncode != 0
        assert "different raw R1/R2 inputs" in (proc3.stderr + proc3.stdout), proc3.stderr + proc3.stdout

        # Duplicate enabled sample_id must be rejected upfront
        dup_tsv = root / "dup_samples.tsv"
        dup_tsv.write_text(
            "sample_id\traw_r1\traw_r2\tenabled\n"
            "S1\t.\t.\t1\n"
            "S1\t.\t.\t1\n",
            encoding="utf-8",
        )
        env_dup = dict(env)
        env_dup["SAMPLES_TABLE"] = str(dup_tsv)
        proc4 = subprocess.run(
            ["bash", str(STEP1_BATCH), str(cfg)],
            env=env_dup, text=True, capture_output=True,
        )
        assert proc4.returncode != 0
        assert "Duplicate enabled sample_id" in (proc4.stderr + proc4.stdout)


def test_scan_samples() -> None:
    scan_sh = HERE / "01_scan_samples.sh"
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        raw = root / "Library_Tissue"
        raw.mkdir()
        for sid, p1, p2 in (
            ("C2@2", "C2@2_1.fq.gz", "C2@2_2.fq.gz"),
            ("Sample10", "Sample10_R1.fastq.gz", "Sample10_R2.fastq.gz"),
        ):
            d = raw / sid
            d.mkdir()
            for fn in (p1, p2):
                with gzip.open(d / fn, "wt", encoding="ascii") as fh:
                    fh.write("@r1\nACGT\n+\nIIII\n")

        bad = raw / "BadSample"
        bad.mkdir()
        with gzip.open(bad / "BadSample_1.fq.gz", "wt", encoding="ascii") as fh:
            fh.write("@r1\nACGT\n+\nIIII\n")

        # 1. Comment/header-only template file should be writable directly without --overwrite
        out_tsv = root / "samples.tsv"
        out_tsv.write_text(
            "sample_id\traw_r1\traw_r2\tenabled\n# template comment\n",
            encoding="utf-8",
        )
        subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv)],
            check=True, capture_output=True, text=True,
        )
        assert (root / "samples.audit.tsv").is_file()
        assert "# [FASTQ_ERROR(pattern=*_1.fq.gz,R1=1,R2=0)] BadSample" in out_tsv.read_text(encoding="utf-8")
        with out_tsv.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader((l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"))
        assert [r["sample_id"] for r in rows] == ["C2@2", "Sample10"]
        assert Path(rows[0]["raw_r1"]).is_absolute() and Path(rows[0]["raw_r1"]).is_file()

        # 2. Pass scanned samples.tsv directly into 00_run_step1_batch.sh
        fake_bin = root / "bin"
        fake_bin.mkdir()
        pear_count_file = root / "pear_calls.txt"
        make_fake_pear(fake_bin, pear_count_file)
        step1_out = root / "step1_out"
        sample_list = step1_out / "rnaseq.sample.list"
        cfg = root / "step1_config.sh"
        cfg.write_text(
            f'SAMPLES_TABLE="{out_tsv}"\n'
            f'DATA_LOC="{root / "unused_data_loc"}"\n'
            f'OUT_LOC_ALL="{step1_out}"\n'
            f'SAMPLE_LIST_OUT="{sample_list}"\n'
            "PARALLEL_JOBS=1\n"
            "THREADS=1\n"
            "FORCE_RERUN_PEAR=0\n",
            encoding="utf-8",
        )
        env = dict(os.environ)
        env["PATH"] = str(fake_bin) + ":" + env["PATH"]
        proc_batch = subprocess.run(
            ["bash", str(STEP1_BATCH), str(cfg)],
            env=env, text=True, capture_output=True,
        )
        assert proc_batch.returncode == 0, proc_batch.stderr + proc_batch.stdout
        assert int(pear_count_file.read_text()) == 2
        with sample_list.open(encoding="utf-8") as fh:
            list_rows = list(csv.DictReader(fh, delimiter="\t"))
        assert [r["sample"] for r in list_rows] == ["C2@2", "Sample10"]

        # 3. Re-running without --overwrite / --append must fail cleanly
        proc_block = subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv)],
            capture_output=True, text=True,
        )
        assert proc_block.returncode != 0
        assert "--append" in (proc_block.stderr + proc_block.stdout)

        # 4. Append new sample
        s3 = raw / "Sample11"
        s3.mkdir()
        for fn in ("Sample11_1.fq.gz", "Sample11_2.fq.gz"):
            with gzip.open(s3 / fn, "wt", encoding="ascii") as fh:
                fh.write("@r1\nACGT\n+\nIIII\n")
        subprocess.run(
            ["bash", str(scan_sh), "--rna-raw-dir", str(raw), "--out", str(out_tsv), "--append"],
            check=True, capture_output=True, text=True,
        )
        with out_tsv.open(encoding="utf-8") as fh:
            rows_after = list(csv.DictReader((l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"))
        assert [r["sample_id"] for r in rows_after] == ["C2@2", "Sample10", "Sample11"], rows_after

        # 5. Overwrite with --use-dot writes '.' and creates .bak backup
        subprocess.run(
            ["bash", str(scan_sh), str(raw), "--out", str(out_tsv), "--overwrite", "--use-dot"],
            check=True, capture_output=True, text=True,
        )
        baks = list(root.glob("samples.tsv.bak.*"))
        assert len(baks) == 1, baks
        with out_tsv.open(encoding="utf-8") as fh:
            rows_dot = list(csv.DictReader((l for l in fh if l.strip() and not l.lstrip().startswith("#")), delimiter="\t"))
        assert all(r["raw_r1"] == "." and r["raw_r2"] == "." for r in rows_dot), rows_dot


def main() -> None:
    test_default_configs()
    test_step1_batch()
    test_scan_samples()
    print("[PASS] RNAseq/0.Prepare self-test passed!")


if __name__ == "__main__":
    main()
