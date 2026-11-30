#!/usr/bin/env python3
"""Regression tests for two-column batch plumbing, resume and stale-input guard."""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, Optional
import gzip


HERE = Path(__file__).resolve().parent


def run(command, env: Optional[Dict[str, str]] = None, expect: int = 0):
    result = subprocess.run(command, text=True, capture_output=True, env=env)
    if result.returncode != expect:
        raise AssertionError(
            "command returned %d, expected %d: %s\nstdout:\n%s\nstderr:\n%s" %
            (result.returncode, expect, " ".join(command), result.stdout, result.stderr)
        )
    return result


def write_merged(path: Path, count: int = 1) -> None:
    sequence = "ACGT" * 25
    with gzip.open(path, "wt", encoding="ascii") as handle:
        for index in range(count):
            handle.write("@read%d\n%s\n+\n%s\n" % (index + 1, sequence, "I" * len(sequence)))


def make_executable(path: Path, text: str) -> None:
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)


def build_test_environment(root: Path) -> tuple[Path, Path, Dict[str, str]]:
    merged = root / "merged.fastq.gz"
    write_merged(merged)

    hpv_ref = root / "hpv.fa"
    hpv_ref.write_text(">HPV_TEST\n" + "A" * 200 + "\n", encoding="ascii")
    for suffix in ("amb", "ann", "bwt", "pac", "sa"):
        (root / ("hpv.fa." + suffix)).write_text("index\n", encoding="ascii")
    star_index = root / "star_index"
    star_index.mkdir()
    for name in ("Genome", "SA", "SAindex"):
        (star_index / name).write_text("index\n", encoding="ascii")
    gene_bed = root / "genes.tab"
    gene_bed.write_text("chr1\t0\t100\tGENE1\n", encoding="utf-8")
    hpv_map = root / "hpv_map.csv"
    hpv_map.write_text("GenBank ID,Virus name\nHPV_TEST,HPV_TEST\n", encoding="utf-8")

    fake_bin = root / "bin"
    fake_bin.mkdir()
    make_executable(fake_bin / "bwa", "#!/usr/bin/env bash\nprintf '@HD\\tVN:1.6\\n'\n")
    make_executable(fake_bin / "STAR", "#!/usr/bin/env bash\necho 'STAR must not run in zero-candidate test' >&2\nexit 91\n")
    make_executable(fake_bin / "samtools", "#!/usr/bin/env bash\necho 'samtools must not run in zero-candidate test' >&2\nexit 92\n")

    result_dir = root / "result"
    config = root / "config.sh"
    config.write_text(
        "\n".join([
            "#!/usr/bin/env bash",
            "PIPELINE_ROOT=%s" % root,
            "CODE_DIR=%s" % HERE,
            "RESULT_DIR=%s" % result_dir,
            "SAMPLE_LIST=%s" % (root / "sample.list"),
            "PARALLEL_JOBS=1",
            "THREADS_PER_SAMPLE=1",
            "HPV_REF=%s" % hpv_ref,
            "STAR_INDEX=%s" % star_index,
            "GENE_BED=%s" % gene_bed,
            "HPV_TYPE_MAP=%s" % hpv_map,
            "PREFILTER_MIN_HPV=15",
            "PREFILTER_MIN_FLANK=15",
            "THRESHOLDS=20,30,40,50",
            "PRIMARY_THRESHOLD=30",
            "MIN_HUMAN_MAPQ=20",
            "MIN_HPV_MAPQ=0",
            "MAX_JUNCTION_GAP=20",
            "FULL_HUMAN_FRACTION=0.98",
            "MAIN_MIN_RAW_READS=3",
            "MAIN_MIN_UNIQUE_SEQUENCES=2",
            "CANDIDATE_MIN_RAW_READS=2",
            "CANDIDATE_MIN_UNIQUE_SEQUENCES=1",
            "LOCUS_HUMAN_WINDOW=5",
            "LOCUS_HPV_WINDOW=5",
            "FORCE=0",
            "",
        ]),
        encoding="utf-8",
    )
    env = os.environ.copy()
    env["CONFIG_FILE"] = str(config)
    env["PATH"] = str(fake_bin) + os.pathsep + env["PATH"]
    return merged, result_dir, env


def test_sample_list(root: Path, merged: Path) -> Path:
    sample_list = root / "sample.list"
    sample_list.write_text(
        "# merged input only\nsample\tmerged_fastq\nS0\t%s\n" % merged,
        encoding="utf-8",
    )
    jobs = root / "jobs.tsv"
    report = root / "sample_list_report.json"
    run([
        sys.executable, str(HERE / "00_validate_sample_list.py"),
        "--sample-list", str(sample_list), "--output", str(jobs), "--report", str(report),
    ])
    assert jobs.read_text(encoding="utf-8") == "S0\t%s\n" % merged
    assert json.loads(report.read_text(encoding="utf-8"))["sample_count"] == 1

    duplicate = root / "duplicate.list"
    duplicate.write_text(
        "sample\tmerged_fastq\nS0\t%s\nS0\t%s\n" % (merged, merged), encoding="utf-8"
    )
    rejected = run([
        sys.executable, str(HERE / "00_validate_sample_list.py"),
        "--sample-list", str(duplicate), "--output", str(root / "bad.tsv"),
        "--report", str(root / "bad.json"),
    ], expect=1)
    assert "duplicate sample name" in rejected.stderr

    old_shape = root / "old_shape.list"
    old_shape.write_text(
        "sample\tmerged_fastq\traw_r1\nS0\t%s\t/should/not/be/read.fastq.gz\n" % merged,
        encoding="utf-8",
    )
    rejected = run([
        sys.executable, str(HERE / "00_validate_sample_list.py"),
        "--sample-list", str(old_shape), "--output", str(root / "bad2.tsv"),
        "--report", str(root / "bad2.json"),
    ], expect=1)
    assert "exactly two columns" in rejected.stderr
    return jobs


def test_runner(
    root: Path, merged: Path, result_dir: Path, jobs: Path, env: Dict[str, str],
) -> None:
    first = run(["bash", str(HERE / "01_run_one_sample.sh"), "S0", str(merged)], env=env)
    assert "[DONE] S0" in first.stdout
    validation = json.loads(
        (result_dir / "S0/logs/07_validate_results.log").read_text(encoding="utf-8")
    )
    assert validation["status"] == "PASS"
    assert validation["final_exact_events"] == 0
    final = result_dir / "S0/final"
    assert not [path for path in final.iterdir() if "umi" in path.name.lower()]

    second = run(["bash", str(HERE / "01_run_one_sample.sh"), "S0", str(merged)], env=env)
    assert "[SKIP COMPLETE] S0" in second.stdout

    dispatch_env = dict(env)
    dispatch_env["VALIDATED_JOBS_FILE"] = str(jobs)
    dispatched = run(["bash", str(HERE / "00_run_one_logged.sh"), "S0"], env=dispatch_env)
    assert "[SKIP COMPLETE] S0" in dispatched.stdout

    write_merged(merged, count=2)
    stale = run(
        ["bash", str(HERE / "01_run_one_sample.sh"), "S0", str(merged)],
        env=env, expect=1,
    )
    assert "produced with different inputs, code or parameters" in stale.stderr


def test_batch_summary(root: Path, jobs: Path, result_dir: Path) -> None:
    output_json = root / "batch_summary.json"
    run([
        sys.executable, str(HERE / "00_batch_summary.py"),
        "--jobs", str(jobs), "--result-dir", str(result_dir),
        "--output-tsv", str(root / "batch_summary.tsv"),
        "--output-json", str(output_json),
    ])
    report = json.loads(output_json.read_text(encoding="utf-8"))
    assert report["status_counts"]["COMPLETE_PASS"] == 1


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="hpv_fusion_v5_batch_test_") as temporary:
        root = Path(temporary)
        merged, result_dir, env = build_test_environment(root)
        jobs = test_sample_list(root, merged)
        test_runner(root, merged, result_dir, jobs, env)
        test_batch_summary(root, jobs, result_dir)
    print("[PASS] two-column batch input, merged-only zero-event run, skip and stale-input guard")


if __name__ == "__main__":
    main()
