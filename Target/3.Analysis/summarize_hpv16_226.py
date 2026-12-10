#!/usr/bin/env python3
"""Summarize HPV16:226 primer-anchored results from 2.HPV-target batch runs."""
import argparse
import csv
import json
import re
from pathlib import Path

EVENTS = "fusion_events.primer_anchored.tsv"
SUMMARY = "fusion_summary.primer_anchored.json"
SUPPORT = ("raw_read_end_support", "supporting_fragments", "merged_qc_support",
           "exact_umi_families", "quality_aware_corrected_umi_families")
FIELDS = ("sample", "status", "candidates", "raw_anchor_observations",
          "distinct_human_queries", "min_human_exact",
          *(f"sum_event_{field}" for field in SUPPORT), "candidates_with_junction_preview", "detail")


def write_table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def discover_jobs_file(root: Path):
    candidates = sorted(
        [*root.glob("_batch_logs/*/validated_jobs.tsv"), *root.glob("_batch.*/jobs.tsv")],
        key=lambda p: p.stat().st_mtime,
    )
    return candidates[-1] if candidates else None


def discover_samples_from_dirs(root: Path):
    samples = []
    for path in sorted(root.iterdir()):
        if not path.is_dir() or path.name.startswith("_") or path.name.endswith(".paired_input"):
            continue
        if (path / "hpv16_226").is_dir() or (path / EVENTS).is_file():
            samples.append(path.name)
    return samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    parser.add_argument("--jobs", type=Path, help="Use this validated_jobs.tsv, jobs.tsv, or sample.list")
    parser.add_argument("--out-dir", type=Path, help="Output directory (default: root)")
    args = parser.parse_args()
    root = args.root
    out_dir = args.out_dir or root
    jobs = args.jobs or discover_jobs_file(root)
    if jobs is not None:
        with jobs.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader((line for line in handle if line.strip() and not line.lstrip().startswith("#")),
                                delimiter="\t")
            first = [value.strip() for value in next(reader, [])]
            if "sample" in first:
                index = first.index("sample")
                samples = [row[index].strip() if len(row) > index else "" for row in reader]
            elif jobs.name in ("jobs.tsv", "validated_jobs.tsv") and len(first) == 6:
                rows = [first, *reader]
                if any(len(row) != 6 for row in rows):
                    parser.error("Expected six columns in headerless jobs TSV.")
                samples = [row[0].strip() for row in rows]
            else:
                parser.error("Expected a sample column or a six-column headerless jobs.tsv/validated_jobs.tsv.")
    else:
        samples = discover_samples_from_dirs(root)
        if not samples:
            parser.error("No jobs file or per-sample hpv16_226 directories found. Specify --jobs explicitly.")
    if not samples or len(samples) != len(set(samples)) or any(
        sample in (".", "..") or not re.fullmatch(r"[A-Za-z0-9._@+-]+", sample) for sample in samples
    ):
        parser.error("Sample names must be nonempty, safe and unique.")

    events, summaries = [], []
    event_fields = None
    for sample in samples:
        directory = root / sample
        combined_output = directory / "hpv16_226"
        if combined_output.is_dir():
            directory = combined_output
        info = {"sample": sample}
        files = [directory / name for name in (EVENTS, SUMMARY, "fusion_evidence.primer_anchored.tsv.gz")]
        missing = [path.name for path in files if not path.is_file()]
        if missing:
            info.update(status="MISSING_OUTPUT", detail=", ".join(missing))
        else:
            try:
                report = json.loads(files[1].read_text(encoding="utf-8"))
                with files[0].open(encoding="utf-8-sig", newline="") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    fields = reader.fieldnames
                    rows = list(reader)
                if (not fields or not {"sample", "event_id", *SUPPORT}.issubset(fields)
                        or (event_fields is not None and fields != event_fields)
                        or report["sample"] != sample or len(rows) != report["candidates"]
                        or any(row["sample"] != sample or None in row for row in rows)):
                    raise ValueError("Inconsistent event schema, sample or candidate count")
                sums = {f"sum_event_{key}": sum(int(row[key]) for row in rows) for key in SUPPORT}
                info.update({key: report.get(key, "") for key in FIELDS[2:6]})
                info.update(sums, status="WITH_CANDIDATES" if rows else "NO_CANDIDATES")
                info["candidates_with_junction_preview"] = sum(
                    bool(row.get("junction_hpv_20nt") and row.get("junction_human_20nt")) for row in rows)
                event_fields = fields
                events.extend(rows)
            except (KeyError, TypeError, ValueError, OSError, csv.Error) as error:
                info.update(status="INVALID_OUTPUT", detail=str(error))
        summaries.append(info)
    write_table(out_dir / "HPV16_226.all.events.tsv", event_fields or ["sample", "event_id", *SUPPORT], events)
    write_table(out_dir / "HPV16_226.sample_summary.tsv", FIELDS, summaries)
    for status in ("WITH_CANDIDATES", "NO_CANDIDATES", "MISSING_OUTPUT", "INVALID_OUTPUT"):
        print(f"{status}: {sum(row['status'] == status for row in summaries)}")
    print(f"Candidates: {len(events)} | Expected samples: {len(samples)}")
    previews = sum(row.get("candidates_with_junction_preview", 0) for row in summaries)
    print(f"Candidates with junction preview: {previews} / {len(events)}")


if __name__ == "__main__":
    main()
