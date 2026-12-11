#!/usr/bin/env python3
"""Export direction-merged 50 bp breakpoints with fragment dedup and quality-aware UMI from Target/2.HPV-target runs."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import partial
from pathlib import Path


HERE = Path(__file__).resolve().parent
TARGET_ROOT = HERE.parent
KEY = ("sample", "hpv_ref", "hpv_breakend_side", "human_chr", "human_breakend_side",
       "hpv_breakpoint_1based", "human_breakpoint_1based")
PREVIEW = ("junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt")
METRICS = ("raw_reads", "unique_sequences", "unique_umi_families", "corrected_umi_families")
FIELDS = (*KEY, "hpv_type", "hpv_ref_length", "genes", "event_id", "breakpoint_id",
          *(f"{metric}_{bp}bp" for metric in METRICS for bp in (30, 40, 50)),
          "supporting_fragments_50bp", "low_quality_umi_families_attached_50bp",
          "evidence_50bp_status", *PREVIEW)


def read_tsv(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def row_key(row: dict):
    return tuple(row[field] for field in KEY)


def sample_prefix(sample: Path) -> Path:
    return sample / "final" / sample.name


def artifact(prefix: Path, suffix: str) -> Path:
    return prefix.with_name(prefix.name + "." + suffix)


def get_manifest_input(manifest: dict, name: str):
    path = manifest.get("inputs", {}).get(name, {}).get("path")
    return Path(path) if path else None


def load_paired_fragments(manifest: dict, needed: set):
    fragments = defaultdict(set)
    counts = defaultdict(int)
    path = get_manifest_input(manifest, "paired_provenance")
    if path is None or not path.is_file():
        return None, counts
    for row in read_tsv(path):
        sid = row["sequence_id"]
        if sid in needed:
            fragments[sid].add(row["fragment_id"])
            counts[sid] += 1
    return fragments, counts


def load_umi_quality_profiles(sample: Path, needed_sids: set):
    work_table = sample / "work" / f"{sample.name}.unique_sequences.tsv.gz"
    if not work_table.is_file() or not needed_sids:
        return {}, False
    profiles_by_sid = {}
    with gzip.open(work_table, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "umi_quality_profiles" not in reader.fieldnames:
            return {}, False
        for row in reader:
            sid = row.get("sequence_id", "")
            if sid not in needed_sids:
                continue
            raw_profiles = row.get("umi_quality_profiles", "")
            profiles_by_sid[sid] = json.loads(raw_profiles) if raw_profiles else []
    return profiles_by_sid, True


def load_corrected_umi_map(prefix: Path, event_ids: set):
    path = artifact(prefix, "fusion_umi_families.corrected.tsv.gz")
    if not path.is_file() or not event_ids:
        return {}, {}, False
    member_to_parent = {}
    attached_children = defaultdict(set)
    for row in read_tsv(path):
        event_id = row.get("event_id", "")
        if event_id not in event_ids:
            continue
        tube = row.get("tube", "UNKNOWN")
        parent = row.get("corrected_umi", "")
        members = [m for m in (row.get("member_exact_umis") or "").split(";") if m]
        if not members and parent:
            members = [parent]
        for member in members:
            member_to_parent[(event_id, tube, member)] = parent
            if member != parent:
                attached_children[(event_id, tube, parent)].add(member)
    return member_to_parent, attached_children, True


def parse_family_token(token: str):
    fam = token.rsplit(":", 1)[0]
    if "|" in fam:
        tube, umi = fam.split("|", 1)
    else:
        tube, umi = "UNKNOWN", fam
    return tube, umi


def read_target_sample(sample: Path, select_representatives, revcomp, quality_aware_families):
    prefix = sample_prefix(sample)
    events = defaultdict(list)
    for row in read_tsv(artifact(prefix, "fusion_events.final.tsv")):
        if int(row["raw_reads_50bp"] or 0) > 0:
            events[row_key(row)].append(row)
    if not events:
        return []

    flag = "pass_highconf_selected_50bp"
    evidence = [row for row in read_tsv(artifact(prefix, "fusion_evidence.final.tsv.gz"))
                if row_key(row) in events and row[flag] == "1"]
    ev_ref_lengths = {}
    for row in evidence:
        ref_len = (row.get("hpv_ref_length") or "").strip()
        if ref_len:
            ev_ref_lengths.setdefault(row_key(row), ref_len)

    needed = {row["sequence_id"] for row in evidence}
    sequences = {row["sequence_id"]: row for row in read_tsv(artifact(prefix, "fusion_unique_sequences.final.tsv.gz"))
                 if row["sequence_id"] in needed}
    representatives = select_representatives(evidence, sequences, row_key, 50, flag, hpv_first=True)

    support = defaultdict(dict)
    by_event = {row["event_id"]: k for k, rows in events.items() for row in rows}
    for row in read_tsv(artifact(prefix, "fusion_event_original_support.tsv.gz")):
        if row["event_id"] not in by_event or row[flag] != "1":
            continue
        k = by_event[row["event_id"]]
        val = int(row["raw_read_count"]), row["umi_family_counts"]
        if support[k].setdefault(row["original_sequence_id"], val) != val:
            raise ValueError(f"Inconsistent support on {k}")

    manifest_path = sample / "logs" / (sample.name + ".run_manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.is_file() else {}
    all_original_sids = {sid for group in support.values() for sid in group}
    fragments, fragment_reads = load_paired_fragments(manifest, all_original_sids)

    umi_profiles_by_sid, has_umi_profiles = (
        load_umi_quality_profiles(sample, all_original_sids) if quality_aware_families is not None else ({}, False)
    )
    target_event_ids = {row["event_id"] for rows in events.values() for row in rows if row.get("event_id")}
    member_to_parent, attached_children, has_corrected_table = load_corrected_umi_map(prefix, target_event_ids)

    breakpoints = []
    for k, rows in events.items():
        original = support[k]
        reads = sum(n for n, _ in original.values())
        if reads < max(int(row["raw_reads_50bp"]) for row in rows):
            raise ValueError(f"Missing 50 bp support for {k}: {reads} reconstructed reads")
        ref_length = (rows[0].get("hpv_ref_length") or "").strip() or ev_ref_lengths.get(k, "")
        value = dict(
            zip(KEY, k),
            hpv_type=rows[0]["hpv_type"],
            hpv_ref_length=ref_length,
            genes="|".join(sorted({g for row in rows for g in row["genes"].split("|") if g})),
            event_id=";".join(sorted({row["event_id"] for row in rows})),
            breakpoint_id="",
            low_quality_umi_families_attached_50bp="",
        )
        for bp in (30, 40, 50):
            for metric in METRICS:
                field = f"{metric}_{bp}bp"
                value[field] = max((int(row.get(field) or 0) for row in rows), default=0)

        value["raw_reads_50bp"] = reads
        raw_families = {
            parse_family_token(piece)
            for _, counts in original.values()
            for piece in counts.split(";")
            if piece not in ("", ".")
        }
        if has_umi_profiles and quality_aware_families is not None and all(sid in umi_profiles_by_sid for sid in original):
            profiles = [
                dict(tube=tube, fragment_id=fragment, umi_sequence=umi,
                     umi_quality_status=status,
                     _quality_profiles=tuple(map(int, qualities.split(","))))
                for sid in original
                for tube, fragment, umi, status, qualities in umi_profiles_by_sid[sid]
            ]
            valid, corrections = quality_aware_families(profiles)
            value["unique_umi_families_50bp"] = len(valid)
            value["corrected_umi_families_50bp"] = len(valid)
            value["low_quality_umi_families_attached_50bp"] = len(corrections)
        else:
            value["unique_umi_families_50bp"] = len(raw_families)
            if has_corrected_table:
                row_event_ids = [row["event_id"] for row in rows if row.get("event_id")]
                corrected_families = set()
                for tube, umi in raw_families:
                    mapped = umi
                    for eid in row_event_ids:
                        parent = member_to_parent.get((eid, tube, umi))
                        if parent is not None:
                            mapped = parent
                            break
                    corrected_families.add((tube, mapped))
                value["corrected_umi_families_50bp"] = len(corrected_families)
                attached = max(0, len(raw_families) - len(corrected_families))
                if rows and all(int(r.get("raw_reads_30bp") or 0) == int(r.get("raw_reads_50bp") or 0) for r in rows):
                    table_attached = {
                        (tube, child)
                        for eid in row_event_ids
                        for tube, parent in corrected_families
                        for child in attached_children.get((eid, tube, parent), ())
                    }
                    attached = max(attached, len(table_attached))
                value["low_quality_umi_families_attached_50bp"] = attached
            else:
                value["corrected_umi_families_50bp"] = len(raw_families)
                value["low_quality_umi_families_attached_50bp"] = 0

        if fragments is not None:
            if any(fragment_reads[sid] != n for sid, (n, _) in original.items()):
                raise ValueError(f"Paired input does not account for original reads at {k}")
            value["supporting_fragments_50bp"] = len(set().union(*(fragments[sid] for sid in original)))

        observed = representatives.get(k)
        value["evidence_50bp_status"] = "VERIFIED" if observed else "UNAVAILABLE"
        if observed:
            left, gap, right = (observed[field] for field in ("junction_left_sequence", "junction_gap_sequence",
                                                              "junction_right_sequence"))
            if observed["junction_left_arm"] == "HUMAN":
                left, gap, right = revcomp(right), revcomp(gap), revcomp(left)
            value.update(dict(zip(PREVIEW, (left[-20:], gap, right[:20]))))
        breakpoints.append(value)
    return breakpoints


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--target-code-root", type=Path, default=TARGET_ROOT)
    parser.add_argument("--workers", type=int, default=1, help="Maximum number of samples processed concurrently")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be a positive integer")

    module_dir = args.target_code_root / "2.HPV-target"
    if not (module_dir / "fusion_common.py").is_file():
        raise FileNotFoundError(f"Could not locate 2.HPV-target under {args.target_code_root}")
    sys.path.insert(0, str(module_dir))
    import fusion_common
    import fragment_umi
    from junction_display import select_representatives

    csv.field_size_limit(sys.maxsize)
    samples = [
        p for p in sorted(args.run_root.iterdir())
        if p.is_dir() and artifact(sample_prefix(p), "fusion_events.final.tsv").is_file()
    ]
    if not samples:
        parser.error("No per-sample 2.HPV-target final event files found")

    workers = min(args.workers, len(samples))
    print(f"[ANALYSIS WORKERS] {workers} for {len(samples)} samples", flush=True)
    collect = partial(
        read_target_sample,
        select_representatives=select_representatives,
        revcomp=fusion_common.revcomp,
        quality_aware_families=fragment_umi.quality_aware_families,
    )
    pool = (
        ProcessPoolExecutor(max_workers=workers, initializer=csv.field_size_limit, initargs=(sys.maxsize,))
        if workers > 1 else nullcontext()
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.out.with_name(args.out.name + ".tmp")
    total = 0
    with pool as executor, temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        results = executor.map(collect, samples) if executor is not None else map(collect, samples)
        for sample, rows in zip(samples, results):
            writer.writerows(rows)
            total += len(rows)
            print(sample.name, len(rows), flush=True)
    temporary.replace(args.out)
    print(f"{total} target breakpoints from {len(samples)} samples")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
