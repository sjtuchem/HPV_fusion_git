#!/usr/bin/env python3
"""Export direction-merged 50 bp breakpoints with fragment deduplication from RNAseq/1.HPV-RNAseq runs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
RNASEQ_ROOT = HERE.parent
KEY = ("sample", "hpv_ref", "hpv_breakend_side", "human_chr", "human_breakend_side",
       "hpv_breakpoint_1based", "human_breakpoint_1based")
PREVIEW = ("junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt")
METRICS = ("raw_reads", "unique_sequences")
FIELDS = (*KEY, "hpv_type", "hpv_ref_length", "genes", "event_id", "breakpoint_id",
          *(f"{metric}_{bp}bp" for metric in METRICS for bp in (30, 40, 50)),
          "supporting_fragments_50bp", "evidence_50bp_status", *PREVIEW)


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


def load_rna_fragments(sample: Path, manifest: dict, needed: set, iter_fastq, parse_fragment_read_id):
    fragments = defaultdict(set)
    counts = defaultdict(int)
    frag_table = artifact(sample_prefix(sample), "fusion_fragments.final.tsv.gz")
    if frag_table.is_file() and frag_table.stat().st_size > 0:
        for row in read_tsv(frag_table):
            sid = row["original_sequence_id"]
            if sid in needed:
                fragments[sid].add(row["fragment_id"])
                counts[sid] += int(row["read_end_count"] or 1)
        return fragments, counts

    has_paired = bool(
        get_manifest_input(manifest, "paired_input_summary")
        or manifest.get("parameters", {}).get("fragment_deduplication") == "cluster_id"
    )
    if not has_paired:
        return None, counts
    path = get_manifest_input(manifest, "merged_fastq")
    if path is None or not path.is_file():
        raise ValueError("Missing merged_fastq path in RNA-seq manifest")
    for read_id, sequence, _ in iter_fastq(str(path)):
        sid = "SEQ_" + hashlib.sha256(sequence.encode("ascii")).hexdigest()
        if sid in needed:
            frag_id, _ = parse_fragment_read_id(read_id)
            fragments[sid].add(frag_id)
            counts[sid] += 1
    return fragments, counts


def read_rna_sample(sample: Path, select_representatives, iter_fastq, revcomp, parse_fragment_read_id):
    prefix = sample_prefix(sample)
    events = defaultdict(list)
    for row in read_tsv(artifact(prefix, "fusion_events.breakpoint_merged.tsv")):
        if int(row["raw_reads_50bp"] or 0) > 0:
            events[row_key(row)].append(row)
    if not events:
        return

    flag = "pass_highconf_50bp"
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
    for row in evidence:
        sid = row["sequence_id"]
        support[row_key(row)][sid] = int(sequences[sid]["raw_read_count"])

    manifest_path = sample / "logs" / (sample.name + ".run_manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.is_file() else {}
    all_sids = {sid for group in support.values() for sid in group}
    fragments, fragment_reads = load_rna_fragments(sample, manifest, all_sids, iter_fastq, parse_fragment_read_id)

    for k, rows in events.items():
        original = support[k]
        reads = sum(original.values())
        expected_read_ends = int(rows[0].get("read_end_support_50bp") or rows[0]["raw_reads_50bp"])
        if reads != expected_read_ends:
            raise ValueError(f"RNA-seq 50 bp read-end count differs for {k}: {reads} != {expected_read_ends}")

        ref_length = (rows[0].get("hpv_ref_length") or "").strip() or ev_ref_lengths.get(k, "")
        value = dict(
            zip(KEY, k),
            hpv_type=rows[0]["hpv_type"],
            hpv_ref_length=ref_length,
            genes="|".join(sorted({g for row in rows for g in row["genes"].split("|") if g})),
            event_id="",
            breakpoint_id=rows[0].get("breakpoint_id", ""),
        )
        for bp in (30, 40, 50):
            for metric in METRICS:
                field = f"{metric}_{bp}bp"
                value[field] = max((int(row.get(field) or 0) for row in rows), default=0)

        if fragments is not None:
            if any(fragment_reads[sid] != n for sid, n in original.items()):
                raise ValueError(f"RNA-seq fragment table does not account for read-ends at {k}")
            frag_count = len(set().union(*(fragments[sid] for sid in original)))
            value["supporting_fragments_50bp"] = frag_count
            if "read_end_support_50bp" in rows[0] and frag_count != int(rows[0]["raw_reads_50bp"]):
                raise ValueError(f"RNA-seq 50 bp fragment count differs for {k}: {frag_count} != {rows[0]['raw_reads_50bp']}")

        observed = representatives.get(k)
        value["evidence_50bp_status"] = "VERIFIED" if observed else "UNAVAILABLE"
        if observed:
            left, gap, right = (observed[field] for field in ("junction_left_sequence", "junction_gap_sequence",
                                                              "junction_right_sequence"))
            if observed["junction_left_arm"] == "HUMAN":
                left, gap, right = revcomp(right), revcomp(gap), revcomp(left)
            value.update(dict(zip(PREVIEW, (left[-20:], gap, right[:20]))))
        yield value


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rnaseq-code-root", type=Path, default=RNASEQ_ROOT)
    args = parser.parse_args()

    module_dir = args.rnaseq_code_root / "1.HPV-RNAseq"
    if not (module_dir / "fusion_common.py").is_file():
        raise FileNotFoundError(f"Could not locate 1.HPV-RNAseq under {args.rnaseq_code_root}")
    sys.path.insert(0, str(module_dir))
    import fusion_common
    from junction_display import select_representatives

    csv.field_size_limit(sys.maxsize)
    samples = [
        p for p in sorted(args.run_root.iterdir())
        if p.is_dir() and artifact(sample_prefix(p), "fusion_events.breakpoint_merged.tsv").is_file()
    ]
    if not samples:
        parser.error("No per-sample 1.HPV-RNAseq breakpoint_merged files found")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.out.with_name(args.out.name + ".tmp")
    total = 0
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for sample in samples:
            rows = list(read_rna_sample(
                sample, select_representatives, fusion_common.iter_fastq,
                fusion_common.revcomp, fusion_common.parse_fragment_read_id,
            ))
            writer.writerows(rows)
            total += len(rows)
            print(sample.name, len(rows), flush=True)
    temporary.replace(args.out)
    print(f"{total} RNA-seq breakpoints from {len(samples)} samples")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
