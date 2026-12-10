#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Merge Target v5 + HPV16:226 primer-anchored breakpoints and render Target-only TSV + interactive HTML report."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple


HERE = Path(__file__).resolve().parent
KEY_FIELDS = (
    "sample", "hpv_ref", "hpv_breakend_side", "human_chr", "human_breakend_side",
    "hpv_breakpoint_1based", "human_breakpoint_1based",
)
PREVIEW = ("junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt")
PRIMER_FIELDS = (
    "event_id", "primer_orientation", "human_exact_match_bases",
    "supporting_fragments", "raw_read_end_support", "merged_qc_support",
    "exact_umi_families", "quality_aware_corrected_umi_families",
    "low_quality_umi_families_attached",
    "primer_specificity_status", *PREVIEW, "junction_hpv_primer_nt",
    "junction_hpv_template_nt", "junction_preview_supporting_fragments",
)

BreakpointKey = Tuple[str, str, str, str, str, int, int]


def read_tsv(path: Path) -> List[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def as_int(row: dict, field: str, default: int = 0) -> int:
    val = row.get(field, "")
    return default if val in ("", None, ".") else int(float(val))


def opt_int(row: dict, field: str) -> Optional[int]:
    val = row.get(field, "")
    return None if val in ("", None, ".") else int(float(val))


def support_count_50bp(row: dict) -> int:
    frags = opt_int(row, "supporting_fragments_50bp")
    return frags if frags is not None else as_int(row, "raw_reads_50bp")


def corrected_umi_50bp(row: dict) -> int:
    val = opt_int(row, "corrected_umi_families_50bp")
    return val if val is not None else as_int(row, "unique_umi_families_50bp")


def source_class(has_v5: bool, has_primer: bool) -> str:
    if has_v5 and has_primer:
        return "v5_and_primer"
    if has_v5:
        return "v5_only"
    if has_primer:
        return "primer_only"
    return "none"


def load_v5(path: Path) -> Dict[BreakpointKey, List[dict]]:
    grouped: Dict[BreakpointKey, List[dict]] = defaultdict(list)
    for row in read_tsv(path):
        if as_int(row, "raw_reads_50bp") <= 0:
            continue
        k: BreakpointKey = (
            row["sample"].strip(),
            row["hpv_ref"].strip(),
            row["hpv_breakend_side"].strip(),
            row["human_chr"].strip(),
            row["human_breakend_side"].strip(),
            as_int(row, "hpv_breakpoint_1based"),
            as_int(row, "human_breakpoint_1based"),
        )
        grouped[k].append(row)
    return dict(grouped)


def load_primer(path: Path, summary_path: Optional[Path] = None, min_human_exact: int = 50):
    rows = read_tsv(path)
    summary_rows = read_tsv(summary_path) if summary_path and summary_path.is_file() else []
    if summary_rows:
        expected = Counter({r["sample"]: as_int(r, "candidates") for r in summary_rows if as_int(r, "candidates") > 0})
        observed = Counter(r["sample"] for r in rows)
        if observed != expected:
            raise ValueError("Primer event counts in HPV16_226.all.events.tsv disagree with sample summary.")
    grouped: Dict[BreakpointKey, List[dict]] = defaultdict(list)
    for row in rows:
        if as_int(row, "human_exact_match_bases") < min_human_exact:
            continue
        k: BreakpointKey = (
            row["sample"].strip(),
            row["target_accession"].strip(),
            "ref_end",
            row["human_chr"].strip(),
            row["human_breakend_side"].strip(),
            as_int(row, "expected_hpv_breakpoint"),
            as_int(row, "human_breakpoint"),
        )
        grouped[k].append(row)
    return dict(grouped), summary_rows


def summarize_v5(rows: Sequence[dict]) -> Optional[dict]:
    if not rows:
        return None
    best = max(rows, key=lambda r: (support_count_50bp(r), as_int(r, "raw_reads_50bp")))
    frags = [v for r in rows if (v := opt_int(r, "supporting_fragments_50bp")) is not None]
    attached = [v for r in rows if (v := opt_int(r, "low_quality_umi_families_attached_50bp")) is not None]
    return {
        "reads": [max(as_int(r, f"raw_reads_{bp}bp") for r in rows) for bp in (30, 40, 50)],
        "umi": [
            max(opt_int(r, f"corrected_umi_families_{bp}bp") if opt_int(r, f"corrected_umi_families_{bp}bp") is not None
                else as_int(r, f"unique_umi_families_{bp}bp") for r in rows)
            for bp in (30, 40, 50)
        ],
        "fragments": max(frags) if frags else None,
        "low_quality_umi_attached_50bp": max(attached) if attached else None,
        "seq": [best.get(f, "") for f in PREVIEW],
        "preview_status": (best.get("evidence_50bp_status") or "UNAVAILABLE").strip().upper(),
        "ids": ";".join(sorted({item.strip() for r in rows for item in (r.get("event_id") or "").split(";") if item.strip()})),
    }


def filter_groups(groups: Dict[BreakpointKey, List[dict]], predicate) -> Dict[BreakpointKey, List[dict]]:
    out: Dict[BreakpointKey, List[dict]] = {}
    for k, rows in groups.items():
        kept = [r for r in rows if predicate(r)]
        if kept:
            out[k] = kept
    return out


def build_records(target_v5: Dict[BreakpointKey, List[dict]], target_primer: Dict[BreakpointKey, List[dict]]) -> List[dict]:
    records: List[dict] = []
    for k in sorted(set(target_v5) | set(target_primer)):
        v5_rows = target_v5.get(k, [])
        sp_rows = target_primer.get(k, [])
        types = {r["hpv_type"] for r in v5_rows if r.get("hpv_type")}
        if sp_rows:
            types.update({r.get("target_type") or "HPV16" for r in sp_rows})
        genes = sorted({
            g.strip() for r in v5_rows
            for g in (r.get("genes") or "").replace("|", ";").split(";")
            if g.strip() and g.strip() != "INTERGENIC"
        })
        primers = [{field: r.get(field, "") for field in PRIMER_FIELDS} for r in sp_rows]
        records.append({
            "source_class": source_class(bool(v5_rows), bool(sp_rows)),
            "sample": k[0],
            "hpv": "/".join(sorted(types)) or k[1],
            "ref": k[1],
            "chrom": k[3],
            "sides": [k[2], k[4]],
            "hpv_pos": k[5],
            "human_pos": k[6],
            "genes": genes,
            "v5": summarize_v5(v5_rows),
            "primer": primers,
        })
    return records


def write_records_tsv(path: Path, records: Sequence[dict]) -> None:
    fields = [
        "sample", "target_source_class", "hpv", "hpv_ref", "hpv_breakend_side", "hpv_breakpoint_1based",
        "human_chr", "human_breakend_side", "human_breakpoint_1based", "genes",
        "v5_reads_50bp", "v5_supporting_fragments_50bp", "v5_corrected_umi_50bp",
        "v5_low_quality_umi_attached_50bp", "v5_event_ids",
        "primer_candidate_count", "primer_event_ids",
        "primer_fragments_by_event", "primer_corrected_umis_by_event", "primer_junction_previews_by_event",
    ]
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for r in records:
            v5, sp = r["v5"], r["primer"]
            writer.writerow([
                r["sample"], r["source_class"], r["hpv"], r["ref"], r["sides"][0], r["hpv_pos"],
                r["chrom"], r["sides"][1], r["human_pos"], ";".join(r["genes"]),
                v5["reads"][2] if v5 else "",
                v5["fragments"] if (v5 and v5["fragments"] is not None) else "",
                v5["umi"][2] if v5 else "",
                v5["low_quality_umi_attached_50bp"] if (v5 and v5["low_quality_umi_attached_50bp"] is not None) else "",
                v5["ids"] if v5 else "",
                len(sp),
                ";".join(x["event_id"] for x in sp),
                ";".join(f'{x["event_id"]}:{x["supporting_fragments"]}' for x in sp),
                ";".join(f'{x["event_id"]}:{x["quality_aware_corrected_umi_families"]}' for x in sp),
                ";".join(x["event_id"] + ":" + "|".join(x.get(f, "") for f in PREVIEW) for x in sp),
            ])
    tmp.replace(path)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target", type=Path, required=True)
    p.add_argument("--primer", type=Path)
    p.add_argument("--primer-summary", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--target-scope", default="靶向逐片段归并导出（v5 常规 + HPV16:226 专项）")
    args = p.parse_args()
    csv.field_size_limit(sys.maxsize)

    target_v5 = load_v5(args.target)
    target_primer, primer_summary = (
        load_primer(args.primer, args.primer_summary, min_human_exact=50)
        if args.primer and args.primer.is_file() else ({}, [])
    )
    full_records = build_records(target_v5, target_primer)

    main_v5 = filter_groups(target_v5, lambda r: support_count_50bp(r) >= 3 and corrected_umi_50bp(r) >= 2)
    main_primer = filter_groups(
        target_primer,
        lambda r: as_int(r, "supporting_fragments") >= 3 and as_int(r, "quality_aware_corrected_umi_families") >= 2,
    )
    main_records = build_records(main_v5, main_primer)

    args.out.mkdir(parents=True, exist_ok=True)
    template = (HERE / "index.template.html").read_text(encoding="utf-8")
    html = template.replace("<!-- TARGET_SCOPE -->", args.target_scope)
    for token, rows in (("ALL_DATA", full_records), ("MAIN_DATA", main_records)):
        payload = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
        html = html.replace(f"<!-- {token} -->", payload)
    tmp_html = args.out / "index.html.tmp"
    tmp_html.write_text(html, encoding="utf-8")
    tmp_html.replace(args.out / "index.html")
    if args.out.resolve() != HERE:
        for asset in ("app.js", "style.css"):
            shutil.copyfile(HERE / asset, args.out / asset)

    write_records_tsv(args.out / "Target.merged.breakpoints.tsv", full_records)
    write_records_tsv(args.out / "Target.50bp.tsv", full_records)
    write_records_tsv(args.out / "Target.MAIN.tsv", main_records)

    summary = {
        "main_filter_criteria": {
            "target_v5": "supporting_fragments_50bp >= 3 (fallback raw_reads_50bp) AND corrected_umi_families_50bp >= 2",
            "target_primer_226": "human_exact_match_bases >= 50 AND supporting_fragments >= 3 AND quality_aware_corrected_umi_families >= 2",
        },
        "all_50bp_total": len(full_records),
        "all_50bp_by_source": dict(sorted(Counter(r["source_class"] for r in full_records).items())),
        "main_total": len(main_records),
        "main_by_source": dict(sorted(Counter(r["source_class"] for r in main_records).items())),
        "primer_sample_status": dict(sorted(Counter(r["status"] for r in primer_summary).items())),
    }
    tmp_sum = args.out / "target_summary.json.tmp"
    tmp_sum.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp_sum.replace(args.out / "target_summary.json")

    print("[Target 50bp]", summary["all_50bp_by_source"])
    print("[Target MAIN]", summary["main_by_source"])
    print("[OUT]", args.out / "index.html")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
