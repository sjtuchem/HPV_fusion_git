#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Merge 2.HPV-target (v5 + HPV16:226) breakpoints, compare with newRNAseq, and render HTML/TSV reports.

Self-contained replacement that populates 3.Analysis/index.template.html (matching app.js/style.css)
and exports:
  - Target.merged.breakpoints.tsv
  - Comparison.50bp.tsv
  - Comparison.MAIN.tsv
  - Comparison.v5_vs_RNA.MAIN.tsv
  - Comparison.226_vs_RNA.MAIN.tsv
  - comparison_summary.json
  - index.html (+ copied app.js and style.css when --out differs from script directory)
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple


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
    "primer_specificity_status", *PREVIEW, "junction_hpv_primer_nt",
    "junction_hpv_template_nt", "junction_preview_supporting_fragments",
)

BreakpointKey = Tuple[str, str, str, str, str, int, int]
PreviewTuple = Tuple[str, str, str]


def read_tsv(path: Path) -> List[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def as_int(row: dict, field: str, default: int = 0) -> int:
    value = row.get(field, "")
    if value in ("", None, "."):
        return default
    return int(float(value))


def opt_int(row: dict, field: str) -> Optional[int]:
    value = row.get(field, "")
    if value in ("", None, "."):
        return None
    return int(float(value))


def support_count_50bp(row: dict) -> int:
    """Fragment-deduplicated 50 bp support count (falls back to raw_reads_50bp when unavailable)."""
    frags = opt_int(row, "supporting_fragments_50bp")
    if frags is not None:
        return frags
    return as_int(row, "raw_reads_50bp")


def corrected_umi_50bp(row: dict) -> int:
    """Quality-aware corrected UMI family count at 50 bp (falls back to unique_umi_families_50bp)."""
    val = opt_int(row, "corrected_umi_families_50bp")
    if val is not None:
        return val
    return as_int(row, "unique_umi_families_50bp")


def normalize_circular_pos(pos: int, ref_length: Optional[int]) -> int:
    if ref_length and ref_length > 0 and pos > 0:
        return ((pos - 1) % ref_length) + 1
    return pos


def circular_distance(a: int, b: int, ref_length: Optional[int]) -> int:
    diff = abs(a - b)
    if ref_length and ref_length > 0:
        return min(diff, ref_length - diff)
    return diff


def target_source_class(has_v5: bool, has_primer: bool) -> str:
    if has_v5 and has_primer:
        return "v5_and_primer"
    if has_v5:
        return "v5_only"
    if has_primer:
        return "primer_only"
    return "none"


def normalize_sample(name: str) -> str:
    text = (name or "").strip()
    return text[6:] if text.startswith("Tissue") else text


def extract_preview(row: dict) -> Optional[PreviewTuple]:
    hpv = (row.get("junction_hpv_20nt") or "").strip().upper()
    gap = (row.get("junction_gap_nt") or "").strip().upper()
    human = (row.get("junction_human_20nt") or "").strip().upper()
    if hpv and human:
        return hpv, gap, human
    # Fallback for raw newRNAseq breakpoint_merged / v5 main tables that store junction_left/right_sequence.
    left = (row.get("junction_left_sequence") or "").strip().upper()
    right = (row.get("junction_right_sequence") or "").strip().upper()
    gseq = (row.get("junction_gap_sequence") or "").strip().upper()
    left_arm = (row.get("junction_left_arm") or "").strip().upper()
    right_arm = (row.get("junction_right_arm") or "").strip().upper()
    if left and right and left_arm == "HPV" and right_arm == "HUMAN":
        return left[-20:], gseq, right[:20]
    return None


def preview_status(row: dict) -> str:
    status = (row.get("evidence_50bp_status") or "").strip().upper()
    if status in ("VERIFIED", "TIER_UNVERIFIED", "UNAVAILABLE"):
        return status
    if extract_preview(row) is None:
        return "UNAVAILABLE"
    # Tables exported without explicit 50 bp verification mark preview tier as unverified.
    return "TIER_UNVERIFIED"


def previews_match(a: PreviewTuple, b: PreviewTuple, max_shift: int = 1) -> bool:
    """Return True if two (hpv_20nt, gap, human_20nt) previews represent the same junction."""
    if a == b:
        return True
    full_a = a[0] + a[1] + a[2]
    full_b = b[0] + b[1] + b[2]
    if not full_a or not full_b:
        return False
    if full_a == full_b:
        return True
    # Core junction window handles +-1 bp microhomology slides cleanly.
    flank = min(15, len(a[0]), len(a[2]), len(b[0]), len(b[2]))
    if flank >= 10:
        core_a = a[0][-flank:] + a[1] + a[2][:flank]
        core_b = b[0][-flank:] + b[1] + b[2][:flank]
        if core_a in full_b or core_b in full_a:
            return True
    # Allow up to 1 mismatch across equal-length shifted alignment within +-max_shift.
    for shift in range(-max_shift, max_shift + 1):
        if shift >= 0:
            sub_a, sub_b = full_a[shift:], full_b[:len(full_a) - shift]
        else:
            sub_a, sub_b = full_a[:len(full_b) + shift], full_b[-shift:]
        overlap = min(len(sub_a), len(sub_b))
        if overlap < 24:
            continue
        mismatches = sum(x != y for x, y in zip(sub_a[:overlap], sub_b[:overlap]))
        if mismatches <= 1:
            return True
    return False


def any_preview_matches(left_previews: Set[PreviewTuple], right_previews: Set[PreviewTuple], max_shift: int = 1) -> bool:
    return any(previews_match(a, b, max_shift) for a in left_previews for b in right_previews)


def load_regular_table(path: Path, min_bp: int = 50) -> Dict[BreakpointKey, List[dict]]:
    grouped: Dict[BreakpointKey, List[dict]] = defaultdict(list)
    read_col = f"raw_reads_{min_bp}bp"
    frag_col = f"supporting_fragments_{min_bp}bp"
    for row in read_tsv(path):
        if max(as_int(row, read_col), opt_int(row, frag_col) or 0) <= 0:
            continue
        hpv_pos = normalize_circular_pos(as_int(row, "hpv_breakpoint_1based"), opt_int(row, "hpv_ref_length"))
        k: BreakpointKey = (
            normalize_sample(row["sample"]),
            row["hpv_ref"].strip(),
            row["hpv_breakend_side"].strip(),
            row["human_chr"].strip(),
            row["human_breakend_side"].strip(),
            hpv_pos,
            as_int(row, "human_breakpoint_1based"),
        )
        grouped[k].append(row)
    return dict(grouped)


def load_primer_table(path: Path, summary_path: Optional[Path] = None, min_human_exact: int = 50) -> Tuple[Dict[BreakpointKey, List[dict]], List[dict]]:
    rows = read_tsv(path)
    summary_rows = read_tsv(summary_path) if summary_path and summary_path.is_file() else []
    if summary_rows:
        expected = Counter({
            row["sample"]: as_int(row, "candidates")
            for row in summary_rows if as_int(row, "candidates") > 0
        })
        observed = Counter(row["sample"] for row in rows)
        if observed != expected:
            raise ValueError("Primer event counts in HPV16_226.all.events.tsv disagree with sample summary.")
    grouped: Dict[BreakpointKey, List[dict]] = defaultdict(list)
    for row in rows:
        if as_int(row, "human_exact_match_bases") < min_human_exact:
            continue
        k: BreakpointKey = (
            normalize_sample(row["sample"]),
            row["target_accession"].strip(),
            "ref_end",
            row["human_chr"].strip(),
            row["human_breakend_side"].strip(),
            as_int(row, "expected_hpv_breakpoint"),
            as_int(row, "human_breakpoint"),
        )
        grouped[k].append(row)
    return dict(grouped), summary_rows


def event_ids_str(rows: Sequence[dict]) -> str:
    ids = sorted({
        item.strip()
        for row in rows
        for field in ("event_id", "breakpoint_id")
        for item in (row.get(field) or "").split(";")
        if item.strip()
    })
    return ";".join(ids)


def summarize_regular(rows: Sequence[dict], include_umi: bool = False) -> Optional[dict]:
    if not rows:
        return None
    best = max(rows, key=lambda r: (support_count_50bp(r), as_int(r, "raw_reads_50bp"), extract_preview(r) is not None))
    preview = extract_preview(best)
    frags = [v for r in rows if (v := opt_int(r, "supporting_fragments_50bp")) is not None]
    out: dict = {
        "reads": [max(as_int(r, f"raw_reads_{bp}bp") for r in rows) for bp in (30, 40, 50)],
        "ids": event_ids_str(rows),
        "seq": list(preview) if preview else ["", "", ""],
        "preview_status": preview_status(best),
        "fragments": max(frags) if frags else None,
    }
    if include_umi:
        out["umi"] = [
            max(
                opt_int(r, f"corrected_umi_families_{bp}bp")
                if opt_int(r, f"corrected_umi_families_{bp}bp") is not None
                else as_int(r, f"unique_umi_families_{bp}bp")
                for r in rows
            )
            for bp in (30, 40, 50)
        ]
        out["raw_umi_50bp"] = max(as_int(r, "unique_umi_families_50bp") for r in rows)
        attached = [v for r in rows if (v := opt_int(r, "low_quality_umi_families_attached_50bp")) is not None]
        out["low_quality_umi_attached_50bp"] = max(attached) if attached else None
    return out


def filter_groups(groups: Dict[BreakpointKey, List[dict]], predicate) -> Dict[BreakpointKey, List[dict]]:
    result: Dict[BreakpointKey, List[dict]] = {}
    for k, rows in groups.items():
        kept = [r for r in rows if predicate(r)]
        if kept:
            result[k] = kept
    return result


def side_previews(v5_rows: Sequence[dict], primer_rows: Sequence[dict]) -> Tuple[Set[PreviewTuple], bool]:
    previews: Set[PreviewTuple] = set()
    has_verified = False
    for r in v5_rows:
        p = extract_preview(r)
        if p:
            previews.add(p)
            if preview_status(r) == "VERIFIED":
                has_verified = True
    for r in primer_rows:
        p = extract_preview(r)
        if p:
            previews.add(p)
            has_verified = True
    return previews, has_verified


def collect_hpv_ref_lengths(
    target_v5: Dict[BreakpointKey, List[dict]],
    rna: Dict[BreakpointKey, List[dict]],
) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    for table in (target_v5, rna):
        for k, rows in table.items():
            ref = k[1]
            if ref in lengths:
                continue
            for r in rows:
                length = opt_int(r, "hpv_ref_length")
                if length and length > 0:
                    lengths[ref] = length
                    break
    return lengths


def pair_breakpoints(
    target_v5: Dict[BreakpointKey, List[dict]],
    target_primer: Dict[BreakpointKey, List[dict]],
    rna: Dict[BreakpointKey, List[dict]],
    tolerance: int = 1,
) -> List[Tuple[str, Optional[BreakpointKey], Optional[BreakpointKey], str, str, str]]:
    """Pair target and RNA-seq breakpoints: exact match first, then unique +-1 bp sequence-verified match."""
    left_keys = set(target_v5) | set(target_primer)
    right_keys = set(rna)
    hpv_lengths = collect_hpv_ref_lengths(target_v5, rna)
    results: List[Tuple[str, Optional[BreakpointKey], Optional[BreakpointKey], str, str, str]] = []

    exact_keys = sorted(left_keys & right_keys)
    matched_left: Set[BreakpointKey] = set(exact_keys)
    matched_right: Set[BreakpointKey] = set(exact_keys)

    for k in exact_keys:
        lp, l_ver = side_previews(target_v5.get(k, ()), target_primer.get(k, ()))
        rp, r_ver = side_previews(rna.get(k, ()), ())
        if lp and rp and any_preview_matches(lp, rp, tolerance):
            seq_status = "VERIFIED_50BP" if (l_ver and r_ver) else "PREVIEW_MATCH_TIER_UNVERIFIED"
        else:
            seq_status = "REVIEW"
        results.append(("shared_exact", k, k, "exact", seq_status, ""))

    rem_left = sorted(left_keys - matched_left)
    rem_right = sorted(right_keys - matched_right)

    # Index remaining right keys by (sample, hpv_ref, hpv_side, chr, human_side)
    right_by_bucket: Dict[Tuple[str, ...], List[BreakpointKey]] = defaultdict(list)
    for rk in rem_right:
        right_by_bucket[rk[:5]].append(rk)

    near_neighbors_l: Dict[BreakpointKey, List[BreakpointKey]] = defaultdict(list)
    near_neighbors_r: Dict[BreakpointKey, List[BreakpointKey]] = defaultdict(list)
    for lk in rem_left:
        ref_len = hpv_lengths.get(lk[1])
        for rk in right_by_bucket.get(lk[:5], ()):
            if circular_distance(lk[5], rk[5], ref_len) <= tolerance and abs(lk[6] - rk[6]) <= tolerance:
                near_neighbors_l[lk].append(rk)
                near_neighbors_r[rk].append(lk)

    paired_near_l: Set[BreakpointKey] = set()
    paired_near_r: Set[BreakpointKey] = set()
    for lk, rks in sorted(near_neighbors_l.items()):
        if len(rks) != 1:
            continue
        rk = rks[0]
        if len(near_neighbors_r[rk]) != 1:
            continue
        lp, l_ver = side_previews(target_v5.get(lk, ()), target_primer.get(lk, ()))
        rp, r_ver = side_previews(rna.get(rk, ()), ())
        if lp and rp and any_preview_matches(lp, rp, tolerance):
            seq_status = "VERIFIED_50BP" if (l_ver and r_ver) else "PREVIEW_MATCH_TIER_UNVERIFIED"
            results.append(("shared_near_sequence", lk, rk, "near_1bp", seq_status, ""))
            paired_near_l.add(lk)
            paired_near_r.add(rk)

    def fmt_coords(keys: Sequence[BreakpointKey]) -> str:
        return "; ".join(f"{x[1]}:{x[5]} / {x[3]}:{x[6]}" for x in sorted(keys))

    for lk in rem_left:
        if lk in paired_near_l:
            continue
        if lk in near_neighbors_l:
            results.append(("left_unresolved", lk, None, "unresolved_near", "REVIEW", fmt_coords(near_neighbors_l[lk])))
        else:
            results.append(("left_only", lk, None, "target_only", "", ""))

    for rk in rem_right:
        if rk in paired_near_r:
            continue
        if rk in near_neighbors_r:
            results.append(("right_unresolved", None, rk, "unresolved_near", "REVIEW", fmt_coords(near_neighbors_r[rk])))
        else:
            results.append(("right_only", None, rk, "rna_only", "", ""))

    results.sort(key=lambda item: (item[0], (item[1] or item[2])))
    return results


def build_records(
    target_v5: Dict[BreakpointKey, List[dict]],
    target_primer: Dict[BreakpointKey, List[dict]],
    rna: Dict[BreakpointKey, List[dict]],
    tolerance: int = 1,
) -> List[dict]:
    records: List[dict] = []
    for kind, left, right, coord_match, seq_status, note in pair_breakpoints(target_v5, target_primer, rna, tolerance):
        k = left or right
        assert k is not None
        v5_rows = target_v5.get(left, []) if left else []
        sp_rows = target_primer.get(left, []) if left else []
        rna_rows = rna.get(right, []) if right else []

        rna_previews = {p for r in rna_rows if (p := extract_preview(r))}
        types = {r["hpv_type"] for r in v5_rows + rna_rows if r.get("hpv_type")}
        if sp_rows:
            types.update({r.get("target_type") or "HPV16" for r in sp_rows})
        genes = sorted({
            g.strip()
            for r in v5_rows + rna_rows
            for g in (r.get("genes") or "").replace("|", ";").split(";")
            if g.strip() and g.strip() != "INTERGENIC"
        })
        primers = []
        for row in sp_rows:
            prev = extract_preview(row)
            primers.append({
                **{field: row.get(field, "") for field in PRIMER_FIELDS},
                "preview_matches_rna": bool(prev and rna_previews and any_preview_matches({prev}, rna_previews, tolerance)),
            })

        records.append({
            "kind": kind,
            "target_source_class": target_source_class(bool(v5_rows), bool(sp_rows)),
            "sample": k[0],
            "hpv": "/".join(sorted(types)) or k[1],
            "ref": k[1],
            "chrom": k[3],
            "sides": [k[2], k[4]],
            "genes": genes,
            "target": [left[5], left[6]] if left else None,
            "rna": [right[5], right[6]] if right else None,
            "v5": summarize_regular(v5_rows, include_umi=True),
            "seq": summarize_regular(rna_rows, include_umi=False),
            "primer": primers,
            "coordinate_match": coord_match,
            "sequence_status": seq_status,
            "note": note,
        })
    return records


def summarize_comparison_records(records: Sequence[dict]) -> dict:
    counts = dict(sorted(Counter(r["kind"] for r in records).items()))
    shared_total = counts.get("shared_exact", 0) + counts.get("shared_near_sequence", 0)
    target_only_total = counts.get("left_only", 0) + counts.get("left_unresolved", 0)
    rna_only_total = counts.get("right_only", 0) + counts.get("right_unresolved", 0)
    target_total = shared_total + target_only_total
    rna_total = shared_total + rna_only_total
    source_classes = dict(sorted(Counter(
        r["target_source_class"] for r in records if r["target_source_class"] != "none"
    ).items()))
    shared_by_source = dict(sorted(Counter(
        r["target_source_class"] for r in records if r["kind"].startswith("shared_")
    ).items()))
    return {
        "counts": counts,
        "shared_total": shared_total,
        "target_total": target_total,
        "rna_total": rna_total,
        "target_validated_by_rna_rate": round(shared_total / target_total, 6) if target_total else None,
        "rna_detected_by_target_rate": round(shared_total / rna_total, 6) if rna_total else None,
        "target_source_class_counts": source_classes,
        "shared_by_target_source_class": shared_by_source,
    }


def write_target_merged(path: Path, target_v5: Dict[BreakpointKey, List[dict]], target_primer: Dict[BreakpointKey, List[dict]]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            *KEY_FIELDS,
            "target_source_class",
            "v5_raw_reads_50bp_max",
            "v5_supporting_fragments_50bp",
            "v5_corrected_umi_50bp_at_max_reads",
            "v5_low_quality_umi_attached_50bp",
            "v5_event_ids",
            "primer_candidate_count",
            "primer_event_ids",
            "primer_fragments_by_event",
            "primer_corrected_umis_by_event",
            "primer_junction_previews_by_event",
        ])
        for k in sorted(set(target_v5) | set(target_primer)):
            v5_rows = target_v5.get(k, [])
            sp_rows = target_primer.get(k, [])
            sup = summarize_regular(v5_rows, include_umi=True)
            writer.writerow([
                *k,
                target_source_class(bool(v5_rows), bool(sp_rows)),
                sup["reads"][-1] if sup else "",
                sup["fragments"] if (sup and sup["fragments"] is not None) else "",
                sup["umi"][-1] if sup else "",
                sup["low_quality_umi_attached_50bp"] if (sup and sup.get("low_quality_umi_attached_50bp") is not None) else "",
                event_ids_str(v5_rows),
                len(sp_rows),
                event_ids_str(sp_rows),
                ";".join(f'{r["event_id"]}:{r["supporting_fragments"]}' for r in sp_rows),
                ";".join(f'{r["event_id"]}:{r["quality_aware_corrected_umi_families"]}' for r in sp_rows),
                ";".join(r["event_id"] + ":" + "|".join(r.get(f, "") for f in PREVIEW) for r in sp_rows),
            ])
    tmp.replace(path)


def write_comparison_tsv(path: Path, records: Sequence[dict]) -> None:
    fields = [
        "sample", "classification", "target_source_class", "hpv", "reference", "human_chr",
        "hpv_breakend_side", "human_breakend_side",
        "target_hpv", "target_human", "rna_hpv", "rna_human", "genes",
        "v5_reads_50bp", "v5_corrected_umi_50bp", "v5_low_quality_umi_attached_50bp", "target_fragments_50bp",
        "rna_reads_50bp", "rna_fragments_50bp",
        "coordinate_match", "sequence_status", "note",
        "primer_event_ids", "primer_fragments_by_event", "primer_corrected_umis_by_event",
    ]
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for r in records:
            v5, seq, sp = r["v5"], r["seq"], r["primer"]
            writer.writerow([
                "Tissue" + r["sample"], r["kind"], r["target_source_class"], r["hpv"], r["ref"], r["chrom"],
                r["sides"][0], r["sides"][1],
                r["target"][0] if r["target"] else "", r["target"][1] if r["target"] else "",
                r["rna"][0] if r["rna"] else "", r["rna"][1] if r["rna"] else "",
                ";".join(r["genes"]),
                v5["reads"][2] if v5 else "",
                v5["umi"][2] if (v5 and "umi" in v5) else "",
                v5["low_quality_umi_attached_50bp"] if (v5 and v5.get("low_quality_umi_attached_50bp") is not None) else "",
                v5["fragments"] if (v5 and v5["fragments"] is not None) else "",
                seq["reads"][2] if seq else "",
                seq["fragments"] if (seq and seq["fragments"] is not None) else "",
                r["coordinate_match"], r["sequence_status"], r["note"],
                ";".join(x["event_id"] for x in sp),
                ";".join(str(x["supporting_fragments"]) for x in sp),
                ";".join(str(x["quality_aware_corrected_umi_families"]) for x in sp),
            ])
    tmp.replace(path)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--target", type=Path, required=True, help="Target v5 50 bp TSV from collect_breakpoint_support.py")
    p.add_argument("--primer", type=Path, help="HPV16_226.all.events.tsv from summarize_hpv16_226.py")
    p.add_argument("--primer-summary", type=Path, help="HPV16_226.sample_summary.tsv (optional consistency check)")
    p.add_argument("--rna", type=Path, help="Optional RNA-seq 50 bp TSV from collect_breakpoint_support.py or merged TSV")
    p.add_argument("--out", type=Path, required=True, help="Output directory for HTML and TSV reports")
    p.add_argument("--target-scope", default="逐片段归并导出（v5 常规 + HPV16:226 专项）", help="Scope label shown in HTML banner")
    p.add_argument("--tolerance", type=int, default=1, help="Coordinate tolerance in bp for sequence-verified near matches")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    csv.field_size_limit(sys.maxsize)

    target_v5 = load_regular_table(args.target, min_bp=50)
    target_primer, primer_summary = (
        load_primer_table(args.primer, args.primer_summary, min_human_exact=50)
        if args.primer and args.primer.is_file() else ({}, [])
    )
    rna = load_regular_table(args.rna, min_bp=50) if args.rna and args.rna.is_file() else {}

    full_records = build_records(target_v5, target_primer, rna, tolerance=args.tolerance)
    full_v5_records = build_records(target_v5, {}, rna, tolerance=args.tolerance)
    full_primer_records = build_records({}, target_primer, rna, tolerance=args.tolerance)

    main_v5 = filter_groups(
        target_v5,
        lambda r: support_count_50bp(r) >= 3 and corrected_umi_50bp(r) >= 2,
    )
    main_primer = filter_groups(
        target_primer,
        lambda r: as_int(r, "supporting_fragments") >= 3 and as_int(r, "quality_aware_corrected_umi_families") >= 2,
    )
    main_rna = filter_groups(
        rna,
        lambda r: support_count_50bp(r) >= 3 and as_int(r, "unique_sequences_50bp") >= 2,
    )
    main_records = build_records(main_v5, main_primer, main_rna, tolerance=args.tolerance)
    main_v5_records = build_records(main_v5, {}, main_rna, tolerance=args.tolerance)
    main_primer_records = build_records({}, main_primer, main_rna, tolerance=args.tolerance)

    args.out.mkdir(parents=True, exist_ok=True)
    scope_text = args.target_scope if rna else f"{args.target_scope}（未提供 RNA-seq，仅展示靶向断点）"
    template = (HERE / "index.template.html").read_text(encoding="utf-8")
    html = template.replace("<!-- TARGET_SCOPE -->", scope_text)
    for token, rows in (("ALL_DATA", full_records), ("MAIN_DATA", main_records)):
        payload = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
        html = html.replace(f"<!-- {token} -->", payload)

    tmp_html = args.out / "index.html.tmp"
    tmp_html.write_text(html, encoding="utf-8")
    tmp_html.replace(args.out / "index.html")
    if args.out.resolve() != HERE:
        for asset in ("app.js", "style.css"):
            shutil.copyfile(HERE / asset, args.out / asset)

    write_target_merged(args.out / "Target.merged.breakpoints.tsv", target_v5, target_primer)
    write_comparison_tsv(args.out / "Comparison.50bp.tsv", full_records)
    write_comparison_tsv(args.out / "Comparison.MAIN.tsv", main_records)
    write_comparison_tsv(args.out / "Comparison.v5_vs_RNA.MAIN.tsv", main_v5_records)
    write_comparison_tsv(args.out / "Comparison.226_vs_RNA.MAIN.tsv", main_primer_records)

    summary = {
        "main_filter_criteria": {
            "target_v5": "supporting_fragments_50bp >= 3 (fallback raw_reads_50bp) AND corrected_umi_families_50bp >= 2",
            "target_primer_226": "human_exact_match_bases >= 50 AND supporting_fragments >= 3 AND quality_aware_corrected_umi_families >= 2",
            "rna_seq": "supporting_fragments_50bp >= 3 (fallback raw_reads_50bp) AND unique_sequences_50bp >= 2",
        },
        "target_v5_breakpoints_50bp": len(target_v5),
        "target_primer_breakpoints_50bp": len(target_primer),
        "rna_breakpoints_50bp": len(rna),
        "target_v5_breakpoints_main": len(main_v5),
        "target_primer_breakpoints_main": len(main_primer),
        "rna_breakpoints_main": len(main_rna),
        "all_50bp_counts": dict(sorted(Counter(r["kind"] for r in full_records).items())),
        "main_counts": dict(sorted(Counter(r["kind"] for r in main_records).items())),
        "comparisons": {
            "all_50bp": {
                "v5_vs_rna": summarize_comparison_records(full_v5_records),
                "primer_226_vs_rna": summarize_comparison_records(full_primer_records),
                "combined_target_vs_rna": summarize_comparison_records(full_records),
            },
            "main": {
                "v5_vs_rna": summarize_comparison_records(main_v5_records),
                "primer_226_vs_rna": summarize_comparison_records(main_primer_records),
                "combined_target_vs_rna": summarize_comparison_records(main_records),
            },
        },
        "primer_sample_status": dict(sorted(Counter(r["status"] for r in primer_summary).items())),
    }
    tmp_sum = args.out / "comparison_summary.json.tmp"
    tmp_sum.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp_sum.replace(args.out / "comparison_summary.json")

    print("[50bp combined]", summary["all_50bp_counts"])
    print("[MAIN combined]", summary["main_counts"])
    print("[MAIN v5 vs RNA]", summary["comparisons"]["main"]["v5_vs_rna"]["counts"])
    print("[MAIN 226 vs RNA]", summary["comparisons"]["main"]["primer_226_vs_rna"]["counts"])
    if primer_summary:
        print("[226 samples]", summary["primer_sample_status"])
    print("[OUT ]", args.out / "index.html")
    return 0


if __name__ == "__main__":
    sys.exit(main())
