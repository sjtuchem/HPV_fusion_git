#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compare fusion breakpoints within paired samples and render TSV and HTML reports."""

from __future__ import annotations

import argparse
import csv
from html import escape
import json
import re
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
    control = re.fullmatch(r"(?:Cell)?Control(.+)", text, re.IGNORECASE)
    if control:
        return "ControL" + control[1]
    patient = re.fullmatch(
        r"(?:Target|Tissue|Cell|Patient)*([A-Za-z]?[0-9]+(?:[-@][0-9]+)*)@?",
        text, re.IGNORECASE,
    )
    if patient:
        return "Patient" + patient[1].upper()
    return text[6:] if text.startswith("Tissue") else text


def right_sample_key(sample: str) -> str:
    # A control remains a separate sample even if both methods use the same label.
    return "method2:" + sample if sample.startswith("ControL") else sample


def right_breakpoints(groups: dict) -> dict:
    return {(right_sample_key(key[0]), *key[1:]): rows for key, rows in groups.items()}


def load_samples(path: Path) -> Dict[str, str]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        lines = (line.rstrip("\r\n") for line in handle if line.strip() and not line.lstrip().startswith("#"))
        if path.suffix == ".txt":
            names = (line.strip() for line in lines)
        else:
            reader = csv.DictReader(lines, delimiter="\t")
            fields = reader.fieldnames or []
            column = next((name for name in ("sample", "sample_id") if name in fields), None)
            if column is None:
                raise ValueError(f"{path}: expected a sample or sample_id column")
            names = (
                (row.get(column) or "").strip() for row in reader
                if "enabled" not in fields or (row.get("enabled") or "").strip() == "1"
            )
        return index_samples(names, path)


def index_samples(names: Iterable[str], source: Path) -> Dict[str, str]:
    samples = {}
    for name in names:
        sample = normalize_sample(name)
        if not sample or sample in samples:
            raise ValueError(f"{source}: empty or duplicate normalized sample ID {sample!r}")
        samples[sample] = name
    return samples


def sample_pairing(left: Dict[str, str], right: Dict[str, str]) -> dict:
    return {
        "paired": [(sample, left[sample], right[sample]) for sample in sorted(left.keys() & right.keys())],
        "left_unpaired": [(sample, left[sample]) for sample in sorted(left.keys() - right.keys())],
        "right_unpaired": [(sample, right[sample]) for sample in sorted(right.keys() - left.keys())],
    }


def write_sample_pairing(path: Path, pairing: dict) -> None:
    tmp = path.with_suffix(".tsv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "method1_sample", "method2_sample", "pairing_status"])
        writer.writerows((*row, "paired") for row in pairing["paired"])
        writer.writerows((sample, name, "", "left_unpaired") for sample, name in pairing["left_unpaired"])
        writer.writerows((sample.removeprefix("method2:"), "", name, "right_unpaired") for sample, name in pairing["right_unpaired"])
    tmp.replace(path)


def breakpoint_key(row: dict) -> BreakpointKey:
    return (
        normalize_sample(row["sample"]),
        row["hpv_ref"].strip(),
        row["hpv_breakend_side"].strip(),
        row["human_chr"].strip(),
        row["human_breakend_side"].strip(),
        normalize_circular_pos(as_int(row, "hpv_breakpoint_1based"), opt_int(row, "hpv_ref_length")),
        as_int(row, "human_breakpoint_1based"),
    )


def load_purified_table(path: Path, primer_path: Optional[Path] = None):
    settings_path = path.parent / "umi_purify_summary.json"
    settings = json.loads(settings_path.read_text(encoding="utf-8")) if settings_path.is_file() else {}
    if primer_path is None and settings.get("main_tsv"):
        main_path = Path(settings["main_tsv"])
        if not main_path.is_absolute() and not main_path.is_file():
            main_path = path.parent / main_path
        candidate = main_path.parent / "HPV16_226.all.events.tsv"
        if candidate.is_file():
            primer_path = candidate
    primer_reads = {}
    if primer_path is not None:
        for key, rows in load_primer_table(primer_path)[0].items():
            for row in rows:
                primer_reads[key, row["event_id"]] = row.get("raw_read_end_support", "")

    regular, primer = defaultdict(list), defaultdict(list)
    purity = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {*KEY_FIELDS, "target_source_class", "v5_reads_50bp", "primer_event_ids"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing Purify columns {', '.join(sorted(missing))}")
        for row in reader:
            key = breakpoint_key(row)
            if key in purity:
                raise ValueError(f"{path}: duplicate purified breakpoint {key}")
            shared = opt_int(row, "shared_umi_count")
            total = opt_int(row, "total_umi_count")
            pct = row.get("shared_umi_pct")
            purity[key] = {
                "pass": row.get("purify_status", "PASS") == "PASS",
                "pct": (
                    float(pct) if pct not in (None, "", ".")
                    else round(100 * shared / total, 2) if total and shared is not None else None
                ),
                "exclusive_ok": (
                    not shared or (opt_int(row, "exclusive_umi_count") or 0) >= settings.get("min_exclusive_umi", 0)
                ),
            }
            source = row["target_source_class"]
            if source in ("v5_only", "v5_and_primer"):
                regular[key].append({
                    "hpv_type": row["hpv"],
                    "genes": row["genes"],
                    "hpv_ref_length": row.get("hpv_ref_length"),
                    "event_id": row["v5_event_ids"],
                    "raw_reads_50bp": row["v5_reads_50bp"],
                    "supporting_fragments_50bp": row["v5_supporting_fragments_50bp"],
                    "corrected_umi_families_50bp": row["v5_corrected_umi_50bp"],
                    "low_quality_umi_families_attached_50bp": row["v5_low_quality_umi_attached_50bp"],
                    "evidence_50bp_status": row.get("v5_evidence_50bp_status", ""),
                    **{field: row.get(f"v5_{field}", "") for field in PREVIEW},
                })
            if source in ("primer_only", "v5_and_primer"):
                event_ids = row["primer_event_ids"].split(";")
                fragments, umis, previews = (
                    dict(item.rsplit(":", 1) for item in row.get(column, "").split(";") if ":" in item)
                    for column in ("primer_fragments_by_event", "primer_corrected_umis_by_event", "primer_junction_previews_by_event")
                )
                for event in filter(None, event_ids):
                    seq = dict(zip(PREVIEW, previews.get(event, "").split("|")))
                    primer[key].append({
                        "genes": row.get("genes", ""),
                        "event_id": event,
                        "raw_read_end_support": primer_reads.get((key, event), ""),
                        "target_type": row["hpv"],
                        "supporting_fragments": fragments.get(event, ""),
                        "quality_aware_corrected_umi_families": umis.get(event, ""),
                        **seq,
                    })
            if key not in regular and key not in primer:
                raise ValueError(f"{path}: no recognized source evidence for {key}")
    return dict(regular), dict(primer), purity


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
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = set(KEY_FIELDS) - fields
        if missing or not {read_col, frag_col} & fields:
            raise ValueError(f"{path}: expected breakpoint keys and {read_col} or {frag_col}")
        for row in reader:
            if max(as_int(row, read_col), opt_int(row, frag_col) or 0) <= 0:
                continue
            grouped[breakpoint_key(row)].append(row)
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


def coordinate_neighbors(left_keys, right_keys, hpv_lengths, tolerance):
    right_by_bucket: Dict[Tuple[str, ...], List[BreakpointKey]] = defaultdict(list)
    for rk in right_keys:
        right_by_bucket[rk[:5]].append(rk)

    near_neighbors_l: Dict[BreakpointKey, List[BreakpointKey]] = defaultdict(list)
    near_neighbors_r: Dict[BreakpointKey, List[BreakpointKey]] = defaultdict(list)
    for lk in left_keys:
        ref_len = hpv_lengths.get(lk[1])
        for rk in right_by_bucket.get(lk[:5], ()):
            if circular_distance(lk[5], rk[5], ref_len) <= tolerance and abs(lk[6] - rk[6]) <= tolerance:
                near_neighbors_l[lk].append(rk)
                near_neighbors_r[rk].append(lk)

    return near_neighbors_l, near_neighbors_r


def pair_breakpoints(
    target_v5: Dict[BreakpointKey, List[dict]],
    target_primer: Dict[BreakpointKey, List[dict]],
    rna: Dict[BreakpointKey, List[dict]],
    tolerance: int = 1,
    *,
    right_primer: Optional[Dict[BreakpointKey, List[dict]]] = None,
) -> List[Tuple[str, Optional[BreakpointKey], Optional[BreakpointKey], str, str, str]]:
    """Pair target and RNA-seq breakpoints: exact match first, then unique +-1 bp sequence-verified match."""
    left_keys = set(target_v5) | set(target_primer)
    right_primer = right_primer or {}
    right_keys = set(rna) | set(right_primer)
    hpv_lengths = collect_hpv_ref_lengths(target_v5, rna)
    results: List[Tuple[str, Optional[BreakpointKey], Optional[BreakpointKey], str, str, str]] = []

    exact_keys = sorted(left_keys & right_keys)
    matched_left: Set[BreakpointKey] = set(exact_keys)
    matched_right: Set[BreakpointKey] = set(exact_keys)

    for k in exact_keys:
        lp, l_ver = side_previews(target_v5.get(k, ()), target_primer.get(k, ()))
        rp, r_ver = side_previews(rna.get(k, ()), right_primer.get(k, ()))
        if lp and rp and any_preview_matches(lp, rp, tolerance):
            seq_status = "VERIFIED_50BP" if (l_ver and r_ver) else "PREVIEW_MATCH_TIER_UNVERIFIED"
        else:
            seq_status = "REVIEW"
        results.append(("shared_exact", k, k, "exact", seq_status, ""))

    rem_left = sorted(left_keys - matched_left)
    rem_right = sorted(right_keys - matched_right)

    near_neighbors_l, near_neighbors_r = coordinate_neighbors(rem_left, rem_right, hpv_lengths, tolerance)

    paired_near_l: Set[BreakpointKey] = set()
    paired_near_r: Set[BreakpointKey] = set()
    for lk, rks in sorted(near_neighbors_l.items()):
        if len(rks) != 1:
            continue
        rk = rks[0]
        if len(near_neighbors_r[rk]) != 1:
            continue
        lp, l_ver = side_previews(target_v5.get(lk, ()), target_primer.get(lk, ()))
        rp, r_ver = side_previews(rna.get(rk, ()), right_primer.get(rk, ()))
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
    *,
    pairing: dict,
    right_primer: Optional[Dict[BreakpointKey, List[dict]]] = None,
    right_is_purified: bool = False,
) -> List[dict]:
    right_primer = right_primer or {}
    pairing_status = {sample: status for status, rows in pairing.items() for sample, *_ in rows}
    names = {
        sample: [left, right] for sample, left, right in pairing["paired"]
    }
    names.update({sample: [name, ""] for sample, name in pairing["left_unpaired"]})
    names.update({sample: ["", name] for sample, name in pairing["right_unpaired"]})
    records: List[dict] = []
    for kind, left, right, coord_match, seq_status, note in pair_breakpoints(
        target_v5, target_primer, rna, tolerance, right_primer=right_primer
    ):
        k = left or right
        assert k is not None
        v5_rows = target_v5.get(left, []) if left else []
        sp_rows = target_primer.get(left, []) if left else []
        rna_rows = rna.get(right, []) if right else []

        right_sp_rows = right_primer.get(right, []) if right else []
        rna_previews, _ = side_previews(rna_rows, right_sp_rows)
        status = pairing_status[k[0]]
        if status != "paired":
            kind = status
            coord_match = status
        types = {r["hpv_type"] for r in v5_rows + rna_rows if r.get("hpv_type")}
        types.update(r.get("target_type") or "HPV16" for r in sp_rows + right_sp_rows)
        genes = sorted({
            g.strip()
            for r in v5_rows + rna_rows + sp_rows + right_sp_rows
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
            "sample": k[0].removeprefix("method2:"),
            "sample_names": names[k[0]],
            "pairing_status": status,
            "hpv": "/".join(sorted(types)) or k[1],
            "ref": k[1],
            "chrom": k[3],
            "sides": [k[2], k[4]],
            "genes": genes,
            "target": [left[5], left[6]] if left else None,
            "rna": [right[5], right[6]] if right else None,
            "v5": summarize_regular(v5_rows, include_umi=True),
            "seq": summarize_regular(rna_rows, include_umi=right_is_purified),
            "right_primer": [{field: row.get(field, "") for field in PRIMER_FIELDS} for row in right_sp_rows],
            "right_source_class": (
                target_source_class(bool(rna_rows), bool(right_sp_rows)) if right_is_purified
                else "rna" if rna_rows else "none"
            ),
            "primer": primers,
            "coordinate_match": coord_match,
            "sequence_status": seq_status,
            "note": note,
        })
    return records


def summarize_comparison_records(records: Sequence[dict]) -> dict:
    counts = dict(sorted(Counter(r["kind"] for r in records).items()))
    records = [r for r in records if r["pairing_status"] == "paired"]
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
        "method1_unpaired_breakpoints": counts.get("left_unpaired", 0),
        "method2_unpaired_breakpoints": counts.get("right_unpaired", 0),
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
        "method1_sample", "method2_sample", "pairing_status",
    ]
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for r in records:
            v5, seq, sp = r["v5"], r["seq"], r["primer"]
            writer.writerow([
                r["sample"], r["kind"], r["target_source_class"], r["hpv"], r["ref"], r["chrom"],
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
                *r["sample_names"], r["pairing_status"],
            ])
    tmp.replace(path)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    left = p.add_mutually_exclusive_group(required=True)
    left.add_argument("--target", type=Path, help="Legacy Target v5 50 bp TSV")
    left.add_argument("--purified", type=Path, help="Method 1 Target.MAIN.purified.tsv or report export")
    right = p.add_mutually_exclusive_group(required=True)
    right.add_argument("--rna", type=Path, help="Method 2 RNA-seq 50 bp TSV")
    right.add_argument("--right-purified", type=Path, help="Method 2 Target.MAIN.purified.tsv or report export")
    p.add_argument("--purified-primer", type=Path, help="Optional HPV16:226 raw read counts for method 1")
    p.add_argument("--right-purified-primer", type=Path, help="Optional HPV16:226 raw read counts for method 2")
    p.add_argument("--method1-samples", type=Path, help="Method 1 sample TSV (default: samples.analyzed.tsv next to input)")
    p.add_argument("--rna-result-dir", type=Path, help="Per-sample RNA-seq results for sample discovery")
    p.add_argument("--method2-samples", type=Path, help="Method 2 sample TSV (default: samples.analyzed.tsv next to input)")
    p.add_argument("--method1-label")
    p.add_argument("--method2-label")
    p.add_argument("--primer", type=Path, help="HPV16_226.all.events.tsv from summarize_hpv16_226.py")
    p.add_argument("--primer-summary", type=Path, help="HPV16_226.sample_summary.tsv (optional consistency check)")
    p.add_argument("--out", type=Path, required=True, help="Output directory for HTML and TSV reports")
    p.add_argument("--target-scope", help="Scope label shown in HTML banner")
    p.add_argument("--tolerance", type=int, default=1, help="Coordinate tolerance in bp for sequence-verified near matches")
    args = p.parse_args()
    if args.tolerance < 0:
        p.error("--tolerance must be nonnegative")
    if args.purified and (args.primer or args.primer_summary):
        p.error("A purified input already includes its retained primer events")
    if args.right_purified and not args.purified:
        p.error("--right-purified requires --purified")
    if (args.purified_primer and not args.purified) or (args.right_purified_primer and not args.right_purified):
        p.error("Purify primer read counts require a corresponding Purify input")
    return args


def target_main(row: dict) -> bool:
    return support_count_50bp(row) >= 3 and corrected_umi_50bp(row) >= 2


def primer_main(row: dict) -> bool:
    return as_int(row, "supporting_fragments") >= 3 and as_int(row, "quality_aware_corrected_umi_families") >= 2


def rna_main(row: dict) -> bool:
    return support_count_50bp(row) >= 3 and as_int(row, "unique_sequences_50bp") >= 2


def browser_side(regular, primer, purity, is_target):
    nodes = []
    for key in sorted(regular.keys() | primer.keys()):
        evidence = []
        for row in regular.get(key, ()):
            evidence.append({
                "data": summarize_regular([row], include_umi=is_target),
                "reads": opt_int(row, "raw_reads_50bp"),
                "umi": corrected_umi_50bp(row) if is_target else None,
                "support": support_count_50bp(row),
                "main": target_main(row) if is_target else rna_main(row),
                "preview": extract_preview(row),
                "verified": preview_status(row) == "VERIFIED",
                "hpv": row.get("hpv_type", ""),
                "genes": row.get("genes", "") or "",
            })
        for row in primer.get(key, ()):
            preview = extract_preview(row)
            evidence.append({
                "primer": True,
                "data": {field: row.get(field, "") for field in PRIMER_FIELDS},
                "reads": opt_int(row, "raw_read_end_support"),
                "umi": opt_int(row, "quality_aware_corrected_umi_families"),
                "main": primer_main(row),
                "preview": preview,
                "verified": bool(preview),
                "hpv": row.get("target_type") or "HPV16",
                "genes": row.get("genes", "") or "",
            })
        nodes.append({"key": key, "evidence": evidence, "purity": purity.get(key)})
    return nodes


def browser_comparison(left, left_primer, right, right_primer, tolerance, *, left_purity=None, right_purity=None):
    sides = [
        browser_side(left, left_primer, left_purity or {}, True),
        browser_side(right, right_primer, right_purity or {}, right_purity is not None),
    ]
    indexes = [{node["key"]: i for i, node in enumerate(side)} for side in sides]
    lengths = collect_hpv_ref_lengths(left, right)
    neighbors, _ = coordinate_neighbors(indexes[0], indexes[1], lengths, tolerance)
    edges = []
    for left_key, left_index in indexes[0].items():
        candidates = set(neighbors.get(left_key, []))
        if left_key in indexes[1]:
            candidates.add(left_key)
        for right_key in sorted(candidates):
            right_index = indexes[1][right_key]
            matches = [
                (i, j)
                for i, a in enumerate(sides[0][left_index]["evidence"]) if a["preview"]
                for j, b in enumerate(sides[1][right_index]["evidence"]) if b["preview"]
                and previews_match(a["preview"], b["preview"], tolerance)
            ]
            edges.append((left_index, right_index, left_key == right_key, matches))
    return {"sides": sides, "edges": edges}


def render_report(out: Path, browser_data: dict, settings: dict) -> None:
    template = (HERE / "index.template.html").read_text(encoding="utf-8")
    report = template.replace("<!-- TARGET_SCOPE -->", escape(settings["scope"]))
    if settings["purified"]:
        columns = ["方法1 v5 reads", "方法1 v5 校正 UMI", "方法1 专项片段", "方法1 专项校正 UMI"]
        columns += (
            ["方法2 v5 reads", "方法2 v5 校正 UMI", "方法2 专项片段", "方法2 专项校正 UMI"]
            if settings["right_purified"] else ["方法2 RNA-seq reads", "方法2 RNA-seq 独立片段"]
        )
    else:
        columns = ["v5 50 bp reads", "v5 50 bp 校正 UMI", "226 专项片段", "226 专项校正 UMI",
                   "RNA-seq 50 bp reads", "常规靶向独立片段", "RNA-seq 独立片段"]
    report = report.replace("<!-- SUPPORT_COLUMNS -->", "".join(f"<th>{column}</th>" for column in columns))
    for token, data in (("BROWSER_DATA", browser_data), ("SETTINGS", settings)):
        payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
        report = report.replace(f"<!-- {token} -->", payload)
    tmp = out / "index.html.tmp"
    tmp.write_text(report, encoding="utf-8")
    tmp.replace(out / "index.html")
    if out.resolve() != HERE:
        for asset in ("app.js", "interactive_compare.js", "style.css"):
            shutil.copyfile(HERE / asset, out / asset)


def write_summary(out: Path, summary: dict) -> None:
    temporary = out / "comparison_summary.json.tmp"
    temporary.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temporary.replace(out / "comparison_summary.json")


def paired_samples(args) -> dict:
    samples = []
    for index, (manifest, purified, input_path) in enumerate((
        (args.method1_samples, args.purified, args.purified or args.target),
        (args.method2_samples, args.right_purified, args.right_purified or args.rna),
    ), 1):
        path = manifest or input_path.parent / "samples.analyzed.tsv"
        if path.is_file():
            samples.append(load_samples(path))
            continue
        if manifest is None:
            root = None
            artifact = "fusion_events.final.tsv" if purified else "fusion_events.breakpoint_merged.tsv"
            if purified:
                summary = purified.parent / "umi_purify_summary.json"
                if summary.is_file():
                    result_dir = json.loads(summary.read_text(encoding="utf-8")).get("target_result_dir")
                    if result_dir:
                        root = Path(result_dir)
            elif index == 2:
                root = args.rna_result_dir or input_path.parent.parent / "1.HPV-RNAseq"
            if root and root.is_dir():
                names = sorted(
                    sample.name for sample in root.iterdir()
                    if (sample / "final" / f"{sample.name}.{artifact}").is_file()
                )
                if names:
                    print(f"[SAMPLES] Method {index}: {len(names)} samples from {root}")
                    samples.append(index_samples(names, root))
                    continue
        raise ValueError(f"Method {index} sample TSV missing: {path}. Supply --method{index}-samples, including samples with zero events.")
    return sample_pairing(samples[0], {right_sample_key(key): name for key, name in samples[1].items()})


def validate_sample_coverage(pairing: dict, left: tuple, right: tuple) -> None:
    paired = {row[0] for row in pairing["paired"]}
    for index, groups, status in ((1, left, "left_unpaired"), (2, right, "right_unpaired")):
        known = paired | {row[0] for row in pairing[status]}
        missing = {key[0] for group in groups for key in group} - known
        if missing:
            raise ValueError(f"Method {index} sample TSV omits event samples: {', '.join(sorted(missing))}")


def rna_main_groups(rna):
    return filter_groups(rna, rna_main)


def write_method_comparison(path: Path, records: Sequence[dict]) -> None:
    fields = ["sample", "method1_sample", "method2_sample", "pairing_status", "classification",
              "hpv", "reference", "human_chr", "hpv_breakend_side", "human_breakend_side", "genes",
              "coordinate_match", "sequence_status", "note"]
    side_fields = ["hpv_pos", "human_pos", "source_class", "reads_50bp", "fragments_50bp",
                   "corrected_umi_50bp", "regular_event_ids", "primer_event_ids",
                   "primer_fragments_by_event", "primer_corrected_umis_by_event"]
    tmp = path.with_suffix(".tsv.tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields + [f"method{side}_{field}" for side in (1, 2) for field in side_fields])
        for r in records:
            row = [r["sample"], *r["sample_names"], r["pairing_status"], r["kind"],
                   r["hpv"], r["ref"], r["chrom"], *r["sides"], ";".join(r["genes"]),
                   r["coordinate_match"], r["sequence_status"], r["note"]]
            for coords, source, regular, primer in (
                (r["target"], r["target_source_class"], r["v5"], r["primer"]),
                (r["rna"], r["right_source_class"], r["seq"], r["right_primer"]),
            ):
                row.extend([
                    *(coords or ("", "")), source, regular["reads"][2] if regular else "",
                    regular["fragments"] if regular else "", (regular or {}).get("umi", [None] * 3)[2],
                    regular["ids"] if regular else "",
                    ";".join(item["event_id"] for item in primer),
                    ";".join(f'{item["event_id"]}:{item["supporting_fragments"]}' for item in primer),
                    ";".join(f'{item["event_id"]}:{item["quality_aware_corrected_umi_families"]}' for item in primer),
                ])
            writer.writerow(row)
    tmp.replace(path)


def compare_purified(args, pairing: dict, settings: dict) -> int:
    left, left_primer, left_purity = load_purified_table(args.purified, args.purified_primer)
    if args.right_purified:
        right, right_primer, right_purity = load_purified_table(args.right_purified, args.right_purified_primer)
    else:
        right, right_primer, right_purity = load_regular_table(args.rna), {}, None
    right, right_primer = right_breakpoints(right), right_breakpoints(right_primer)
    if right_purity is not None:
        right_purity = right_breakpoints(right_purity)
    validate_sample_coverage(pairing, (left, left_primer), (right, right_primer))
    interactive = browser_comparison(
        left, left_primer, right, right_primer, args.tolerance,
        left_purity=left_purity, right_purity=right_purity,
    )

    def passed(groups, purity):
        return {key: rows for key, rows in groups.items() if purity[key]["pass"]}

    left, left_primer = passed(left, left_purity), passed(left_primer, left_purity)
    if right_purity is not None:
        right, right_primer = passed(right, right_purity), passed(right_primer, right_purity)

    def compare(right_groups, main_only):
        return build_records(
            filter_groups(left, target_main) if main_only else left,
            filter_groups(left_primer, primer_main) if main_only else left_primer,
            filter_groups(right_groups, target_main if args.right_purified else rna_main) if main_only else right_groups,
            args.tolerance, pairing=pairing,
            right_primer=filter_groups(right_primer, primer_main) if main_only else right_primer,
            right_is_purified=bool(args.right_purified),
        )

    args.out.mkdir(parents=True, exist_ok=True)
    write_sample_pairing(args.out / "Comparison.sample_pairing.tsv", pairing)
    full_records = [] if args.right_purified else compare(right, False)
    main_records = compare(right, True)
    write_method_comparison(args.out / "Comparison.MAIN.tsv", main_records)
    summary = {
        "methods": settings["methods"],
        "sample_pairing": pairing,
        "main": summarize_comparison_records(main_records),
    }
    if not args.right_purified:
        write_method_comparison(args.out / "Comparison.50bp.tsv", full_records)
        summary["all_50bp"] = summarize_comparison_records(full_records)
    for key in ("main", "all_50bp"):
        if key in summary:
            for old, new in (
                ("target_total", "method1_paired_breakpoints"), ("rna_total", "method2_paired_breakpoints"),
                ("target_validated_by_rna_rate", "method1_overlap_rate"), ("rna_detected_by_target_rate", "method2_overlap_rate"),
                ("target_source_class_counts", "method1_source_class_counts"),
                ("shared_by_target_source_class", "shared_by_method1_source_class"),
            ):
                summary[key][new] = summary[key].pop(old)
    write_summary(args.out, summary)
    render_report(args.out, interactive, settings)
    print("[MAIN]", summary["main"]["counts"])
    return 0


def main() -> int:
    args = parse_args()
    csv.field_size_limit(sys.maxsize)

    pairing = paired_samples(args)
    settings = {
        "methods": [
            args.method1_label or ("Target Purify UMI" if args.purified else "靶向"),
            args.method2_label or ("Target Purify UMI" if args.right_purified else "RNA-seq"),
        ],
        "scope": args.target_scope or (
            "两套 Target Purify UMI 结果" if args.right_purified
            else "Target Purify UMI 与 RNA-seq" if args.purified
            else "Target Analysis 与 RNA-seq"
        ),
        "purified": bool(args.purified),
        "right_purified": bool(args.right_purified),
        "pairing": pairing,
        "tolerance": args.tolerance,
    }
    print("[SAMPLES]", {status: len(samples) for status, samples in pairing.items()})
    if args.purified:
        return compare_purified(args, pairing, settings)
    target_v5 = load_regular_table(args.target, min_bp=50)
    target_primer, primer_summary = (
        load_primer_table(args.primer, args.primer_summary, min_human_exact=50)
        if args.primer else ({}, [])
    )
    rna = right_breakpoints(load_regular_table(args.rna, min_bp=50))
    validate_sample_coverage(pairing, (target_v5, target_primer), (rna,))
    args.out.mkdir(parents=True, exist_ok=True)
    write_sample_pairing(args.out / "Comparison.sample_pairing.tsv", pairing)

    full_records = build_records(target_v5, target_primer, rna, tolerance=args.tolerance, pairing=pairing)
    full_v5_records = build_records(target_v5, {}, rna, tolerance=args.tolerance, pairing=pairing)
    full_primer_records = build_records({}, target_primer, rna, tolerance=args.tolerance, pairing=pairing)

    main_v5 = filter_groups(target_v5, target_main)
    main_primer = filter_groups(target_primer, primer_main)
    main_rna = rna_main_groups(rna)
    main_records = build_records(main_v5, main_primer, main_rna, tolerance=args.tolerance, pairing=pairing)
    main_v5_records = build_records(main_v5, {}, main_rna, tolerance=args.tolerance, pairing=pairing)
    main_primer_records = build_records({}, main_primer, main_rna, tolerance=args.tolerance, pairing=pairing)

    interactive = browser_comparison(target_v5, target_primer, rna, {}, args.tolerance)
    render_report(args.out, interactive, settings)

    write_target_merged(args.out / "Target.merged.breakpoints.tsv", target_v5, target_primer)
    write_comparison_tsv(args.out / "Comparison.50bp.tsv", full_records)
    write_comparison_tsv(args.out / "Comparison.MAIN.tsv", main_records)
    write_comparison_tsv(args.out / "Comparison.v5_vs_RNA.MAIN.tsv", main_v5_records)
    write_comparison_tsv(args.out / "Comparison.226_vs_RNA.MAIN.tsv", main_primer_records)

    summary = {
        "sample_pairing": pairing,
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
    write_summary(args.out, summary)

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
