#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Filter RNA-seq 50 bp breakpoints into MAIN / 50bp tables and render an RNA-seq-only interactive HTML report."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import List, Optional, Sequence


HERE = Path(__file__).resolve().parent
PREVIEW = ("junction_hpv_20nt", "junction_gap_nt", "junction_human_20nt")


def read_tsv(path: Path) -> List[dict]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def as_int(row: dict, field: str, default: int = 0) -> int:
    val = row.get(field, "")
    return default if val in ("", None, ".") else int(float(val))


def opt_int(row: dict, field: str) -> Optional[int]:
    val = row.get(field, "")
    return None if val in ("", None, ".") else int(float(val))


def support_fragments(row: dict) -> int:
    f = opt_int(row, "supporting_fragments_50bp")
    return f if f is not None else as_int(row, "raw_reads_50bp")


def build_records(rows: Sequence[dict]) -> List[dict]:
    out: List[dict] = []
    for r in rows:
        if as_int(r, "raw_reads_50bp") <= 0:
            continue
        genes = sorted({
            g.strip() for g in (r.get("genes") or "").replace("|", ";").split(";")
            if g.strip() and g.strip() != "INTERGENIC"
        })
        out.append({
            "sample": r["sample"].strip(),
            "hpv": r.get("hpv_type") or r["hpv_ref"].strip(),
            "ref": r["hpv_ref"].strip(),
            "chrom": r["human_chr"].strip(),
            "sides": [r["hpv_breakend_side"].strip(), r["human_breakend_side"].strip()],
            "hpv_pos": as_int(r, "hpv_breakpoint_1based"),
            "human_pos": as_int(r, "human_breakpoint_1based"),
            "genes": genes,
            "reads": [as_int(r, f"raw_reads_{bp}bp") for bp in (30, 40, 50)],
            "unique_seqs": [as_int(r, f"unique_sequences_{bp}bp") for bp in (30, 40, 50)],
            "fragments": opt_int(r, "supporting_fragments_50bp"),
            "support_50bp": support_fragments(r),
            "seq": [r.get(f, "") for f in PREVIEW],
            "preview_status": (r.get("evidence_50bp_status") or "UNAVAILABLE").strip().upper(),
            "breakpoint_id": r.get("breakpoint_id", ""),
        })
    out.sort(key=lambda x: (-x["support_50bp"], -x["unique_seqs"][2], x["sample"], x["chrom"], x["human_pos"]))
    return out


def write_tsv(path: Path, records: Sequence[dict]) -> None:
    fields = [
        "sample", "hpv", "hpv_ref", "hpv_breakend_side", "hpv_breakpoint_1based",
        "human_chr", "human_breakend_side", "human_breakpoint_1based", "genes",
        "rna_reads_30bp", "rna_reads_40bp", "rna_reads_50bp",
        "rna_unique_sequences_50bp", "rna_supporting_fragments_50bp",
        "breakpoint_id", "evidence_50bp_status", *PREVIEW,
    ]
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for r in records:
            writer.writerow([
                r["sample"], r["hpv"], r["ref"], r["sides"][0], r["hpv_pos"],
                r["chrom"], r["sides"][1], r["human_pos"], ";".join(r["genes"]),
                r["reads"][0], r["reads"][1], r["reads"][2],
                r["unique_seqs"][2], r["fragments"] if r["fragments"] is not None else "",
                r["breakpoint_id"], r["preview_status"], *r["seq"],
            ])
    tmp.replace(path)


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rna", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--rna-scope", default="RNA-seq 环状参考融合检测（按原始片段去重）")
    args = p.parse_args()
    csv.field_size_limit(sys.maxsize)

    raw_rows = read_tsv(args.rna)
    full_records = build_records(raw_rows)
    main_records = [r for r in full_records if r["support_50bp"] >= 3 and r["unique_seqs"][2] >= 2]

    args.out.mkdir(parents=True, exist_ok=True)
    template = (HERE / "index.template.html").read_text(encoding="utf-8")
    html = template.replace("<!-- RNA_SCOPE -->", args.rna_scope)
    for token, rows in (("ALL_DATA", full_records), ("MAIN_DATA", main_records)):
        payload = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
        html = html.replace(f"<!-- {token} -->", payload)
    tmp_html = args.out / "index.html.tmp"
    tmp_html.write_text(html, encoding="utf-8")
    tmp_html.replace(args.out / "index.html")
    if args.out.resolve() != HERE:
        for asset in ("app.js", "style.css"):
            shutil.copyfile(HERE / asset, args.out / asset)

    write_tsv(args.out / "RNAseq.50bp.tsv", full_records)
    write_tsv(args.out / "RNAseq.MAIN.tsv", main_records)

    summary = {
        "main_filter_criteria": "supporting_fragments_50bp >= 3 (fallback raw_reads_50bp) AND unique_sequences_50bp >= 2",
        "all_50bp_total": len(full_records),
        "main_total": len(main_records),
        "samples_with_50bp": len({r["sample"] for r in full_records}),
        "samples_with_main": len({r["sample"] for r in main_records}),
        "main_by_hpv": dict(sorted(Counter(r["hpv"] for r in main_records).items())),
    }
    tmp_sum = args.out / "rnaseq_summary.json.tmp"
    tmp_sum.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp_sum.replace(args.out / "rnaseq_summary.json")

    print(f"[RNAseq 50bp] total={len(full_records)} | [RNAseq MAIN] total={len(main_records)}")
    print("[OUT]", args.out / "index.html")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
