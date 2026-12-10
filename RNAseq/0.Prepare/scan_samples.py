#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RNAseq-only raw FASTQ directory scanner (does not rely on .xlsx; zero Target coupling).

Scans an RNA-seq raw FASTQ root directory (one subdirectory per sample containing R1/R2 FASTQ.gz)
and writes a 4-column samples.tsv (`sample_id`, `raw_r1`, `raw_r2`, `enabled`) directly for
RNAseq/0.Prepare/00_run_step1_batch.sh without creating a `RNAseq/runs/<name>/` directory.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
RNASEQ_ROOT = HERE.parent
SAFE_SAMPLE_RE = re.compile(r"^[A-Za-z0-9._@+-]+$")


def natural_key(text: str) -> List[object]:
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", text)]


def find_rna_pair(sample_dir: Path) -> Tuple[Optional[Path], Optional[Path], str]:
    patterns = (
        ("*_1.fq.gz", "*_2.fq.gz"),
        ("*_R1.fastq.gz", "*_R2.fastq.gz"),
        ("*_R1.fq.gz", "*_R2.fq.gz"),
        ("*_1.fastq.gz", "*_2.fastq.gz"),
    )
    for p1, p2 in patterns:
        r1s = sorted(p for p in sample_dir.glob(p1) if p.is_file() and not p.name.endswith(".md5"))
        r2s = sorted(p for p in sample_dir.glob(p2) if p.is_file() and not p.name.endswith(".md5"))
        if r1s or r2s:
            if len(r1s) == 1 and len(r2s) == 1 and r1s[0].stat().st_size > 0 and r2s[0].stat().st_size > 0:
                return r1s[0].resolve(), r2s[0].resolve(), "READY"
            return None, None, f"FASTQ_ERROR(pattern={p1},R1={len(r1s)},R2={len(r2s)})"
    return None, None, "FASTQ_NOT_FOUND"

FIELDS = ("sample_id", "raw_r1", "raw_r2", "enabled")
AUDIT_FIELDS = ("sample_id", "status", "enabled", "raw_r1", "raw_r2")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Scan RNA-seq raw FASTQ dir and populate RNAseq/0.Prepare/samples.tsv directly (no runs/ folder)."
    )
    p.add_argument("raw_dir_pos", nargs="?", default="", help="RNA-seq raw FASTQ directory to scan")
    p.add_argument("--rna-raw-dir", "--raw-dir", dest="raw_dir_opt", default="", help="RNA-seq raw FASTQ directory to scan")
    p.add_argument("--out", type=Path, default=HERE / "samples.tsv", help="Output samples.tsv path")
    p.add_argument("--audit-out", default="", help="Audit TSV output path (default: <out>.audit.tsv)")
    p.add_argument("--no-audit", action="store_true", help="Do not write audit TSV file")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--overwrite", action="store_true", help="Overwrite populated --out (saves .bak timestamped copy first)")
    mode.add_argument("--append", action="store_true", help="Append only newly discovered READY sample_ids not already in --out")
    p.add_argument("--use-dot", action="store_true", help="Write '.' for raw_r1/raw_r2 instead of resolved absolute paths")
    p.add_argument("--include", default="", help="Optional regex filter on sample_id to include")
    p.add_argument("--exclude", default="", help="Optional regex filter on sample_id to exclude")
    p.add_argument("--samples", default="", help="Optional comma-separated explicit sample_id list")
    p.add_argument("--dry-run", action="store_true", help="Scan and print summary without writing files")
    return p.parse_args()


def resolve_raw_dir(raw_pos: str, raw_opt: str) -> Path:
    pos = raw_pos.strip()
    opt = raw_opt.strip()
    if pos and opt:
        p_pos = Path(pos).resolve()
        p_opt = Path(opt).resolve()
        if p_pos != p_opt:
            raise SystemExit(f"[ERROR] Conflicting raw dir arguments: positional={pos!r} vs option={opt!r}")
        return p_pos
    chosen = opt or pos
    if not chosen:
        raise SystemExit("[ERROR] Please provide RNA-seq raw dir via positional argument or --rna-raw-dir.")
    resolved = Path(chosen).resolve()
    if not resolved.is_dir():
        raise FileNotFoundError(f"RNA_RAW_DIR not found or not a directory: {resolved}")
    return resolved


def load_existing_active_rows(path: Path) -> Tuple[List[str], Dict[str, Tuple[str, str]]]:
    if not path.exists():
        return [], {}
    lines = [
        raw for raw in path.read_text(encoding="utf-8-sig").splitlines(keepends=True)
        if raw.strip() and not raw.lstrip().startswith("#")
    ]
    if not lines:
        return [], {}
    reader = csv.DictReader(lines, delimiter="\t")
    if reader.fieldnames is None:
        return [], {}
    header = tuple(f.strip() for f in reader.fieldnames)
    if header != FIELDS:
        raise SystemExit(f"[ERROR] Existing file {path} has unexpected header {header}; expected {FIELDS}")
    existing_ids: List[str] = []
    existing_map: Dict[str, Tuple[str, str]] = {}
    for row in reader:
        sid = (row.get("sample_id") or "").strip()
        if not sid:
            continue
        existing_ids.append(sid)
        existing_map[sid] = ((row.get("raw_r1") or "").strip(), (row.get("raw_r2") or "").strip())
    return existing_ids, existing_map


def ensure_trailing_newline(path: Path) -> None:
    if not path.exists() or path.stat().st_size == 0:
        return
    raw = path.read_bytes()
    if not raw.endswith(b"\n"):
        with path.open("ab") as fh:
            fh.write(b"\n")


def main() -> int:
    args = parse_args()
    rna_raw_dir = resolve_raw_dir(args.raw_dir_pos, args.raw_dir_opt)
    include_re = re.compile(args.include) if args.include else None
    exclude_re = re.compile(args.exclude) if args.exclude else None
    only_samples = {s.strip() for s in args.samples.split(",") if s.strip()} if args.samples else None

    sample_rows: List[dict] = []
    audit_rows: List[dict] = []
    ready_samples: List[str] = []
    problem_samples: List[Tuple[str, str]] = []

    for entry in sorted(rna_raw_dir.iterdir(), key=lambda p: natural_key(p.name)):
        if entry.name.startswith(".") or not entry.is_dir():
            continue
        sid = entry.name
        if only_samples is not None and sid not in only_samples:
            continue
        if include_re is not None and not include_re.search(sid):
            continue
        if exclude_re is not None and exclude_re.search(sid):
            continue

        if not SAFE_SAMPLE_RE.fullmatch(sid):
            status = "UNSAFE_SAMPLE_ID"
            problem_samples.append((sid, status))
            audit_rows.append({"sample_id": sid, "status": status, "enabled": "0", "raw_r1": "", "raw_r2": ""})
            continue

        r1, r2, status = find_rna_pair(entry)
        if status == "READY" and r1 is not None and r2 is not None:
            ready_samples.append(sid)
            out_r1 = "." if args.use_dot else str(r1)
            out_r2 = "." if args.use_dot else str(r2)
            sample_rows.append({"sample_id": sid, "raw_r1": out_r1, "raw_r2": out_r2, "enabled": "1"})
            audit_rows.append({"sample_id": sid, "status": "READY", "enabled": "1", "raw_r1": r1.name, "raw_r2": r2.name})
        else:
            problem_samples.append((sid, status))
            audit_rows.append({"sample_id": sid, "status": status, "enabled": "0", "raw_r1": "", "raw_r2": ""})

    out_path = args.out.resolve()
    audit_path = Path(args.audit_out).resolve() if args.audit_out else out_path.with_name(f"{out_path.stem}.audit.tsv")

    print("=" * 68)
    print(f"[RNAseq/0.Prepare scan] Scanned : {rna_raw_dir}")
    print(f"  READY (enabled=1)    : {len(ready_samples)}")
    print(f"  PROBLEM (commented)  : {len(problem_samples)}")
    for sid, st in problem_samples[:15]:
        print(f"    [WARN] {sid}: {st}")
    print("=" * 68)

    if args.dry_run:
        print("[DRY-RUN] No files were written.")
        return 0

    existing_ids, existing_map = load_existing_active_rows(out_path)
    if existing_ids and not (args.overwrite or args.append):
        raise SystemExit(
            f"[ERROR] Output samples table already contains {len(existing_ids)} sample(s): {out_path}\n"
            "        Choose one safe mode:\n"
            "          --append              append only newly discovered samples\n"
            "          --overwrite           save a .bak backup and replace with current scan\n"
            "          --out <new_file.tsv>  write to a different TSV file"
        )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    backup_path: Optional[Path] = None

    if args.append and existing_ids:
        for row in sample_rows:
            sid = row["sample_id"]
            if sid in existing_map:
                old_r1, old_r2 = existing_map[sid]
                if (old_r1, old_r2) != (row["raw_r1"], row["raw_r2"]):
                    print(
                        f"[WARN] Existing sample {sid} kept as ({old_r1}, {old_r2}); "
                        f"current scan found ({row['raw_r1']}, {row['raw_r2']})",
                        file=sys.stderr,
                    )
        new_ready = [r for r in sample_rows if r["sample_id"] not in existing_map]
        new_problems = [(sid, st) for sid, st in problem_samples if sid not in existing_map]
        ensure_trailing_newline(out_path)
        with out_path.open("a", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
            writer.writerows(new_ready)
            for sid, st in new_problems:
                fh.write(f"# [{st}] {sid}\t\t\t0\n")
        print(f"[DONE] Appended {len(new_ready)} new READY sample(s) to: {out_path}")
    else:
        if args.overwrite and existing_ids:
            ts = datetime.now().strftime("%Y%m%d_%H%M%S")
            backup_path = out_path.with_name(f"{out_path.name}.bak.{ts}")
            shutil.copy2(out_path, backup_path)
        with out_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(sample_rows)
            for sid, st in problem_samples:
                fh.write(f"# [{st}] {sid}\t\t\t0\n")
        if backup_path is not None:
            print(f"[BACKUP] Saved previous samples table: {backup_path}")
        print(f"[DONE] Wrote {len(sample_rows)} READY sample(s) to: {out_path}")

    if not args.no_audit:
        audit_path.parent.mkdir(parents=True, exist_ok=True)
        with audit_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=AUDIT_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(audit_rows)
        print(f"[AUDIT] {audit_path}")

    if args.use_dot:
        print(f"[NOTE] Since --use-dot was passed, ensure DATA_LOC=\"{rna_raw_dir}\" in {HERE / 'config.sh'}")
    print(f"[NEXT] cd {HERE} && bash 00_run_step1_batch.sh")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
