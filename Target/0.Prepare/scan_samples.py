#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Target-only raw FASTQ directory scanner (does not rely on .xlsx; zero RNA-seq coupling).

Discovers paired A/B targeted-library subdirectories under a raw directory and writes
a 4-column samples.tsv (`sample_id`, `A_dir`, `B_dir`, `enabled`) directly for Target/1.OTR
without creating a `Target/runs/<name>/` directory.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from collections import defaultdict
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Tuple

HERE = Path(__file__).resolve().parent
TARGET_ROOT = HERE.parent

SAFE_SAMPLE_RE = re.compile(r"^[A-Za-z0-9._@+-]+$")


@dataclass(frozen=True)
class TubeDirInfo:
    rel_dir: str
    abs_dir: Path
    sample_id: str
    tube: str
    r1_files: Tuple[Path, ...]
    r2_files: Tuple[Path, ...]
    r1_md5: Optional[Path]
    r2_md5: Optional[Path]
    mtime: float

    @property
    def fastq_ok(self) -> bool:
        return (
            len(self.r1_files) == 1
            and len(self.r2_files) == 1
            and self.r1_files[0].stat().st_size > 0
            and self.r2_files[0].stat().st_size > 0
        )

    @property
    def md5_ok(self) -> bool:
        return self.r1_md5 is not None and self.r2_md5 is not None


def natural_key(text: str) -> List[object]:
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\d+)", text)]


def parse_target_dirname(dirname: str) -> Optional[Tuple[str, str]]:
    """Extract (sample_id, tube) from a targeted-library directory name, or None if unrecognized."""
    name = dirname.strip()
    if not name or name.startswith("."):
        return None

    if "-Lib" in name:
        tail = name.rsplit("-Lib", 1)[1]
        m = re.match(r"^([A-Za-z0-9._@+-]+?)([AB])$", tail)
        if m:
            sid = m.group(1).rstrip("_-")
            if sid:
                return sid, m.group(2)

    m = re.match(r"^Lib([A-Za-z0-9._@+-]+?)([AB])$", name)
    if m:
        sid = m.group(1).rstrip("_-")
        if sid:
            return sid, m.group(2)

    m = re.match(r"^([A-Za-z0-9._@+-]+)[_-]([AB])$", name)
    if m:
        return m.group(1), m.group(2)

    m = re.match(r"^([A-Za-z0-9._@+-]*[0-9@])([AB])$", name)
    if m:
        return m.group(1), m.group(2)

    return None


def find_md5_sidecar(fastq: Path) -> Optional[Path]:
    for cand in (
        fastq.with_name(fastq.name + ".md5"),
        fastq.with_name(fastq.name + ".md5sum"),
        fastq.parent / "MD5.txt",
    ):
        if cand.is_file() and cand.stat().st_size > 0:
            return cand
    return None


def find_target_fastqs(sample_dir: Path, mate: int) -> Tuple[Path, ...]:
    suffix = f"_R{mate}.fastq.gz"
    return tuple(sorted(
        p for p in sample_dir.iterdir()
        if p.is_file() and p.name.endswith(suffix) and not p.name.endswith(".md5")
    ))


def scan_target_raw_dir(
    raw_dir: Path,
    include_regex: Optional[re.Pattern] = None,
    exclude_regex: Optional[re.Pattern] = None,
    only_samples: Optional[set] = None,
) -> Tuple[Dict[str, Dict[str, List[TubeDirInfo]]], List[Tuple[str, str]]]:
    if not raw_dir.is_dir():
        raise FileNotFoundError(f"TARGET_RAW_DIR not found or not a directory: {raw_dir}")

    grouped: Dict[str, Dict[str, List[TubeDirInfo]]] = defaultdict(lambda: {"A": [], "B": []})
    unrecognized: List[Tuple[str, str]] = []

    for entry in sorted(raw_dir.iterdir(), key=lambda p: natural_key(p.name)):
        if entry.name.startswith(".") or not entry.is_dir():
            continue
        parsed = parse_target_dirname(entry.name)
        if parsed is None:
            unrecognized.append((entry.name, "UNRECOGNIZED_DIR_NAME"))
            continue
        sid, tube = parsed
        if not SAFE_SAMPLE_RE.fullmatch(sid):
            unrecognized.append((entry.name, f"UNSAFE_SAMPLE_ID:{sid}"))
            continue
        if only_samples is not None and sid not in only_samples:
            continue
        if include_regex is not None and not include_regex.search(sid):
            continue
        if exclude_regex is not None and exclude_regex.search(sid):
            continue

        r1s = find_target_fastqs(entry, 1)
        r2s = find_target_fastqs(entry, 2)
        r1_md5 = find_md5_sidecar(r1s[0]) if len(r1s) == 1 else None
        r2_md5 = find_md5_sidecar(r2s[0]) if len(r2s) == 1 else None
        grouped[sid][tube].append(TubeDirInfo(
            rel_dir=entry.name,
            abs_dir=entry,
            sample_id=sid,
            tube=tube,
            r1_files=r1s,
            r2_files=r2s,
            r1_md5=r1_md5,
            r2_md5=r2_md5,
            mtime=entry.stat().st_mtime,
        ))

    return grouped, unrecognized

FIELDS = ("sample_id", "A_dir", "B_dir", "enabled")
AUDIT_FIELDS = (
    "sample_id", "status", "enabled",
    "A_dir", "A_r1", "A_r2", "A_md5",
    "B_dir", "B_r1", "B_r2", "B_md5",
    "notes",
)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Scan targeted raw FASTQ dir and populate Target/1.OTR/samples.tsv directly (no runs/ folder)."
    )
    p.add_argument("raw_dir_pos", nargs="?", default="", help="Targeted raw FASTQ directory to scan")
    p.add_argument("--target-raw-dir", "--raw-dir", dest="raw_dir_opt", default="", help="Targeted raw FASTQ directory to scan")
    p.add_argument("--out", type=Path, default=TARGET_ROOT / "1.OTR" / "samples.tsv", help="Output samples.tsv path")
    p.add_argument("--audit-out", default="", help="Audit TSV output path (default: <out>.audit.tsv)")
    p.add_argument("--no-audit", action="store_true", help="Do not write audit TSV file")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--overwrite", action="store_true", help="Overwrite populated --out (saves .bak timestamped copy first)")
    mode.add_argument("--append", action="store_true", help="Append only newly discovered READY sample_ids not already in --out")
    p.add_argument("--prefer-latest", action="store_true", help="Pick latest mtime when duplicate A/B dirs exist")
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
        raise SystemExit("[ERROR] Please provide targeted raw dir via positional argument or --target-raw-dir.")
    return Path(chosen).resolve()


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
        existing_map[sid] = ((row.get("A_dir") or "").strip(), (row.get("B_dir") or "").strip())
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
    target_raw_dir = resolve_raw_dir(args.raw_dir_pos, args.raw_dir_opt)
    include_re = re.compile(args.include) if args.include else None
    exclude_re = re.compile(args.exclude) if args.exclude else None
    only_samples = {s.strip() for s in args.samples.split(",") if s.strip()} if args.samples else None

    grouped, unrecognized = scan_target_raw_dir(target_raw_dir, include_re, exclude_re, only_samples)

    sample_rows: List[dict] = []
    audit_rows: List[dict] = []
    ready_samples: List[str] = []
    problem_samples: List[Tuple[str, str]] = []
    all_ready_have_md5 = True

    for sid in sorted(grouped, key=natural_key):
        a_list = grouped[sid]["A"]
        b_list = grouped[sid]["B"]
        notes: List[str] = []

        def pick_tube(tube_label: str, items: List[TubeDirInfo]) -> Tuple[Optional[TubeDirInfo], Optional[str]]:
            if len(items) == 0:
                return None, f"MISSING_TUBE_{tube_label}"
            if len(items) > 1:
                sorted_items = sorted(items, key=lambda x: x.mtime, reverse=True)
                if args.prefer_latest:
                    notes.append(f"DUPLICATE_{tube_label}_PICKED_LATEST({','.join(x.rel_dir for x in sorted_items)})")
                    return sorted_items[0], None
                notes.append(f"DUPLICATE_{tube_label}({','.join(x.rel_dir for x in sorted_items)})")
                return None, f"DUPLICATE_TUBE_{tube_label}"
            return items[0], None

        a_pick, a_err = pick_tube("A", a_list)
        b_pick, b_err = pick_tube("B", b_list)

        status_parts = [e for e in (a_err, b_err) if e]
        if a_pick is not None and not a_pick.fastq_ok:
            status_parts.append(f"FASTQ_ERROR_A(R1={len(a_pick.r1_files)},R2={len(a_pick.r2_files)})")
        if b_pick is not None and not b_pick.fastq_ok:
            status_parts.append(f"FASTQ_ERROR_B(R1={len(b_pick.r1_files)},R2={len(b_pick.r2_files)})")

        if not status_parts and a_pick is not None and b_pick is not None:
            status = "READY"
            enabled = "1"
            ready_samples.append(sid)
            if not (a_pick.md5_ok and b_pick.md5_ok):
                all_ready_have_md5 = False
                notes.append("MD5_MISSING")
        else:
            status = ";".join(status_parts)
            enabled = "0"
            problem_samples.append((sid, status))

        a_rel = a_pick.rel_dir if a_pick else (a_list[0].rel_dir if a_list else "")
        b_rel = b_pick.rel_dir if b_pick else (b_list[0].rel_dir if b_list else "")

        if status == "READY":
            sample_rows.append({"sample_id": sid, "A_dir": a_rel, "B_dir": b_rel, "enabled": enabled})

        audit_rows.append({
            "sample_id": sid,
            "status": status,
            "enabled": enabled,
            "A_dir": a_rel,
            "A_r1": a_pick.r1_files[0].name if (a_pick and len(a_pick.r1_files) == 1) else f"count={len(a_pick.r1_files) if a_pick else 0}",
            "A_r2": a_pick.r2_files[0].name if (a_pick and len(a_pick.r2_files) == 1) else f"count={len(a_pick.r2_files) if a_pick else 0}",
            "A_md5": "YES" if (a_pick and a_pick.md5_ok) else "NO",
            "B_dir": b_rel,
            "B_r1": b_pick.r1_files[0].name if (b_pick and len(b_pick.r1_files) == 1) else f"count={len(b_pick.r1_files) if b_pick else 0}",
            "B_r2": b_pick.r2_files[0].name if (b_pick and len(b_pick.r2_files) == 1) else f"count={len(b_pick.r2_files) if b_pick else 0}",
            "B_md5": "YES" if (b_pick and b_pick.md5_ok) else "NO",
            "notes": ";".join(notes),
        })

    for rel_dir, reason in unrecognized:
        audit_rows.append({
            "sample_id": "", "status": reason, "enabled": "0",
            "A_dir": rel_dir, "A_r1": "", "A_r2": "", "A_md5": "",
            "B_dir": "", "B_r1": "", "B_r2": "", "B_md5": "",
            "notes": "ignored_by_scanner",
        })

    out_path = args.out.resolve()
    audit_path = Path(args.audit_out).resolve() if args.audit_out else out_path.with_name(f"{out_path.stem}.audit.tsv")
    md5_hint = "全部含 MD5" if (ready_samples and all_ready_have_md5) else "部分或全部缺失 MD5"

    print("=" * 68)
    print(f"[Target/0.Prepare scan] Scanned : {target_raw_dir}")
    print(f"  READY (enabled=1)    : {len(ready_samples)}")
    print(f"  PROBLEM (commented)  : {len(problem_samples)}")
    print(f"  UNRECOGNIZED dirs    : {len(unrecognized)}")
    print(f"  MD5 sidecars         : {md5_hint}")
    for sid, st in problem_samples[:15]:
        print(f"    [WARN] {sid}: {st}")
    for rel_dir, reason in unrecognized[:10]:
        print(f"    [WARN] {rel_dir}: {reason}")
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
                old_a, old_b = existing_map[sid]
                if (old_a, old_b) != (row["A_dir"], row["B_dir"]):
                    print(
                        f"[WARN] Existing sample {sid} kept as ({old_a}, {old_b}); "
                        f"current scan found ({row['A_dir']}, {row['B_dir']})",
                        file=sys.stderr,
                    )
        new_ready = [r for r in sample_rows if r["sample_id"] not in existing_map]
        new_problems = [(sid, st) for sid, st in problem_samples if sid not in existing_map]
        ensure_trailing_newline(out_path)
        with out_path.open("a", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
            writer.writerows(new_ready)
            for sid, st in new_problems:
                row = next(r for r in audit_rows if r["sample_id"] == sid)
                fh.write(f"# [{st}] {sid}\t{row['A_dir']}\t{row['B_dir']}\t0\n")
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
                row = next(r for r in audit_rows if r["sample_id"] == sid)
                fh.write(f"# [{st}] {sid}\t{row['A_dir']}\t{row['B_dir']}\t0\n")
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

    otr_dir = TARGET_ROOT / "1.OTR"
    print(f"[NOTE] Please ensure RAW_DIR=\"{target_raw_dir}\" (and SAMPLE_TABLE=\"{out_path}\") in {otr_dir / 'config.sh'}")
    print(f"[NEXT] cd {otr_dir} && bash 00_run_all.sh")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
