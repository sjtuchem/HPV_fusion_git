#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ARRP targeted-library on-target counting (generic version)

Reproduces the original counting semantics:
  count        = number of reads containing a given iFP or iFP_spacer sequence
  count_anchor = among those reads, number also containing ANCHOR_RC (default CTTGCAC)

Improvements over the old batch script:
  1) primer Excel / paths / sample list are external inputs, no batch-specific paths are hard-coded;
  2) iFP and iFP_spacer are explicitly labeled;
  3) duplicate primer/search sequences are checked before analysis;
  4) FASTQ is streamed instead of loading the whole file into RAM;
  5) Aho-Corasick matching finds nested/overlapping iFP + iFP_spacer patterns efficiently;
  6) a manifest prevents stale 127-plex results being silently reused after switching to 126 plex;
  7) outputs both legacy-style count|count_anchor matrix and tidy rate tables.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd

ALGORITHM_VERSION = "20261208_generic_paired_v2"


@dataclass(frozen=True)
class Pattern:
    pattern_id: int
    gene: str
    number: str
    target_type: str
    seq: str


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Calculate iFP/iFP_spacer counts and on-target rates.")
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--paired-dir", help="Directory containing <sample_id>.paired_input/<sample_id>.paired.fastq.gz")
    src.add_argument("--fastp-dir", help="Legacy directory containing <sample_id>_qc1.fastq.gz")
    p.add_argument("--out-dir", required=True, help="Output directory")
    p.add_argument("--primer-excel", required=True, help="Primer Excel (.xlsx)")
    p.add_argument("--primer-sheet", default="Sheet1", help="Excel sheet name (default: Sheet1)")
    p.add_argument("--samples-table", required=True, help="samples.tsv with sample_id/A_dir/B_dir/enabled")
    p.add_argument("--anchor", default="CTTGCAC", help="Anchor reverse-complement sequence")
    p.add_argument(
        "--include-r2",
        action="store_true",
        help="Include unassembled R2 records from paired FASTQ (default: assembled + R1 only, matching legacy qc1 OTR)",
    )
    p.add_argument("--force", action="store_true", help="Force recalculation even when manifest matches")
    p.add_argument(
        "--workers", type=int, default=os.environ.get("OTR_COUNT_WORKERS", "4"),
        help="Maximum concurrent samples (default: OTR_COUNT_WORKERS or 4)",
    )
    args = p.parse_args()
    if args.workers < 1:
        p.error("--workers must be a positive integer")
    return args


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def normalize_seq(value: object) -> str:
    if pd.isna(value):
        return ""
    return str(value).strip().upper().replace(" ", "")


def load_enabled_samples(path: Path) -> List[str]:
    samples: List[str] = []
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"sample_id", "A_dir", "B_dir", "enabled"}
        if reader.fieldnames is None or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"samples.tsv must contain columns: {sorted(required)}")
        for row in reader:
            enabled = str(row.get("enabled", "")).strip().lower()
            if enabled not in {"1", "true", "yes"}:
                continue
            sid = str(row.get("sample_id", "")).strip()
            if not sid:
                raise ValueError("Enabled sample has empty sample_id")
            samples.append(sid)
    if not samples:
        raise ValueError("No enabled samples found in samples.tsv")
    if len(samples) != len(set(samples)):
        dup = sorted({x for x in samples if samples.count(x) > 1})
        raise ValueError(f"Duplicate sample_id in samples.tsv: {dup}")
    return samples


def load_patterns(excel: Path, sheet: str, out_dir: Path) -> List[Pattern]:
    df = pd.read_excel(excel, sheet_name=sheet, header=0)
    required = {"gene", "number", "iFP", "iFP_spacer"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Primer Excel missing columns: {sorted(missing)}")

    base = df.loc[:, ["gene", "number", "iFP", "iFP_spacer"]].copy()
    base["gene"] = base["gene"].fillna("").astype(str).str.strip()
    base["number"] = base["number"].fillna("").astype(str).str.strip()
    base["iFP"] = base["iFP"].map(normalize_seq)
    base["iFP_spacer"] = base["iFP_spacer"].map(normalize_seq)

    if (base["number"] == "").any():
        raise ValueError("Primer Excel contains empty number values")
    if base["number"].duplicated().any():
        dups = sorted(base.loc[base["number"].duplicated(keep=False), "number"].unique())
        raise ValueError(f"Duplicate number values in primer Excel: {dups}")

    for col in ("iFP", "iFP_spacer"):
        if (base[col] == "").any():
            bad = base.loc[base[col] == "", ["gene", "number"]].to_dict("records")
            raise ValueError(f"Empty {col} sequence(s): {bad}")
        invalid = base.loc[~base[col].str.fullmatch(r"[ACGTN]+"), ["gene", "number", col]]
        if not invalid.empty:
            raise ValueError(f"Invalid DNA characters in {col}:\n{invalid.to_string(index=False)}")
        if base[col].duplicated().any():
            dups = base.loc[base[col].duplicated(keep=False), ["gene", "number", col]]
            raise ValueError(f"Duplicate {col} sequences detected:\n{dups.to_string(index=False)}")

    rows: List[Pattern] = []
    pid = 0
    for _, r in base.iterrows():
        rows.append(Pattern(pid, r["gene"], r["number"], "iFP", r["iFP"]))
        pid += 1
    for _, r in base.iterrows():
        rows.append(Pattern(pid, r["gene"], r["number"], "iFP_spacer", r["iFP_spacer"]))
        pid += 1

    # Cross-check duplicates across all search strings (e.g. one target's iFP equals another target's spacer).
    seq_to_patterns: Dict[str, List[Pattern]] = {}
    for p in rows:
        seq_to_patterns.setdefault(p.seq, []).append(p)
    cross_dups = {seq: ps for seq, ps in seq_to_patterns.items() if len(ps) > 1}
    if cross_dups:
        lines = []
        for seq, ps in cross_dups.items():
            desc = "; ".join(f"{p.number}:{p.target_type}" for p in ps)
            lines.append(f"{seq}\t{desc}")
        raise ValueError("Duplicate search sequences across iFP/iFP_spacer:\n" + "\n".join(lines))

    out_dir.mkdir(parents=True, exist_ok=True)
    audit_csv = out_dir / "primer_search_list.csv"
    with audit_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["gene", "number", "target_type", "seq"])
        for p in rows:
            writer.writerow([p.gene, p.number, p.target_type, p.seq])

    audit_txt = out_dir / "primer_audit.txt"
    with audit_txt.open("w", encoding="utf-8") as fh:
        fh.write(f"Primer Excel: {excel}\n")
        fh.write(f"Sheet: {sheet}\n")
        fh.write(f"Unique targets: {len(base)}\n")
        fh.write(f"Search sequences: {len(rows)} (= iFP {len(base)} + iFP_spacer {len(base)})\n")
        fh.write("number duplicates: 0\n")
        fh.write("iFP duplicates: 0\n")
        fh.write("iFP_spacer duplicates: 0\n")
        fh.write("cross iFP/iFP_spacer exact duplicates: 0\n")

    return rows


class AhoCorasick:
    """Minimal Aho-Corasick automaton for exact DNA substring matching."""

    def __init__(self, patterns: Iterable[Pattern]):
        self.next: List[Dict[str, int]] = [dict()]
        self.fail: List[int] = [0]
        self.output: List[List[int]] = [[]]

        for p in patterns:
            state = 0
            for ch in p.seq:
                nxt = self.next[state].get(ch)
                if nxt is None:
                    nxt = len(self.next)
                    self.next[state][ch] = nxt
                    self.next.append({})
                    self.fail.append(0)
                    self.output.append([])
                state = nxt
            self.output[state].append(p.pattern_id)

        q: deque[int] = deque()
        for _, state in self.next[0].items():
            q.append(state)
            self.fail[state] = 0

        while q:
            r = q.popleft()
            for ch, s in self.next[r].items():
                q.append(s)
                f = self.fail[r]
                while f and ch not in self.next[f]:
                    f = self.fail[f]
                self.fail[s] = self.next[f].get(ch, 0)
                if self.output[self.fail[s]]:
                    self.output[s].extend(self.output[self.fail[s]])

    def find_pattern_ids(self, text: str) -> Set[int]:
        state = 0
        matched: Set[int] = set()
        for ch in text:
            while state and ch not in self.next[state]:
                state = self.fail[state]
            state = self.next[state].get(ch, 0)
            if self.output[state]:
                matched.update(self.output[state])
        return matched


def iter_fastq_records(path: Path) -> Iterable[Tuple[str, str]]:
    with gzip.open(path, "rt", encoding="ascii", errors="strict", newline="") as fh:
        line_no = 0
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline()
            plus = fh.readline()
            qual = fh.readline()
            line_no += 4
            if not seq or not plus or not qual:
                raise ValueError(f"Truncated FASTQ near line {line_no} in {path}")
            if not header.startswith("@"):
                raise ValueError(f"Invalid FASTQ header near line {line_no-3} in {path}")
            if not plus.startswith("+"):
                raise ValueError(f"Invalid FASTQ plus line near line {line_no-1} in {path}")
            read_id = header[1:].strip().split()[0]
            yield read_id, seq.strip().upper()


def is_paired_r2_record(read_id: str) -> bool:
    _, marker, label = read_id.rpartition("|HPVF|")
    if not marker:
        return False
    _, sep, source = label.partition("|")
    return bool(sep and source == "R2")


def make_signature(
    fastq: Path, primer_sha256: str, primer_sheet: str, anchor: str, include_r2: bool
) -> Dict[str, object]:
    st = fastq.stat()
    return {
        "algorithm_version": ALGORITHM_VERSION,
        "primer_sha256": primer_sha256,
        "primer_sheet": primer_sheet,
        "anchor": anchor,
        "include_r2": include_r2,
        "fastq_path": str(fastq.resolve()),
        "fastq_size": st.st_size,
        "fastq_mtime_ns": st.st_mtime_ns,
    }


def manifest_matches(path: Path, signature: Dict[str, object]) -> bool:
    try:
        old = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    if not isinstance(old, dict):
        return False
    old.pop("counted_reads", None)
    old.pop("skipped_r2_reads", None)

    # Older manifests omitted the sheet. The saved detail rows are checked against
    # the currently selected sheet before any results are reused.
    expected = signature.copy()
    if "primer_sheet" not in old:
        expected.pop("primer_sheet", None)
    return old == expected


def read_cached_result(
    detail_file: Path, overall_file: Path, sample_id: str, patterns: List[Pattern]
) -> Optional[Tuple[List[Dict[str, object]], Dict[str, object]]]:
    identity_columns = ["sample_id", "gene", "number", "target_type", "seq"]
    try:
        detail = pd.read_csv(
            detail_file, dtype=dict.fromkeys(identity_columns, str),
            keep_default_na=False, float_precision="round_trip",
        )
        overall = pd.read_csv(
            overall_file, dtype={"sample_id": str}, keep_default_na=False, float_precision="round_trip",
        )
        saved_patterns = list(detail[identity_columns].itertuples(index=False, name=None))
        if len(overall) != 1 or overall.at[0, "sample_id"] != sample_id:
            return None
        if "count_pipe_anchor" not in detail or "total_reads" not in overall:
            return None
        int(overall.at[0, "total_reads"])
    except (OSError, ValueError, KeyError):
        return None

    expected_patterns = [(sample_id, p.gene, p.number, p.target_type, p.seq) for p in patterns]
    if saved_patterns != expected_patterns:
        return None
    return detail.to_dict("records"), overall.iloc[0].to_dict()


def count_log(message: str) -> None:
    sys.stdout.write(message + "\n")
    sys.stdout.flush()


def analyze_sample(
    sample_id: str,
    fastq: Path,
    patterns: List[Pattern],
    automaton: AhoCorasick,
    anchor: str,
    sample_out_root: Path,
    primer_sha256: str,
    primer_sheet: str,
    include_r2: bool,
    force: bool,
) -> Tuple[List[Dict[str, object]], Dict[str, object]]:
    sample_dir = sample_out_root / sample_id
    sample_dir.mkdir(parents=True, exist_ok=True)
    detail_file = sample_dir / f"sum_onTargetRate_{sample_id}.csv"
    legacy_file = sample_dir / f"lib{sample_id}.csv"
    overall_file = sample_dir / f"overall_onTargetRate_{sample_id}.csv"
    manifest_file = sample_dir / "analysis_manifest.json"

    signature = make_signature(fastq, primer_sha256, primer_sheet, anchor, include_r2)

    # ---------------------------------------------------------
    # 签名一致即跳过：仅当三个核心结果文件均存在且非空，
    # 且 analysis_manifest.json 与当前 FASTQ / primer / anchor 签名一致时才跳过。
    # 若输入 FASTQ、primer Excel 或 anchor 变化，则自动重算，避免静默复用旧结果。
    # ---------------------------------------------------------
    if (
        not force
        and all(path.is_file() and path.stat().st_size > 0 for path in (detail_file, legacy_file, overall_file))
        and manifest_matches(manifest_file, signature)
    ):
        cached_result = read_cached_result(detail_file, overall_file, sample_id, patterns)
        if cached_result is not None:
            count_log(f"[SKIP] {sample_id}: existing count results match current input/primer signature")
            return cached_result
    if not force and detail_file.exists():
        count_log(f"[RERUN] {sample_id}: saved results are incomplete or do not match current inputs")

    divider = "=" * 70
    count_log(f"{divider}\n[COUNT] Sample: {sample_id}\n[COUNT] FASTQ : {fastq}\n{divider}")

    n_patterns = len(patterns)
    counts = [0] * n_patterns
    counts_anchor = [0] * n_patterns
    total_reads = 0
    skipped_r2_reads = 0
    any_ifp = 0
    any_ifp_anchor = 0
    any_spacer = 0
    any_spacer_anchor = 0

    ifp_ids = {p.pattern_id for p in patterns if p.target_type == "iFP"}
    spacer_ids = {p.pattern_id for p in patterns if p.target_type == "iFP_spacer"}

    for read_id, seq in iter_fastq_records(fastq):
        if not include_r2 and is_paired_r2_record(read_id):
            skipped_r2_reads += 1
            continue
        total_reads += 1
        matched = automaton.find_pattern_ids(seq)
        if not matched:
            if total_reads % 1_000_000 == 0:
                count_log(f"[COUNT] {sample_id}: processed {total_reads:,} reads")
            continue

        has_anchor = anchor in seq
        for pid in matched:
            counts[pid] += 1
            if has_anchor:
                counts_anchor[pid] += 1

        hit_ifp = bool(matched & ifp_ids)
        hit_spacer = bool(matched & spacer_ids)
        if hit_ifp:
            any_ifp += 1
            if has_anchor:
                any_ifp_anchor += 1
        if hit_spacer:
            any_spacer += 1
            if has_anchor:
                any_spacer_anchor += 1

        if total_reads % 1_000_000 == 0:
            count_log(f"[COUNT] {sample_id}: processed {total_reads:,} reads")

    if total_reads == 0:
        raise ValueError(f"No reads found in FASTQ: {fastq}")

    signature["counted_reads"] = total_reads
    signature["skipped_r2_reads"] = skipped_r2_reads

    rows: List[Dict[str, object]] = []
    for p in patterns:
        c = counts[p.pattern_id]
        ca = counts_anchor[p.pattern_id]
        rows.append({
            "sample_id": sample_id,
            "gene": p.gene,
            "number": p.number,
            "target_type": p.target_type,
            "seq": p.seq,
            "count": c,
            "count_anchor": ca,
            "count_pipe_anchor": f"{c}|{ca}",
            "total_reads": total_reads,
            "on_target_rate_pct": c / total_reads * 100.0,
            "on_target_anchor_rate_pct": ca / total_reads * 100.0,
            "anchor_within_target_pct": (ca / c * 100.0) if c else 0.0,
        })

    # Invalidate the previous completion marker before replacing any CSV.
    manifest_file.unlink(missing_ok=True)
    pd.DataFrame(rows).to_csv(detail_file, index=False)

    # Legacy-like lib file: one count|count_anchor row per search sequence + final total_reads row.
    legacy_values = [r["count_pipe_anchor"] for r in rows] + [total_reads]
    pd.DataFrame({sample_id: legacy_values}).to_csv(legacy_file)

    overall: Dict[str, object] = {
        "sample_id": sample_id,
        "total_reads": total_reads,
        "reads_with_any_iFP": any_ifp,
        "reads_with_any_iFP_and_anchor": any_ifp_anchor,
        "reads_with_any_iFP_spacer": any_spacer,
        "reads_with_any_iFP_spacer_and_anchor": any_spacer_anchor,
        "any_iFP_rate_pct": any_ifp / total_reads * 100.0,
        "any_iFP_anchor_rate_pct": any_ifp_anchor / total_reads * 100.0,
        "any_iFP_spacer_rate_pct": any_spacer / total_reads * 100.0,
        "any_iFP_spacer_anchor_rate_pct": any_spacer_anchor / total_reads * 100.0,
        "anchor_within_any_iFP_pct": (any_ifp_anchor / any_ifp * 100.0) if any_ifp else 0.0,
        "anchor_within_any_iFP_spacer_pct": (any_spacer_anchor / any_spacer * 100.0) if any_spacer else 0.0,
    }
    pd.DataFrame([overall]).to_csv(overall_file, index=False)
    manifest_file.write_text(json.dumps(signature, indent=2, ensure_ascii=False), encoding="utf-8")

    count_log(f"[DONE] {sample_id}: total_reads={total_reads:,} (skipped_r2={skipped_r2_reads:,})\n[DONE] {detail_file}")
    return rows, overall


def main() -> int:
    args = parse_args()
    paired_dir = Path(args.paired_dir) if args.paired_dir else None
    fastp_dir = Path(args.fastp_dir) if args.fastp_dir else None
    input_dir = paired_dir if paired_dir is not None else fastp_dir
    input_label = "paired dir" if paired_dir is not None else "fastp dir"
    out_dir = Path(args.out_dir)
    primer_excel = Path(args.primer_excel)
    samples_table = Path(args.samples_table)
    anchor = args.anchor.strip().upper()

    for path, label in [
        (input_dir, input_label),
        (primer_excel, "primer Excel"),
        (samples_table, "samples table"),
    ]:
        if path is None or not path.exists():
            raise FileNotFoundError(f"{label} not found: {path}")

    if not anchor or any(ch not in "ACGTN" for ch in anchor):
        raise ValueError(f"Invalid anchor sequence: {anchor}")

    out_dir.mkdir(parents=True, exist_ok=True)
    sample_out_root = out_dir / "per_sample"
    sample_out_root.mkdir(parents=True, exist_ok=True)

    sample_ids = load_enabled_samples(samples_table)
    primer_sha256 = sha256_file(primer_excel)
    patterns = load_patterns(primer_excel, args.primer_sheet, out_dir)
    automaton = AhoCorasick(patterns)

    print("=" * 70)
    print(f"Primer Excel      : {primer_excel}")
    print(f"Primer SHA256     : {primer_sha256}")
    print(f"Targets           : {len(patterns)//2}")
    print(f"Search sequences  : {len(patterns)}")
    print(f"Enabled samples   : {len(sample_ids)}")
    print(f"Anchor RC         : {anchor}")
    print(f"Input mode        : {'paired (assembled+R1)' if paired_dir and not args.include_r2 else ('paired (all)' if paired_dir else 'legacy_fastp')}")
    print("=" * 70)

    fastqs = []
    for sample_id in sample_ids:
        if paired_dir is not None:
            fastq = paired_dir / f"{sample_id}.paired_input" / f"{sample_id}.paired.fastq.gz"
        else:
            assert fastp_dir is not None
            fastq = fastp_dir / f"{sample_id}_qc1.fastq.gz"
        if not fastq.exists() or fastq.stat().st_size == 0:
            raise FileNotFoundError(f"Expected input FASTQ not found/empty: {fastq}")
        fastqs.append(fastq)

    count_sample = partial(
        analyze_sample,
        patterns=patterns,
        automaton=automaton,
        anchor=anchor,
        sample_out_root=sample_out_root,
        primer_sha256=primer_sha256,
        primer_sheet=args.primer_sheet,
        include_r2=args.include_r2,
        force=args.force,
    )
    workers = min(args.workers, len(sample_ids))
    count_log(f"[OTR COUNT WORKERS] {workers} for {len(sample_ids)} samples")
    pool = ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()
    all_rows: List[Dict[str, object]] = []
    all_overall: List[Dict[str, object]] = []
    with pool as executor:
        results = executor.map(count_sample, sample_ids, fastqs) if executor is not None else map(
            count_sample, sample_ids, fastqs
        )
        for rows, overall in results:
            all_rows.extend(rows)
            all_overall.append(overall)

    long_file = out_dir / "sum_onTargetRate_ALL_samples_long.csv"
    pd.DataFrame(all_rows).to_csv(long_file, index=False)

    overall_file = out_dir / "overall_onTargetRate_ALL_samples.csv"
    pd.DataFrame(all_overall).to_csv(overall_file, index=False)

    # Matrix compatible with the old conceptual layout: each cell is count|count_anchor.
    pattern_meta = pd.DataFrame([
        {"gene": p.gene, "number": p.number, "target_type": p.target_type, "seq": p.seq}
        for p in patterns
    ])
    matrix = pattern_meta.copy()
    for sample_id in sample_ids:
        sample_rows = [r for r in all_rows if r["sample_id"] == sample_id]
        matrix[sample_id] = [r["count_pipe_anchor"] for r in sample_rows]

    total_row: Dict[str, object] = {
        "gene": "",
        "number": "TOTAL_READS",
        "target_type": "total_reads",
        "seq": "",
    }
    overall_by_sample = {str(x["sample_id"]): x for x in all_overall}
    for sample_id in sample_ids:
        total_row[sample_id] = int(float(overall_by_sample[sample_id]["total_reads"]))
    matrix = pd.concat([matrix, pd.DataFrame([total_row])], ignore_index=True)

    matrix_file = out_dir / "sum_onTargetRate_ALL_samples_matrix.csv"
    matrix.to_csv(matrix_file, index=False)

    run_manifest = {
        "algorithm_version": ALGORITHM_VERSION,
        "primer_excel": str(primer_excel.resolve()),
        "primer_sha256": primer_sha256,
        "primer_sheet": args.primer_sheet,
        "anchor": anchor,
        "samples": sample_ids,
        "include_r2": args.include_r2,
        "input_dir": str(input_dir.resolve()),
    }
    (out_dir / "run_manifest.json").write_text(
        json.dumps(run_manifest, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    print("=" * 70)
    print("All counting done.")
    print(f"Long table    : {long_file}")
    print(f"Matrix table  : {matrix_file}")
    print(f"Overall table : {overall_file}")
    print(f"Primer audit  : {out_dir / 'primer_audit.txt'}")
    print("=" * 70)
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        raise
