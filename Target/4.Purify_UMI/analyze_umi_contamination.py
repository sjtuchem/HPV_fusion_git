#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Audit cross-sample UMI sharing/contamination among Target MAIN fusion events and render HTML + TSV reports."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import shutil
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from functools import partial
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

HERE = Path(__file__).resolve().parent
TARGET_ROOT = HERE.parent

EventKey = Tuple[str, str, str, str, int, int]
TubeUmi = Tuple[str, str]

AUDIT_EXTRA_FIELDS = (
    "event_sample_count",
    "umi_match_mode",
    "total_umi_count",
    "shared_umi_count",
    "exclusive_umi_count",
    "shared_umi_pct",
    "umi_role",
    "sharing_peer_count",
    "top_sharing_peer",
    "top_sharing_peer_umis",
    "shared_with_top_peer",
    "purify_status",
    "shared_umis_preview",
)

PAIR_FIELDS = (
    "hpv",
    "hpv_ref",
    "hpv_breakend_side",
    "hpv_breakpoint_1based",
    "human_chr",
    "human_breakend_side",
    "human_breakpoint_1based",
    "genes",
    "sample_a",
    "sample_a_total_umis",
    "sample_a_shared_pct",
    "sample_b",
    "sample_b_total_umis",
    "sample_b_shared_pct",
    "pair_shared_umi_count",
    "shared_umis",
)

PRESET_THRESHOLDS = (0, 5, 10, 20, 50, 100)


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--main-tsv", type=Path, required=True, help="Path to Target.MAIN.tsv")
    p.add_argument("--target-result-dir", type=Path, required=True, help="Root of per-sample Target/2.HPV-target/fusion results")
    p.add_argument("--target-code-root", type=Path, default=TARGET_ROOT, help="Path to Target/ code root")
    p.add_argument("--out-dir", type=Path, required=True, help="Output directory for Purify_UMI report and TSVs")
    p.add_argument("--max-shared-pct", type=float, default=20.0, help="Initial shared UMI %% cutoff for keeping MAIN events")
    p.add_argument("--match-mode", choices=("umi_only", "tube_umi"), default="umi_only", help="Cross-sample UMI match mode")
    p.add_argument("--min-exclusive-umi", type=int, default=0, help="When shared > 0, optionally require exclusive UMI >= N")
    p.add_argument("--scope", default="靶向 MAIN 事件跨样本 UMI 污染核查与再筛选", help="Scope label shown in HTML header")
    p.add_argument("--workers", type=int, default=1, help="Maximum concurrent sample extraction processes")
    args = p.parse_args()
    if args.workers < 1:
        p.error("--workers must be a positive integer")
    return args


def read_tsv(path: Path) -> Tuple[List[str], List[dict]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        return fieldnames, list(reader)


def iter_tsv(path: Path) -> Iterable[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def as_int(val: object, default: int = 0) -> int:
    if val in ("", None, "."):
        return default
    return int(float(str(val)))


def opt_int(val: object) -> Optional[int]:
    if val in ("", None, "."):
        return None
    return int(float(str(val)))


def event_key_from_row(row: dict) -> EventKey:
    return (
        row["hpv_ref"].strip(),
        row["hpv_breakend_side"].strip(),
        row["human_chr"].strip(),
        row["human_breakend_side"].strip(),
        as_int(row["hpv_breakpoint_1based"]),
        as_int(row["human_breakpoint_1based"]),
    )


def parse_family_token(token: str) -> TubeUmi:
    fam = token.rsplit(":", 1)[0]
    if "|" in fam:
        tube, umi = fam.split("|", 1)
    else:
        tube, umi = "UNKNOWN", fam
    return tube, umi


def parse_primer_count_map(text: str) -> Dict[str, int]:
    out: Dict[str, int] = {}
    for item in (text or "").split(";"):
        item = item.strip()
        if not item or ":" not in item:
            continue
        eid, cnt = item.rsplit(":", 1)
        try:
            out[eid.strip()] = int(float(cnt))
        except ValueError:
            continue
    return out


def load_v5_previews(main_tsv: Path) -> Dict[Tuple[str, EventKey], List[str]]:
    v5_tsv = main_tsv.parent / "Target.v5.breakpoints_50bp.tsv"
    if not v5_tsv.is_file():
        return {}
    previews: Dict[Tuple[str, EventKey], List[str]] = {}
    for row in iter_tsv(v5_tsv):
        seq = [
            (row.get("junction_hpv_20nt") or "").strip(),
            (row.get("junction_gap_nt") or "").strip(),
            (row.get("junction_human_20nt") or "").strip(),
        ]
        if any(seq):
            previews[(row["sample"].strip(), event_key_from_row(row))] = seq
    return previews


def extract_v5_sample_umis(
    sample_dir: Path,
    needed_keys: Set[EventKey],
    quality_aware_families,
) -> Tuple[Dict[EventKey, Set[TubeUmi]], str]:
    result: Dict[EventKey, Set[TubeUmi]] = {k: set() for k in needed_keys}
    if not needed_keys:
        return result, "none"

    prefix = sample_dir / "final" / sample_dir.name
    events_path = prefix.with_name(prefix.name + ".fusion_events.final.tsv")
    support_path = prefix.with_name(prefix.name + ".fusion_event_original_support.tsv.gz")
    if not events_path.is_file() or not support_path.is_file():
        return result, "v5:missing_final"

    by_event_id: Dict[str, EventKey] = {}
    for row in iter_tsv(events_path):
        if as_int(row.get("raw_reads_50bp")) <= 0:
            continue
        ek = event_key_from_row(row)
        if ek in needed_keys and row.get("event_id"):
            by_event_id[row["event_id"].strip()] = ek
    if not by_event_id:
        return result, "v5:no_matching_events"

    flag = "pass_highconf_selected_50bp"
    support_by_key: Dict[EventKey, Dict[str, str]] = defaultdict(dict)
    for row in iter_tsv(support_path):
        eid = (row.get("event_id") or "").strip()
        if eid not in by_event_id or row.get(flag) != "1":
            continue
        ek = by_event_id[eid]
        support_by_key[ek][row["original_sequence_id"]] = row.get("umi_family_counts", "")

    needed_sids = {sid for grp in support_by_key.values() for sid in grp}
    profiles_by_sid: Dict[str, list] = {}
    work_table = sample_dir / "work" / f"{sample_dir.name}.unique_sequences.tsv.gz"
    has_profiles_col = False
    if work_table.is_file() and needed_sids and quality_aware_families is not None:
        with gzip.open(work_table, "rt", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames and "umi_quality_profiles" in reader.fieldnames:
                has_profiles_col = True
                for row in reader:
                    sid = row.get("sequence_id", "")
                    if sid not in needed_sids:
                        continue
                    raw_profiles = row.get("umi_quality_profiles", "")
                    profiles_by_sid[sid] = json.loads(raw_profiles) if raw_profiles else []

    corrected_path = prefix.with_name(prefix.name + ".fusion_umi_families.corrected.tsv.gz")
    member_to_parent: Dict[Tuple[str, str, str], str] = {}
    loaded_corrected = False

    def ensure_corrected_map() -> None:
        nonlocal loaded_corrected
        if loaded_corrected or not corrected_path.is_file():
            loaded_corrected = True
            return
        loaded_corrected = True
        target_eids = set(by_event_id)
        for row in iter_tsv(corrected_path):
            eid = (row.get("event_id") or "").strip()
            if eid not in target_eids:
                continue
            tube = row.get("tube", "UNKNOWN")
            parent = row.get("corrected_umi", "")
            members = [m for m in (row.get("member_exact_umis") or "").split(";") if m]
            if not members and parent:
                members = [parent]
            for member in members:
                member_to_parent[(eid, tube, member)] = parent

    methods_used: Set[str] = set()
    for ek, orig_map in support_by_key.items():
        if has_profiles_col and orig_map and all(sid in profiles_by_sid for sid in orig_map):
            profiles = [
                dict(
                    tube=tube,
                    fragment_id=fragment,
                    umi_sequence=umi,
                    umi_quality_status=status,
                    _quality_profiles=tuple(map(int, qualities.split(","))),
                )
                for sid in orig_map
                for tube, fragment, umi, status, qualities in profiles_by_sid[sid]
            ]
            valid, _ = quality_aware_families(profiles)
            result[ek] = set(valid)
            methods_used.add("v5:quality_profiles")
        else:
            ensure_corrected_map()
            raw_families = {
                parse_family_token(piece)
                for counts in orig_map.values()
                for piece in counts.split(";")
                if piece not in ("", ".")
            }
            row_eids = [eid for eid, k in by_event_id.items() if k == ek]
            corrected: Set[TubeUmi] = set()
            for tube, umi in raw_families:
                mapped = umi
                for eid in row_eids:
                    parent = member_to_parent.get((eid, tube, umi))
                    if parent is not None:
                        mapped = parent
                        break
                if mapped:
                    corrected.add((tube, mapped))
            result[ek] = corrected
            methods_used.add("v5:corrected_table" if member_to_parent else "v5:raw_family_counts")

    return result, "+".join(sorted(methods_used)) or "v5:empty"


def extract_primer_sample_umis(
    sample_dir: Path,
    primer_eid_to_key: Dict[str, EventKey],
) -> Dict[EventKey, Set[TubeUmi]]:
    result: Dict[EventKey, Set[TubeUmi]] = defaultdict(set)
    if not primer_eid_to_key:
        return result
    ev_path = sample_dir / "hpv16_226" / "fusion_evidence.primer_anchored.tsv.gz"
    if not ev_path.is_file():
        return result
    needed_ids = set(primer_eid_to_key)
    for row in iter_tsv(ev_path):
        eid = (row.get("event_id") or "").strip()
        if eid not in needed_ids:
            continue
        umi = (row.get("umi_sequence") or "").strip()
        if not umi or (row.get("umi_quality_status") or "").strip() != "PASS":
            continue
        tube = (row.get("tube") or "UNKNOWN").strip() or "UNKNOWN"
        result[primer_eid_to_key[eid]].add((tube, umi))
    return result


def tokens_for_mode(tube_umis: Set[TubeUmi], mode: str) -> Set[str]:
    if mode == "tube_umi":
        return {f"{tube}|{umi}" for tube, umi in tube_umis}
    return {umi for _, umi in tube_umis}


def classify_role(event_sample_count: int, total_umis: int, shared_umis: int, peers: Sequence[dict]) -> str:
    if event_sample_count <= 1:
        return "unique_event"
    if shared_umis == 0 or not peers:
        return "multi_no_share"
    max_peer_umi = max(p["peer_total_umi"] for p in peers)
    if total_umis > max_peer_umi:
        return "dominant_donor"
    if total_umis < max_peer_umi:
        return "shared_recipient"
    return "shared_tied"


def is_purified_pass(shared_pct: float, shared_count: int, exclusive_count: int, max_shared_pct: float, min_exclusive: int) -> bool:
    if shared_pct > max_shared_pct:
        return False
    if shared_count > 0 and exclusive_count < min_exclusive:
        return False
    return True


def write_tsv(path: Path, fields: Sequence[str], rows: Iterable[dict]) -> None:
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def extract_sample_umis(result_dir, sample, v5_keys, primer_keys, quality_aware_families):
    sample_dir = result_dir / sample
    v5_map, method = extract_v5_sample_umis(sample_dir, v5_keys, quality_aware_families)
    primer_map = extract_primer_sample_umis(sample_dir, primer_keys)
    return sample, v5_map, method, primer_map


def main() -> int:
    args = parse_args()
    csv.field_size_limit(sys.maxsize)

    if not args.main_tsv.is_file():
        raise FileNotFoundError(f"MAIN_TSV not found: {args.main_tsv}")
    if not args.target_result_dir.is_dir():
        raise FileNotFoundError(f"TARGET_RESULT_DIR not found: {args.target_result_dir}")

    module_dir = args.target_code_root / "2.HPV-target"
    if not (module_dir / "fragment_umi.py").is_file():
        raise FileNotFoundError(f"Could not locate 2.HPV-target/fragment_umi.py under {args.target_code_root}")
    sys.path.insert(0, str(module_dir))
    import fragment_umi

    print("[PURIFY STAGE] Reading MAIN events", flush=True)
    orig_fields, main_rows = read_tsv(args.main_tsv)
    if not orig_fields:
        raise ValueError(f"Target.MAIN.tsv has no header: {args.main_tsv}")

    v5_previews = load_v5_previews(args.main_tsv)

    # Plan per-sample extraction so each sample's files are streamed only once
    v5_needed_by_sample: Dict[str, Set[EventKey]] = defaultdict(set)
    primer_needed_by_sample: Dict[str, Dict[str, EventKey]] = defaultdict(dict)
    row_infos: List[dict] = []
    rows_by_sample: Dict[str, List[dict]] = defaultdict(list)

    for idx, row in enumerate(main_rows):
        sample = row["sample"].strip()
        ek = event_key_from_row(row)
        sclass = (row.get("target_source_class") or "").strip()
        if sclass in ("v5_only", "v5_and_primer"):
            v5_needed_by_sample[sample].add(ek)
        if sclass in ("primer_only", "v5_and_primer"):
            for peid in (row.get("primer_event_ids") or "").split(";"):
                peid = peid.strip()
                if peid:
                    primer_needed_by_sample[sample][peid] = ek

        v5_frag = opt_int(row.get("v5_supporting_fragments_50bp"))
        if v5_frag is None:
            v5_frag = opt_int(row.get("v5_reads_50bp"))
        primer_frag_map = parse_primer_count_map(row.get("primer_fragments_by_event", ""))
        primer_umi_map = parse_primer_count_map(row.get("primer_corrected_umis_by_event", ""))
        max_primer_frag = max(primer_frag_map.values()) if primer_frag_map else None
        max_primer_umi = max(primer_umi_map.values()) if primer_umi_map else None
        frag_candidates = [v for v in (v5_frag, max_primer_frag) if v is not None]
        best_fragments = max(frag_candidates) if frag_candidates else 0

        primer_previews = [
            item.split(":", 1)[1]
            for item in (row.get("primer_junction_previews_by_event") or "").split(";")
            if ":" in item and item.split(":", 1)[1].strip("|")
        ]
        v5_seq = v5_previews.get((sample, ek), [])

        row_infos.append({
            "idx": idx,
            "raw": row,
            "sample": sample,
            "event_key": ek,
            "source_class": sclass,
            "v5_fragments": v5_frag,
            "v5_corrected_umi": opt_int(row.get("v5_corrected_umi_50bp")),
            "primer_fragments": max_primer_frag,
            "primer_corrected_umi": max_primer_umi,
            "best_fragments": best_fragments,
            "v5_preview": "|".join(v5_seq) if any(v5_seq) else "",
            "primer_previews": primer_previews,
            "tube_umis": set(),
            "umi_source_method": "",
        })
        rows_by_sample[sample].append(row_infos[-1])

    all_samples = sorted(set(v5_needed_by_sample) | set(primer_needed_by_sample))
    total_samples = len(all_samples)
    workers = min(args.workers, total_samples)
    print(f"[PURIFY EXTRACT] workers={workers} samples={total_samples}", flush=True)
    extract = partial(extract_sample_umis, args.target_result_dir,
                      quality_aware_families=fragment_umi.quality_aware_families)
    sample_inputs = (
        (sample, v5_needed_by_sample.get(sample, set()), primer_needed_by_sample.get(sample, {}))
        for sample in all_samples
    )
    pool = (
        ProcessPoolExecutor(max_workers=workers, initializer=csv.field_size_limit, initargs=(sys.maxsize,))
        if workers > 1 else nullcontext()
    )
    with pool as executor:
        if executor is None:
            results = (extract(*inputs) for inputs in sample_inputs)
        else:
            completed = as_completed(executor.submit(extract, *inputs) for inputs in sample_inputs)
            results = (future.result() for future in completed)

        for done, (sample, v5_map, v5_method, primer_map) in enumerate(results, start=1):
            for info in rows_by_sample[sample]:
                ek = info["event_key"]
                v5_set = v5_map.get(ek, set())
                sp_set = primer_map.get(ek, set())
                info["tube_umis"] = v5_set | sp_set
                parts = []
                if v5_set or info["source_class"] in ("v5_only", "v5_and_primer"):
                    parts.append(f"{v5_method}:{len(v5_set)}")
                if sp_set or info["source_class"] in ("primer_only", "v5_and_primer"):
                    parts.append(f"primer_pass:{len(sp_set)}")
                info["umi_source_method"] = ";".join(parts)
            print(f"[PURIFY PROGRESS] sample={sample} done={done}/{total_samples} "
                  f"remaining={total_samples - done}", flush=True)

    print("[PURIFY STAGE] Comparing UMI sets across samples", flush=True)
    rows_by_event: Dict[EventKey, List[dict]] = defaultdict(list)
    for info in row_infos:
        rows_by_event[info["event_key"]].append(info)

    # Compute metrics under both match modes so HTML toggles instantaneously
    mode_metrics: Dict[str, Dict[int, dict]] = {"umi_only": {}, "tube_umi": {}}
    cohort_by_event_mode: Dict[Tuple[EventKey, str], List[dict]] = {}

    for mode in ("umi_only", "tube_umi"):
        for ek, group in rows_by_event.items():
            tokens_by_idx = {info["idx"]: tokens_for_mode(info["tube_umis"], mode) for info in group}
            event_sample_count = len({info["sample"] for info in group})
            cohort_entries = []

            for info in group:
                i = info["idx"]
                s_i = info["sample"]
                set_i = tokens_by_idx[i]
                total_umis = len(set_i)
                peers: List[dict] = []
                shared_to_peers: Dict[str, List[str]] = defaultdict(list)

                for other in group:
                    if other["sample"] == s_i:
                        continue
                    set_j = tokens_by_idx[other["idx"]]
                    inter = sorted(set_i & set_j)
                    if not inter:
                        continue
                    for u in inter:
                        shared_to_peers[u].append(other["sample"])
                    peers.append({
                        "sample": other["sample"],
                        "shared": len(inter),
                        "peer_total_umi": len(set_j),
                        "peer_fragments": other["best_fragments"],
                        "shared_preview": inter[:30],
                    })

                peers.sort(key=lambda p: (-p["shared"], -p["peer_total_umi"], p["sample"]))
                shared_umis = len(shared_to_peers)
                exclusive_umis = total_umis - shared_umis
                shared_pct = round(100.0 * shared_umis / total_umis, 2) if total_umis > 0 else 0.0
                role = classify_role(event_sample_count, total_umis, shared_umis, peers)
                shared_details = [
                    {"umi": u, "peers": sorted(set(ps))}
                    for u, ps in sorted(shared_to_peers.items(), key=lambda kv: (-len(set(kv[1])), kv[0]))[:50]
                ]

                top_peer = peers[0] if peers else None
                metrics = {
                    "event_sample_count": event_sample_count,
                    "total_umi": total_umis,
                    "shared_umi": shared_umis,
                    "exclusive_umi": exclusive_umis,
                    "shared_pct": shared_pct,
                    "role": role,
                    "sharing_peer_count": len(peers),
                    "top_sharing_peer": top_peer["sample"] if top_peer else "",
                    "top_sharing_peer_umis": top_peer["peer_total_umi"] if top_peer else 0,
                    "shared_with_top_peer": top_peer["shared"] if top_peer else 0,
                    "peers": peers,
                    "shared_umi_details": shared_details,
                    "shared_umis_preview": ";".join(sorted(shared_to_peers)[:30]),
                }
                mode_metrics[mode][i] = metrics
                cohort_entries.append({
                    "sample": s_i,
                    "source_class": info["source_class"],
                    "fragments": info["best_fragments"],
                    "total_umi": total_umis,
                    "shared_umi": shared_umis,
                    "exclusive_umi": exclusive_umis,
                    "shared_pct": shared_pct,
                    "role": role,
                })

            cohort_entries.sort(key=lambda c: (-c["total_umi"], -c["fragments"], c["sample"]))
            cohort_by_event_mode[(ek, mode)] = cohort_entries

    # Build contamination & purified TSV rows under selected args.match_mode & cutoff
    audit_rows: List[dict] = []
    purified_rows: List[dict] = []
    records_for_html: List[dict] = []
    active_mode = args.match_mode

    for info in row_infos:
        i = info["idx"]
        row = info["raw"]
        ek = info["event_key"]
        m_active = mode_metrics[active_mode][i]
        keep = is_purified_pass(
            m_active["shared_pct"], m_active["shared_umi"], m_active["exclusive_umi"],
            args.max_shared_pct, args.min_exclusive_umi,
        )
        status = "PASS" if keep else "FILTERED_UMI_CONTAM"
        out_row = dict(row)
        out_row.update({
            "event_sample_count": m_active["event_sample_count"],
            "umi_match_mode": active_mode,
            "total_umi_count": m_active["total_umi"],
            "shared_umi_count": m_active["shared_umi"],
            "exclusive_umi_count": m_active["exclusive_umi"],
            "shared_umi_pct": f"{m_active['shared_pct']:.2f}",
            "umi_role": m_active["role"],
            "sharing_peer_count": m_active["sharing_peer_count"],
            "top_sharing_peer": m_active["top_sharing_peer"],
            "top_sharing_peer_umis": m_active["top_sharing_peer_umis"],
            "shared_with_top_peer": m_active["shared_with_top_peer"],
            "purify_status": status,
            "shared_umis_preview": m_active["shared_umis_preview"],
        })
        audit_rows.append(out_row)
        if keep:
            purified_rows.append(out_row)

        genes = [g.strip() for g in (row.get("genes") or "").replace("|", ";").split(";") if g.strip()]
        records_for_html.append({
            "idx": i,
            "sample": info["sample"],
            "source_class": info["source_class"],
            "hpv": (row.get("hpv") or "").strip() or ek[0],
            "hpv_ref": ek[0],
            "hpv_side": ek[1],
            "hpv_pos": ek[4],
            "chrom": ek[2],
            "human_side": ek[3],
            "human_pos": ek[5],
            "genes": genes,
            "v5_reads": opt_int(row.get("v5_reads_50bp")),
            "v5_fragments": info["v5_fragments"],
            "v5_umi": info["v5_corrected_umi"],
            "v5_event_ids": (row.get("v5_event_ids") or "").strip(),
            "primer_fragments": info["primer_fragments"],
            "primer_umi": info["primer_corrected_umi"],
            "primer_event_ids": (row.get("primer_event_ids") or "").strip(),
            "best_fragments": info["best_fragments"],
            "umi_source_method": info["umi_source_method"],
            "v5_preview": info["v5_preview"],
            "primer_previews": info["primer_previews"],
            "raw_tsv_row": [row.get(f, "") for f in orig_fields],
            "modes": {
                mode: {
                    **mode_metrics[mode][i],
                    "cohort": cohort_by_event_mode[(ek, mode)],
                }
                for mode in ("umi_only", "tube_umi")
            },
        })

    # Build undirected shared pairs TSV for active_mode
    pair_rows: List[dict] = []
    for ek, group in rows_by_event.items():
        if len(group) < 2:
            continue
        tokens_by_idx = {info["idx"]: tokens_for_mode(info["tube_umis"], active_mode) for info in group}
        sample_order = sorted(
            group,
            key=lambda info: (-len(tokens_by_idx[info["idx"]]), -info["best_fragments"], info["sample"]),
        )
        for pos_a in range(len(sample_order)):
            for pos_b in range(pos_a + 1, len(sample_order)):
                a = sample_order[pos_a]
                b = sample_order[pos_b]
                if a["sample"] == b["sample"]:
                    continue
                inter = sorted(tokens_by_idx[a["idx"]] & tokens_by_idx[b["idx"]])
                if not inter:
                    continue
                ma = mode_metrics[active_mode][a["idx"]]
                mb = mode_metrics[active_mode][b["idx"]]
                genes_union = ";".join(sorted({
                    g.strip()
                    for info in (a, b)
                    for g in (info["raw"].get("genes") or "").replace("|", ";").split(";")
                    if g.strip()
                }))
                pair_rows.append({
                    "hpv": (a["raw"].get("hpv") or "").strip() or ek[0],
                    "hpv_ref": ek[0],
                    "hpv_breakend_side": ek[1],
                    "hpv_breakpoint_1based": ek[4],
                    "human_chr": ek[2],
                    "human_breakend_side": ek[3],
                    "human_breakpoint_1based": ek[5],
                    "genes": genes_union,
                    "sample_a": a["sample"],
                    "sample_a_total_umis": ma["total_umi"],
                    "sample_a_shared_pct": f"{ma['shared_pct']:.2f}",
                    "sample_b": b["sample"],
                    "sample_b_total_umis": mb["total_umi"],
                    "sample_b_shared_pct": f"{mb['shared_pct']:.2f}",
                    "pair_shared_umi_count": len(inter),
                    "shared_umis": ";".join(inter),
                })

    pair_rows.sort(
        key=lambda r: (
            -int(r["pair_shared_umi_count"]),
            r["hpv_ref"],
            int(r["hpv_breakpoint_1based"]),
            r["human_chr"],
            int(r["human_breakpoint_1based"]),
            r["sample_a"],
            r["sample_b"],
        )
    )

    print("[PURIFY STAGE] Writing tables and HTML report", flush=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    audit_fields = [*orig_fields, *AUDIT_EXTRA_FIELDS]
    write_tsv(args.out_dir / "Target.MAIN.umi_contamination.tsv", audit_fields, audit_rows)
    write_tsv(args.out_dir / "Target.MAIN.purified.tsv", audit_fields, purified_rows)
    write_tsv(args.out_dir / "Target.MAIN.umi_shared_pairs.tsv", PAIR_FIELDS, pair_rows)

    summary_by_mode = {}
    for mode in ("umi_only", "tube_umi"):
        ms = [mode_metrics[mode][info["idx"]] for info in row_infos]
        preset_stats = {}
        for thr in PRESET_THRESHOLDS:
            kept = sum(
                1 for m in ms
                if is_purified_pass(m["shared_pct"], m["shared_umi"], m["exclusive_umi"], thr, args.min_exclusive_umi)
            )
            preset_stats[f"le_{thr}pct"] = {"pass": kept, "filtered": len(ms) - kept}
        summary_by_mode[mode] = {
            "rows_with_shared_umis": sum(1 for m in ms if m["shared_umi"] > 0),
            "roles": dict(sorted(Counter(m["role"] for m in ms).items())),
            "pass_at_default_threshold": sum(
                1 for m in ms
                if is_purified_pass(
                    m["shared_pct"], m["shared_umi"], m["exclusive_umi"], args.max_shared_pct, args.min_exclusive_umi
                )
            ),
            "filtered_at_default_threshold": sum(
                1 for m in ms
                if not is_purified_pass(
                    m["shared_pct"], m["shared_umi"], m["exclusive_umi"], args.max_shared_pct, args.min_exclusive_umi
                )
            ),
            "preset_thresholds": preset_stats,
        }

    summary = {
        "main_tsv": str(args.main_tsv),
        "target_result_dir": str(args.target_result_dir),
        "default_max_shared_pct": args.max_shared_pct,
        "default_match_mode": active_mode,
        "min_exclusive_umi": args.min_exclusive_umi,
        "total_main_events": len(row_infos),
        "distinct_breakpoints": len(rows_by_event),
        "multi_sample_breakpoints": sum(1 for grp in rows_by_event.values() if len({x["sample"] for x in grp}) >= 2),
        "multi_sample_main_rows": sum(1 for info in row_infos if mode_metrics[active_mode][info["idx"]]["event_sample_count"] >= 2),
        "shared_pairs_count": len(pair_rows),
        "by_match_mode": summary_by_mode,
    }
    tmp_sum = args.out_dir / "umi_purify_summary.json.tmp"
    tmp_sum.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp_sum.replace(args.out_dir / "umi_purify_summary.json")

    config_payload = {
        "default_max_shared_pct": args.max_shared_pct,
        "default_match_mode": active_mode,
        "min_exclusive_umi": args.min_exclusive_umi,
        "orig_fields": orig_fields,
        "preset_thresholds": list(PRESET_THRESHOLDS),
    }
    template = (HERE / "index.template.html").read_text(encoding="utf-8")
    html = template.replace("<!-- PURIFY_SCOPE -->", args.scope)
    for token, obj in (("PURIFY_DATA", records_for_html), ("PURIFY_CONFIG", config_payload)):
        payload = json.dumps(obj, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")
        html = html.replace(f"<!-- {token} -->", payload)

    tmp_html = args.out_dir / "index.html.tmp"
    tmp_html.write_text(html, encoding="utf-8")
    tmp_html.replace(args.out_dir / "index.html")

    if args.out_dir.resolve() != HERE:
        for asset in ("app.js", "style.css"):
            shutil.copyfile(HERE / asset, args.out_dir / asset)

    print(
        f"[Purify_UMI] MAIN={len(row_infos)} | multi_sample_rows={summary['multi_sample_main_rows']} "
        f"| shared_umi_rows={summary_by_mode[active_mode]['rows_with_shared_umis']} "
        f"| PASS(<={args.max_shared_pct}%)={summary_by_mode[active_mode]['pass_at_default_threshold']} "
        f"| FILTERED={summary_by_mode[active_mode]['filtered_at_default_threshold']}"
    )
    print(f"[OUT] {args.out_dir / 'index.html'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
