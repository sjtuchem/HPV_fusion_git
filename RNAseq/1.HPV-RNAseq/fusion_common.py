#!/usr/bin/env python3
"""Shared FASTQ, technical-cassette and SAM/CIGAR helpers."""

from __future__ import annotations

import gzip
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, TextIO, Tuple


X7_FWD = "GTGCAAG"
X7_RC = "CTTGCAC"
TECHNICAL_H15_LEN = 15
TECHNICAL_H15_BASES = frozenset("ACT")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def open_text_auto(path: str, mode: str = "rt"):
    if path == "-":
        return sys.stdin if "r" in mode else sys.stdout
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode, encoding="utf-8")


def normalize_read_id(header: str) -> str:
    """Normalize Illumina/PEAR FASTQ identifiers without losing internal punctuation."""
    read_id = header.strip().split()[0]
    if read_id.startswith("@"):
        read_id = read_id[1:]
    return re.sub(r"/[12]$", "", read_id)


def parse_fragment_read_id(read_id: str) -> Tuple[str, str]:
    """Return (canonical_fragment_id, mate_source) from a normalized FASTQ read ID."""
    for suffix, source in (
        ("|RNA_ASSEMBLED", "assembled"),
        ("|RNA_UNASSEMBLED_R1", "unassembled_R1"),
        ("|RNA_UNASSEMBLED_R2", "unassembled_R2"),
    ):
        if read_id.endswith(suffix):
            return read_id[:-len(suffix)], source
    cluster, marker, label = read_id.rpartition("|HPVF|")
    if marker and "|" in label:
        tube, _, source = label.partition("|")
        return "%s:%s" % (tube, cluster), source
    return read_id, "untagged"


def collect_sequence_fragments(
    merged_fastq: str,
    sequence_to_id: Dict[str, str],
) -> Tuple[Dict[str, Set[str]], Dict[Tuple[str, str], Tuple[Set[str], int]]]:
    """Stream merged_fastq once and collect fragment IDs only for needed exact sequences."""
    fragments_by_seq: Dict[str, Set[str]] = {sid: set() for sid in sequence_to_id.values()}
    pair_details: Dict[Tuple[str, str], Tuple[Set[str], int]] = {}
    if not sequence_to_id:
        return fragments_by_seq, pair_details
    for read_id, sequence, _ in iter_fastq(merged_fastq):
        sid = sequence_to_id.get(sequence)
        if sid is None:
            continue
        fragment_id, mate_source = parse_fragment_read_id(read_id)
        fragments_by_seq[sid].add(fragment_id)
        key = (sid, fragment_id)
        existing = pair_details.get(key)
        if existing is None:
            pair_details[key] = ({mate_source}, 1)
        else:
            existing[0].add(mate_source)
            pair_details[key] = (existing[0], existing[1] + 1)
    return fragments_by_seq, pair_details


def count_fragment_support(
    sequence_ids: Iterable[str],
    fragments_by_sequence: Dict[str, Set[str]],
) -> Tuple[int, int]:
    """Count (distinct_fragment_sequence_signatures, distinct_fragments) across sequence_ids."""
    seqs_by_fragment: Dict[str, Set[str]] = {}
    for sid in sequence_ids:
        for fragment_id in fragments_by_sequence[sid]:
            seqs_by_fragment.setdefault(fragment_id, set()).add(sid)
    signatures = {tuple(sorted(sids)) for sids in seqs_by_fragment.values()}
    return len(signatures), len(seqs_by_fragment)


def iter_fastq(path: str) -> Iterator[Tuple[str, str, str]]:
    with open_text_auto(path, "rt") as handle:
        record_number = 0
        while True:
            header = handle.readline()
            if not header:
                break
            record_number += 1
            seq = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            qual = handle.readline().rstrip("\r\n")
            if not seq or not plus or not qual:
                raise ValueError("Incomplete FASTQ record %d in %s" % (record_number, path))
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("Malformed FASTQ record %d in %s" % (record_number, path))
            if len(seq) != len(qual):
                raise ValueError("Sequence/quality length mismatch in record %d of %s" % (record_number, path))
            yield normalize_read_id(header), seq.upper(), qual


def iter_fasta(path: str) -> Iterator[Tuple[str, str]]:
    name: Optional[str] = None
    chunks: List[str] = []
    with open_text_auto(path, "rt") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                if name is None:
                    raise ValueError("FASTA sequence occurs before a header in %s" % path)
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks).upper()


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()


def _find_all(seq: str, pattern: str) -> List[int]:
    positions: List[int] = []
    start = 0
    while True:
        pos = seq.find(pattern, start)
        if pos < 0:
            return positions
        positions.append(pos)
        start = pos + 1


def _is_technical_h15(sequence: str) -> bool:
    return len(sequence) == TECHNICAL_H15_LEN and all(
        base in TECHNICAL_H15_BASES for base in sequence.upper()
    )


def detect_technical_intervals(seq: str) -> List[Tuple[int, int]]:
    """Locate complete H15-X7-N11 cassettes as 0-based half-open query intervals."""
    seq = seq.upper()
    intervals: List[Tuple[int, int]] = []
    for pos in _find_all(seq, X7_FWD):
        end = pos + len(X7_FWD)
        if (
            pos >= TECHNICAL_H15_LEN
            and end + 11 <= len(seq)
            and _is_technical_h15(seq[pos - TECHNICAL_H15_LEN:pos])
        ):
            intervals.append((pos - TECHNICAL_H15_LEN, end + 11))
    for pos in _find_all(seq, X7_RC):
        end = pos + len(X7_RC)
        if pos >= 11 and end + TECHNICAL_H15_LEN <= len(seq):
            if _is_technical_h15(revcomp(seq[end:end + TECHNICAL_H15_LEN])):
                intervals.append((pos - 11, end + TECHNICAL_H15_LEN))
    if not intervals:
        return []
    merged: List[Tuple[int, int]] = []
    for start0, end0 in sorted(intervals):
        if merged and start0 <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end0))
        else:
            merged.append((start0, end0))
    return merged


def interval_overlap(start0: int, end0: int, intervals: Sequence[Tuple[int, int]]) -> int:
    return sum(max(0, min(end0, right) - max(start0, left)) for left, right in intervals)


def parse_cigar(cigar: str) -> List[Tuple[int, str]]:
    parts = [(int(length), op) for length, op in CIGAR_RE.findall(cigar)]
    if not parts or "".join("%d%s" % item for item in parts) != cigar:
        raise ValueError("Unsupported or malformed CIGAR: %s" % cigar)
    return parts


def _outer_clip(parts: Sequence[Tuple[int, str]], from_left: bool) -> int:
    iterable = parts if from_left else reversed(parts)
    total = 0
    for length, op in iterable:
        if op in ("S", "H"):
            total += length
        else:
            break
    return total


@dataclass(frozen=True)
class CigarMetrics:
    query_start0: int
    query_end0: int
    match_bases: int
    aligned_query_bases: int
    ref_bases: int
    left_clip: int
    right_clip: int


def cigar_metrics(cigar: str, query_length: int, reverse: bool) -> CigarMetrics:
    """Return half-open query coordinates in the original input-read orientation."""
    parts = parse_cigar(cigar)
    left_aligned_clip = _outer_clip(parts, True)
    right_aligned_clip = _outer_clip(parts, False)
    if left_aligned_clip + right_aligned_clip > query_length:
        raise ValueError("CIGAR clipping exceeds query length: %s, qlen=%d" % (cigar, query_length))

    if reverse:
        query_start0 = right_aligned_clip
        query_end0 = query_length - left_aligned_clip
    else:
        query_start0 = left_aligned_clip
        query_end0 = query_length - right_aligned_clip

    match_bases = sum(length for length, op in parts if op in ("M", "=", "X"))
    aligned_query_bases = sum(length for length, op in parts if op in ("M", "I", "=", "X"))
    ref_bases = sum(length for length, op in parts if op in ("M", "D", "N", "=", "X"))
    return CigarMetrics(
        query_start0=query_start0,
        query_end0=query_end0,
        match_bases=match_bases,
        aligned_query_bases=aligned_query_bases,
        ref_bases=ref_bases,
        left_clip=query_start0,
        right_clip=query_length - query_end0,
    )


def reference_boundary(ref_start1: int, ref_end1: int, reverse: bool, query_side: str) -> int:
    """Reference base at the start/end boundary of an alignment in original-query orientation."""
    if query_side not in ("start", "end"):
        raise ValueError("query_side must be start or end")
    if query_side == "start":
        return ref_end1 if reverse else ref_start1
    return ref_start1 if reverse else ref_end1


def parse_sam_tags(fields: Sequence[str]) -> Dict[str, str]:
    tags: Dict[str, str] = {}
    for field in fields[11:]:
        pieces = field.split(":", 2)
        if len(pieces) == 3:
            tags[pieces[0]] = pieces[2]
    return tags


def wrap_fasta(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def ensure_parent(path: str) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)


ALIGNMENT_QUALITY_FIELDS = (
    "paired_alignment_bases", "aligned_query_bases", "reference_span_bases",
    "exact_match_bases", "mismatch_bases", "ambiguous_bases", "insertion_bases",
    "deletion_bases", "reference_skip_bases", "soft_clip_bases", "hard_clip_bases",
    "alignment_identity", "longest_exact_match_run", "exact_match_query_intervals0",
    "mismatch_query_positions0", "alignment_metrics_status", "alignment_metrics_source",
    "alignment_metrics_reason",
)
MD_TOKEN = re.compile(r"[0-9]+|\^[A-Za-z]+|[A-Za-z]")
CANONICAL_BASES = frozenset("ACGT")


def _md_columns(md, expected_columns):
    tokens = MD_TOKEN.findall(md)
    if not tokens or "".join(tokens) != md:
        raise ValueError("malformed MD")
    columns = []
    for token in tokens:
        if token[0].isdigit():
            length = int(token)
            if len(columns) + length > expected_columns:
                raise ValueError("MD spans more columns than CIGAR")
            columns.extend([("=", None)] * length)
        elif token.startswith("^"):
            columns.extend(("D", base) for base in token[1:].upper())
        else:
            columns.append(("X", token.upper()))
        if len(columns) > expected_columns:
            raise ValueError("MD spans more columns than CIGAR")
    if len(columns) != expected_columns:
        raise ValueError("MD column count disagrees with CIGAR")
    return iter(columns)


def _position_intervals(positions):
    intervals = []
    for p in sorted(positions):
        if intervals and intervals[-1][1] == p:
            intervals[-1] = (intervals[-1][0], p + 1)
        else:
            intervals.append((p, p + 1))
    return intervals


def calculate_alignment_metrics(cigar, md, nm, query_length, reverse, query_sequence=None,
                                reference_sequence=None, trust_nm=True):
    """Measure one alignment; positions are on the original input query (0-based).

    reference_sequence, when supplied, is the exact forward-reference slice
    addressed by the CIGAR, including any skipped reference sequence.
    """
    values = dict.fromkeys(ALIGNMENT_QUALITY_FIELDS)
    values.update(alignment_metrics_status="unavailable", alignment_metrics_source="none",
                  alignment_metrics_reason="", _operations=None)
    try:
        parts = parse_cigar(cigar)
        counts = {op: sum(n for n, kind in parts if kind == op) for op in "MISHDN=X"}
        paired = counts["M"] + counts["="] + counts["X"]
        insertions, deletions = counts["I"], counts["D"]
        ref_span = paired + deletions + counts["N"]
        values.update(paired_alignment_bases=paired, aligned_query_bases=paired + insertions,
                      reference_span_bases=ref_span, insertion_bases=insertions,
                      deletion_bases=deletions, reference_skip_bases=counts["N"],
                      soft_clip_bases=counts["S"], hard_clip_bases=counts["H"])
        if paired + insertions + counts["S"] + counts["H"] != query_length or any(n == 0 for n, _ in parts):
            raise ValueError("CIGAR disagrees with full query length")
        if query_sequence is not None:
            query_sequence = query_sequence.upper()
            if len(query_sequence) != query_length:
                raise ValueError("original query sequence length differs")
        md = None if md in (None, "", "*", ".") else md
        nm = None if nm in (None, "", "*", ".") else int(nm)
        if nm is not None and nm < 0:
            raise ValueError("NM cannot be negative")
        if not paired + insertions + deletions:
            values["alignment_metrics_reason"] = "zero identity denominator"
            return values
        if md is None and counts["M"] and reference_sequence is None:
            if nm is None or not trust_nm:
                values["alignment_metrics_reason"] = "M without MD, reference or trusted NM"
                return values
            mismatch = nm - insertions - deletions
            values["alignment_metrics_source"] = "NM_only"
            if not counts["X"] <= mismatch <= counts["X"] + counts["M"]:
                raise ValueError("NM disagrees with CIGAR")
            if query_sequence is not None:
                aligned = revcomp(query_sequence) if reverse else query_sequence
                offset = 0
                for n, op in parts:
                    if op in ("M", "=", "X") and any(base not in CANONICAL_BASES for base in aligned[offset:offset+n]):
                        values["alignment_metrics_reason"] = "ambiguous paired query bases with NM-only counts"
                        return values
                    if op in ("M", "=", "X", "I", "S", "H"):
                        offset += n
            exact = paired - mismatch
            values.update(exact_match_bases=exact, mismatch_bases=mismatch, ambiguous_bases=0,
                          alignment_identity=exact / (paired + insertions + deletions),
                          alignment_metrics_status="ok")
            return values

        values["alignment_metrics_source"] = ("reference" if reference_sequence is not None
                                               else "CIGAR_MD" if md is not None else "CIGAR_EQX")
        if reference_sequence is not None:
            reference_sequence = reference_sequence.upper()
            if query_sequence is None or len(reference_sequence) != ref_span:
                raise ValueError("reference verification requires full query and exact reference span")
        md_positions = _md_columns(md, paired + deletions) if md is not None else None
        aligned_query = revcomp(query_sequence) if reverse and query_sequence is not None else query_sequence
        q = r = reported_mismatches = ambiguous = 0
        operations = []
        for n, op in parts:
            if op in ("S", "H"):
                q += n
                continue
            if op == "P":
                continue
            if op == "N":
                r += n
                operations.append(("N", None))
                continue
            for _ in range(n):
                position = query_length - 1 - q if reverse else q
                if op == "I":
                    operations.append(("I", position))
                    q += 1
                    continue
                status, md_base = next(md_positions) if md_positions is not None else (op, None)
                ref_base = reference_sequence[r] if reference_sequence is not None else md_base
                if reference_sequence is not None and md_base is not None and md_base != ref_base:
                    raise ValueError("MD disagrees with supplied reference bases")
                if op == "D":
                    if status != "D":
                        raise ValueError("MD deletion disagrees with CIGAR")
                    operations.append(("D", None))
                    r += 1
                    continue
                query_base = aligned_query[q] if aligned_query is not None else None
                if status == "D" or (op in ("=", "X") and status != op):
                    raise ValueError("MD match/mismatch disagrees with CIGAR")
                if reference_sequence is not None:
                    verified = "=" if query_base == ref_base else "X"
                    if status in ("=", "X") and query_base in CANONICAL_BASES and ref_base in CANONICAL_BASES and verified != status:
                        raise ValueError("reference disagrees with CIGAR or MD")
                    if status == "M":
                        status = verified
                if (status == "X" and md_base in CANONICAL_BASES and md_base == query_base):
                    raise ValueError("MD mismatch duplicates the query base")
                reported_mismatches += status == "X"
                if ((query_base is not None and query_base not in CANONICAL_BASES)
                        or (ref_base is not None and ref_base not in CANONICAL_BASES)):
                    ambiguous += 1
                    status = "?"
                operations.append((status, position))
                q += 1
                r += 1
        if trust_nm and nm is not None and nm != reported_mismatches + insertions + deletions:
            raise ValueError("NM disagrees with positional mismatch and indel counts")
        exact_positions = [p for state, p in operations if state == "="]
        mismatch_positions = sorted(p for state, p in operations if state in ("X", "?"))
        longest = current = 0
        for state, _ in operations:
            current = current + 1 if state == "=" else 0
            longest = max(longest, current)
        if reverse:
            operations.reverse()
        values.update(exact_match_bases=len(exact_positions), mismatch_bases=len(mismatch_positions),
                      ambiguous_bases=ambiguous, alignment_identity=len(exact_positions) / (paired + insertions + deletions),
                      longest_exact_match_run=longest, exact_match_query_intervals0=_position_intervals(exact_positions),
                      mismatch_query_positions0=mismatch_positions, alignment_metrics_status="ok",
                      _operations=operations)
    except (ValueError, StopIteration) as exc:
        values.update(alignment_metrics_status="inconsistent", alignment_metrics_reason=str(exc) or "MD ended early")
    return values




def junction_exact_anchor(metrics, query_side):
    """Count consecutive exact matches inward from the junction-facing end."""
    operations = metrics["_operations"]
    if metrics["alignment_metrics_status"] != "ok" or operations is None:
        return None
    anchor = 0
    for status, _ in operations if query_side == "start" else reversed(operations):
        if status != "=":
            break
        anchor += 1
    return anchor


HPV_COMPETITION_FIELDS = (
    "hpv_all_qualified_type_list", "hpv_best_score_type_list", "hpv_near_best_type_list",
    "hpv_distinct_type_count", "hpv_distinct_position_count", "hpv_position_confident",
)
JUNCTION_AUDIT_FIELDS = (
    "hpv_query_start0", "hpv_query_end0", "human_query_start0", "human_query_end0",
    "junction_gap_sequence", "hpv_junction_exact_anchor_bases", "human_junction_exact_anchor_bases",
    "full_human_primary_fraction", "full_human_compatible_union_fraction", "full_human_best_chain_fraction",
    "full_human_alignment_class", "full_human_union_filter_pass", "pass_hpv_mapq_strict", "pass_junction_anchor",
)
