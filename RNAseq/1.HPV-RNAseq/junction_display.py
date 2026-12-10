"""Select an observed representative and extract its aligned junction window."""

from fusion_common import cigar_metrics, parse_cigar, revcomp

COLUMNS = (
    "representative_sequence_id", "representative_event_id", "representative_normalization_type",
    "representative_raw_reads", "junction_sequence", "junction_left_arm", "junction_left_sequence",
    "junction_gap_sequence", "junction_right_arm", "junction_right_sequence",
    "junction_display_reverse_complemented", "representative_status",
)


def query_span(row, arm, length):
    start, end = (row.get(f"{arm}_query_{field}0") for field in ("start", "end"))
    if start not in ("", None) and end not in ("", None):
        return int(start), int(end)
    cigar = row.get(arm + "_cigar", "")
    if not cigar or cigar == "*":
        return None
    consumed = sum(n for n, op in parse_cigar(cigar) if op in "MIX=SH")
    if consumed != length:
        return None
    metrics = cigar_metrics(cigar, length, row[arm + "_strand"] == "-")
    return metrics.query_start0, metrics.query_end0


def select_representatives(evidence, sequences, key, primary, pass_column, hpv_first=False):
    best = {}
    for row in evidence:
        if str(row.get(pass_column, "")) != "1":
            continue
        group = key(row)
        sid = row["sequence_id"]
        sequence = sequences[sid]["sequence"]
        orientation = row["query_orientation"]
        if orientation == "HPV->human(R)":
            left, right = "hpv", "human"
        elif orientation == "human(L)->HPV":
            left, right = "human", "hpv"
        else:
            continue
        hpv_span = query_span(row, "hpv", len(sequence))
        if hpv_span is None:
            continue
        human_start = row.get("human_query_start0")
        human_end = row.get("human_query_end0")
        if human_start not in ("", None) and human_end not in ("", None):
            human_span = int(human_start), int(human_end)
        else:
            # Legacy audits used STAR queries cut from the exact HPV flank.
            offset = hpv_span[1] if left == "hpv" else 0
            flank_length = len(sequence) - offset if left == "hpv" else hpv_span[0]
            flank = query_span(row, "human", flank_length)
            if flank is None:
                continue
            human_span = flank[0] + offset, flank[1] + offset
        left_span, right_span = (hpv_span, human_span) if left == "hpv" else (human_span, hpv_span)
        left_start, left_end = left_span
        right_start, right_end = right_span
        if not 0 <= left_start < left_end <= right_start < right_end <= len(sequence):
            continue
        if right_start - left_end != int(row["junction_gap_bases"]):
            continue
        left_bases = sequence[max(left_start, left_end - 30):left_end]
        right_bases = sequence[right_start:min(right_end, right_start + 30)]
        gap = sequence[left_end:right_start]
        anchors = [int(row.get(f"{arm}_junction_exact_anchor_bases") or 0) for arm in (left, right)]
        original_ids = row.get("_originals_by_threshold", {}).get(primary, row.get("_original_ids"))
        if original_ids is not None:
            count = sum(int(row["_original_metadata"][original]["raw_read_count"]) for original in original_ids)
        else:
            count = int(row["raw_read_count"])
        rank = (bool(gap), -min(anchors), -sum(anchors), -count, sid, row["event_id"])
        if group in best and rank >= best[group][0]:
            continue
        flip = hpv_first and left == "human"
        if flip:
            left, right = right, left
            left_bases, gap, right_bases = revcomp(right_bases), revcomp(gap), revcomp(left_bases)
        best[group] = (rank, {
            "representative_sequence_id": sid,
            "representative_event_id": row["event_id"],
            "representative_normalization_type": row.get("normalization_types", ""),
            "representative_raw_reads": count,
            "junction_sequence": left_bases + gap + right_bases,
            "junction_left_arm": left.upper(),
            "junction_left_sequence": left_bases,
            "junction_gap_sequence": gap,
            "junction_right_arm": right.upper(),
            "junction_right_sequence": right_bases,
            "junction_display_reverse_complemented": int(flip),
            "representative_status": "OBSERVED",
        })
    return {group: value for group, (_, value) in best.items()}
