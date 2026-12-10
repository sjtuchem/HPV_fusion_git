"""Conservative query coverage across compatible co-linear human alignments."""


def coverage(intervals):
    total = 0
    right = 0
    for lo, hi in sorted(intervals):
        total += max(0, hi - max(lo, right))
        right = max(right, hi)
    return total


def fractions(primary, supplementary, length, min_mapq, min_identity):
    if not primary:
        return 0.0, 0.0, 0.0, "NO_PRIMARY"
    qp = ("human_query_start0", "human_query_end0")
    interval = lambda row: (row[qp[0]], row[qp[1]])
    primary_fraction = coverage([interval(primary)]) / length
    mode = "SPLICED" if "N" in primary["cigar"] else "CONTIGUOUS"
    primary_identity = primary["quality"]["alignment_identity"]
    if (not min_mapq <= primary["mapq"] < 255 or primary["nh"] != 1
            or primary_identity is None or primary_identity < min_identity):
        return primary_fraction, 0.0, 0.0, mode
    largest = coverage([interval(primary)])
    union = largest
    rows = [primary]
    for row in supplementary:
        if row["human_chr"] != primary["human_chr"] or row["reverse"] != primary["reverse"]:
            continue
        if not min_mapq <= row["mapq"] < 255 or row["nh"] != 1:
            continue
        identity = row["quality"]["alignment_identity"]
        if identity is not None and identity >= min_identity:
            rows.append(row)

    def reference(row):
        lo, hi = row["human_ref_start1"], row["human_ref_end1"]
        return (-hi, -lo) if row["reverse"] else (lo, hi)

    def compatible(left, right):
        ql, qr = interval(left), interval(right)
        rl, rr = reference(left), reference(right)
        query_overlap = max(0, ql[1] - qr[0])
        ref_overlap = max(0, rl[1] - rr[0] + 1)
        return (ql[0] <= qr[0] and ql[1] < qr[1] and rl[0] <= rr[0] and rl[1] < rr[1]
                and abs(query_overlap - ref_overlap) <= 5 and rr[0] - rl[1] <= 500000)

    ordered = sorted(rows, key=interval)
    # Only chains containing the primary can supply a strict alternative.
    for allow_overlap in (True, False):
        best = []
        for i, row in enumerate(ordered):
            lo, hi = interval(row)
            results = {row is primary: hi - lo}
            for j, prior in enumerate(ordered[:i]):
                if not compatible(prior, row) or (not allow_overlap and interval(prior)[1] > lo):
                    continue
                for includes, previous in best[j].items():
                    key = includes or row is primary
                    score = previous + hi - max(lo, interval(prior)[1])
                    results[key] = max(results.get(key, 0), score)
            best.append(results)
        maximum = max((row.get(True, 0) for row in best), default=0)
        if allow_overlap:
            union = maximum
        else:
            largest = maximum
    if union > coverage([interval(primary)]):
        mode = "COMPATIBLE_SUPPLEMENTARY"
    elif supplementary:
        mode += "_OTHER_SUPPLEMENTARY"
    return primary_fraction, union / length, largest / length, mode
