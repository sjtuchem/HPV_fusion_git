"""UMI quality evidence and direction-local fragment-level correction."""

from collections import defaultdict
from statistics import median

from fusion_common import UMI_ELIGIBLE_STATUSES, UMI_LEN, X7_FWD, X7_RC, _find_all, classify_pair_umi, revcomp


def assess_pair(left, right, min_base_q=20, min_mean_q=25, max_low=0):
    umi, extraction, sources = classify_pair_umi(left[1], right[1])
    hits = defaultdict(list)
    out = dict(umi_sequence=umi if extraction in UMI_ELIGIBLE_STATUSES else "",
               umi_source=sources, umi_extraction_status=extraction,
               r1_umi_base_qualities="", r2_umi_base_qualities="", umi_quality_status="INELIGIBLE_STRUCTURE",
               umi_base_qualities="", umi_min_quality="", umi_mean_quality="", umi_low_quality_base_count="",
               _quality_profiles=())
    if extraction not in UMI_ELIGIBLE_STATUSES:
        return out
    for label, (_, sequence, quality) in (("R1", left), ("R2", right)):
        for site, x7 in (("X7_FWD", X7_FWD), ("X7_RC", X7_RC)):
            if not any(source.startswith(label + ":" + site + ":") for source in sources.split(";")):
                continue
            for start in _find_all(sequence, x7):
                edge = start + len(x7)
                if site == "X7_FWD" and start >= UMI_LEN and sequence[start - UMI_LEN:start] == umi:
                    values = quality[start - UMI_LEN:start]
                elif site == "X7_RC" and revcomp(sequence[edge:edge + UMI_LEN]) == umi:
                    values = quality[edge:edge + UMI_LEN][::-1]
                else:
                    continue
                scores = tuple(ord(char) - 33 for char in values)
                if len(scores) == UMI_LEN and all(0 <= score <= 93 for score in scores):
                    hits[label].append(scores)
    for label in ("R1", "R2"):
        out[label.lower() + "_umi_base_qualities"] = ";".join(",".join(map(str, scores)) for scores in hits.get(label, ()))
    # Repeated motifs in one mate are audited, rather than choosing a favorable hit.
    expected = {item.split(":", 1)[0] for item in sources.split(";") if item}
    if hits.keys() != expected or any(len(profiles) != 1 for profiles in hits.values()):
        out["umi_quality_status"] = "AMBIGUOUS_QUALITY_COORDINATES"
        return out
    profiles = tuple(hits[label][0] for label in ("R1", "R2") if hits.get(label))
    combined = tuple(min(values) for values in zip(*profiles))
    low = sum(score < min_base_q for score in combined)
    mean = sum(combined) / len(combined)
    out.update(umi_base_qualities=",".join(map(str, combined)), umi_min_quality=min(combined),
               umi_mean_quality=mean, umi_low_quality_base_count=low, _quality_profiles=combined,
               umi_quality_status="PASS" if low <= max_low and mean >= min_mean_q else "LOW_QUALITY")
    return out


def quality_aware_families(rows, parent_min_q=30, child_max_q=24, require_higher_count=True):
    """Summarize one direction-specific event. Low-quality families may attach to one root."""
    profiles = defaultdict(dict)
    for row in rows:
        if row["umi_sequence"] and row["_quality_profiles"]:
            profiles[row["tube"], row["umi_sequence"]][row["fragment_id"]] = row
    valid = {key for key, fragments in profiles.items()
             if any(row["umi_quality_status"] == "PASS" for row in fragments.values())}
    parent_keys = defaultdict(set)
    for tube, key in valid:
        for offset in range(len(key)):
            parent_keys[tube, offset, key[:offset] + key[offset + 1:]].add(key)
    corrections = {}
    for (tube, word), members in profiles.items():
        if (tube, word) in valid:
            continue
        candidates = set()
        for offset in range(len(word)):
            child_quality = median(row["_quality_profiles"][offset] for row in members.values())
            if child_quality > child_max_q:
                continue
            for parent in parent_keys[tube, offset, word[:offset] + word[offset + 1:]]:
                support = profiles[tube, parent]
                if len(support) < 2 * len(members) - 1 or (
                    require_higher_count and len(support) <= len(members)
                ):
                    continue
                if len(support) == len(members) == 1:
                    continue
                parent_quality = [row["_quality_profiles"][offset] for row in support.values()
                                  if row["umi_quality_status"] == "PASS"]
                if median(parent_quality) >= parent_min_q:
                    candidates.add(parent)
        if len(candidates) == 1:
            corrections[tube, word] = next(iter(candidates))
    return valid, corrections
