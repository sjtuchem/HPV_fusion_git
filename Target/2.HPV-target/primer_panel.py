"""Read panel definitions and verify reference-bound primer hypotheses."""

import csv

from fusion_common import iter_fasta, revcomp

FIELDS = (
    "primer_id", "primer_sequence", "primer_role", "target_type", "target_accession",
    "target_start", "target_end", "primer_strand", "expected_library_position",
    "reference_version",
)


def load_panel(path):
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="," if str(path).lower().endswith(".csv") else "\t")
        if not set(FIELDS).issubset(reader.fieldnames or []):
            raise ValueError("Panel must contain " + ", ".join(FIELDS))
        panel = {}
        for row in reader:
            pid = row["primer_id"].strip()
            sequence = row["primer_sequence"].strip().upper()
            if not pid or pid in panel or not sequence or set(sequence) - set("ACGT"):
                raise ValueError("Invalid or duplicate primer: %s" % pid)
            panel[pid] = {field: row[field].strip() for field in FIELDS}
            panel[pid]["primer_sequence"] = sequence
        return panel


def verify_anchor(reference, primer, nonprimer, breakpoint):
    sequence = primer["primer_sequence"]
    if (primer["primer_strand"] != "+" or
            primer["expected_library_position"] != "oriented_start_or_adjacent_cassette"):
        raise ValueError("Anchor runner needs a validated forward reference and layout policy")
    start, end = int(primer["target_start"]), int(primer["target_end"])
    if start < 1 or end - start + 1 != len(sequence) or end + len(nonprimer) != breakpoint:
        raise ValueError("Inconsistent primer and breakpoint coordinates")
    if primer["reference_version"] != primer["target_accession"]:
        raise ValueError("Anchor requires a versioned reference accession")
    accessions = []
    target_occurrences = 0
    for accession, bases in iter_fasta(str(reference)):
        if accession == primer["target_accession"]:
            target_occurrences += 1
            if bases[start - 1:breakpoint] != sequence + nonprimer:
                raise ValueError("Primer + template flank does not match the supplied reference")
        if sequence in bases or revcomp(sequence) in bases:
            accessions.append(accession)
    if target_occurrences != 1:
        raise ValueError("Expected one record for " + primer["target_accession"])
    return sorted(set(accessions))
