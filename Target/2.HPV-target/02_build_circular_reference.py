#!/usr/bin/env python3
"""Append a configurable prefix and record unpadded HPV reference lengths."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

from fusion_common import iter_fasta, wrap_fasta


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("out_dir", type=Path)
    parser.add_argument("--padding", type=int, default=604)
    parser.add_argument("--bwa", default="bwa")
    args = parser.parse_args()
    if args.padding < 1:
        parser.error("--padding must be positive")
    args.out_dir.mkdir(parents=True, exist_ok=False)
    fasta = args.out_dir / "hpv.circular.fa"
    lengths = {}
    with fasta.open("w", encoding="ascii") as handle:
        for accession, sequence in iter_fasta(str(args.reference)):
            if accession in lengths or not sequence:
                raise ValueError("Duplicate or empty FASTA record: " + accession)
            lengths[accession] = len(sequence)
            prefix = sequence[:min(args.padding, len(sequence) - 1)]
            handle.write(">%s\n%s\n" % (accession, wrap_fasta(sequence + prefix)))
    if not lengths:
        raise ValueError("No reference accessions")
    digest = hashlib.sha256(fasta.read_bytes()).hexdigest()
    subprocess.run([args.bwa, "index", str(fasta)], check=True)
    (args.out_dir / "hpv.circular.json").write_text(json.dumps({
        "mode": "circular_padded", "padding_limit": args.padding, "source": str(args.reference.resolve()),
        "source_sha256": hashlib.sha256(args.reference.read_bytes()).hexdigest(),
        "padded_sha256": digest, "original_lengths": lengths,
    }, sort_keys=True, indent=2) + "\n")


if __name__ == "__main__":
    main()
