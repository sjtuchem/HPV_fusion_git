#!/usr/bin/env python3
"""Claim an empty result directory or verify this release owns it."""

import json
import sys
from pathlib import Path

OWNER = ".hpv-target"


def claim(root):
    root.mkdir(parents=True, exist_ok=True)
    owner = root / OWNER
    if owner.is_symlink():
        raise ValueError("Result ownership marker must live in the result directory")
    if not owner.is_dir():
        if any(root.iterdir()) and not owner.is_dir():
            raise ValueError("Use a new empty result directory instead of %s" % root)
        owner.mkdir(exist_ok=True)


def main():
    root = Path(sys.argv[1]).resolve()
    for name in sys.argv[2:]:
        if not name or name in {".", "..", "_batch_logs", OWNER} or "/" in name:
            raise ValueError("Unsafe sample name: %s" % name)
        sample = root / name
        for path in (sample, *(sample / part for part in ("work", "audit", "final", "logs", "logs/state", "hpv16_226"))):
            if path.is_symlink():
                raise ValueError("Refusing a symlink in the output path: %s" % path)
        manifest = sample / "logs" / (name + ".run_manifest.json")
        if manifest.is_file():
            version = json.loads(manifest.read_text(encoding="utf-8")).get("pipeline_version", "")
            if not version.startswith("5.0.0-early-rescue-"):
                raise ValueError("Existing sample belongs to an incompatible pipeline: " + str(sample))
    if (root / "_batch_logs").is_symlink():
        raise ValueError("Refusing a symlinked batch log directory")
    claim(root)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        sys.exit("[ERROR] " + str(error))
