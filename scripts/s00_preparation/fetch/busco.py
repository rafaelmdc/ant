#!/usr/bin/env python3
"""Snapshot BUSCO's dataset index: each lineage's release and MD5 (network).

Writes data/sources/sample/busco_file_versions.tsv and its sources.json entry. Run with
`make fetch-busco`; build_sample_manifest.py takes the s02 lineage's release and MD5 from it.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import snapshot  # noqa: E402

INDEX = "https://busco-data.ezlab.org/v5/data/file_versions.tsv"


def main() -> int:
    when = snapshot.retrieved(snapshot.SAMPLE)
    entry = snapshot.save(
        snapshot.SAMPLE, "busco_file_versions.tsv", snapshot.get(INDEX), INDEX, when
    )
    snapshot.record(snapshot.SAMPLE, [entry])
    print(f"BUSCO index saved; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
