#!/usr/bin/env python3
"""Snapshot the ERDA listing of GAGA's per-species genome and annotation bundles (network).

Writes data/sources/sample/erda_genome_bundles.json and its sources.json entry. Run with
`make fetch-erda`; the offline builder build_sample_manifest.py reads it.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sample  # noqa: E402
import snapshot  # noqa: E402

LISTING = (
    "https://sid.erda.dk/cgi-sid/ls.py?share_id=fU0yBp3NH5"
    "&current_dir=01_Genome_and_annotations&flags=f"
)


def main() -> int:
    when = snapshot.retrieved(snapshot.SAMPLE)
    files = sample.parse_erda_listing(snapshot.get(LISTING).decode("utf-8", errors="replace"))
    payload = {"url": LISTING, "retrieved_utc": when, "files": files}
    entry = snapshot.save_json(snapshot.SAMPLE, "erda_genome_bundles.json", payload, LISTING, when)
    snapshot.record(snapshot.SAMPLE, [entry])
    print(f"ERDA: {len(files)} files listed; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
