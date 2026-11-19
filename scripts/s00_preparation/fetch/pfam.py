#!/usr/bin/env python3
"""Snapshot the md5_checksums list of the Pfam release in config/params.toml (network).

Writes data/sources/sample/pfam_md5_checksums.txt and its sources.json entry. Run with
`make fetch-pfam`; build_sample_manifest.py takes the URLs and MD5s of the two files Step 3
needs (profile models and clan table) from it.
"""

import sys
import tomllib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sample  # noqa: E402
import snapshot  # noqa: E402


def main() -> int:
    params = tomllib.loads((snapshot.ROOT / "config/params.toml").read_text())
    release = params["s03_homologs"]["pfam_release"]
    url = f"{sample.PFAM_RELEASES}/Pfam{release}/md5_checksums"
    when = snapshot.retrieved(snapshot.SAMPLE)
    entry = snapshot.save(snapshot.SAMPLE, "pfam_md5_checksums.txt", snapshot.get(url), url, when)
    snapshot.record(snapshot.SAMPLE, [entry])
    print(f"Pfam {release} checksums saved; retrieved {when}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
