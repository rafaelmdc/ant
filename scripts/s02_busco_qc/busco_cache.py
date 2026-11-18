#!/usr/bin/env python3
"""Content-addressed cache for BUSCO runs (s02_busco_qc; design system §3).

key: SHA-256 over the proteome's SHA-256, the lineage directory name (name and release), the
BUSCO version and the mode. commit: move a finished BUSCO output into the cache by a rename,
dropping the raw hmmsearch tables (hmmer_output/), which nothing downstream reads.
"""

import hashlib
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from antpipe.checksums import sha256  # noqa: E402


def cache_key(proteome: Path, lineage_dir: str, busco_version: str, mode: str) -> str:
    text = "|".join([sha256(proteome), lineage_dir, busco_version, mode])
    return hashlib.sha256(text.encode()).hexdigest()


def commit(tmp_root: Path, final: Path) -> None:
    """Rename a finished BUSCO output tree into the cache; never overwrite an entry."""
    final = Path(final)
    if final.exists():
        raise FileExistsError(f"cache entry already exists: {final}")
    for hmmer in Path(tmp_root).glob("*/run_*/hmmer_output"):
        shutil.rmtree(hmmer)
    final.parent.mkdir(parents=True, exist_ok=True)
    os.rename(tmp_root, final)


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) == 5 and args[0] == "key":
        print(cache_key(Path(args[1]), args[2], args[3], args[4]))
        return 0
    if len(args) == 3 and args[0] == "commit":
        commit(Path(args[1]), Path(args[2]))
        return 0
    print("usage: busco_cache.py key <faa> <lineage_dir> <version> <mode>\n"
          "       busco_cache.py commit <tmp_dir> <final_dir>", file=sys.stderr)  # fmt: skip
    return 2


if __name__ == "__main__":
    sys.exit(main())
