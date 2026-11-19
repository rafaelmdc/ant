#!/usr/bin/env python3
"""Content-addressed cache for BUSCO runs (s02_busco_qc; design system §3).

key: SHA-256 over the proteome's SHA-256, the gene set's file checksums (its lines in
raw.sha256), the BUSCO environment (lock file and BUSCO version, which pin HMMER) and the BUSCO
arguments that affect the result. commit: move a finished BUSCO output into the cache by a rename,
dropping the raw hmmsearch tables (hmmer_output/), which nothing downstream reads.
"""

import hashlib
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lib"))
from antpipe.checksums import sha256  # noqa: E402


def cache_key(proteome: Path, lineage_digest: str, tool_digest: str, arguments: str) -> str:
    text = "|".join([sha256(proteome), lineage_digest, tool_digest, arguments])
    return hashlib.sha256(text.encode()).hexdigest()


def lineage_digest(raw_sha256: Path, lineage_rel: str) -> str:
    """SHA-256 over the raw.sha256 lines of every file in the gene-set directory."""
    prefix = lineage_rel.rstrip("/") + "/"
    lines = sorted(
        line for line in Path(raw_sha256).read_text().splitlines()
        if line.split("  ", 1)[-1].startswith(prefix)
    )  # fmt: skip
    if not lines:
        raise ValueError(f"no files of {lineage_rel} in {raw_sha256}")
    return hashlib.sha256("\n".join(lines).encode()).hexdigest()


def tool_digest(lock: Path, busco_version: str) -> str:
    """SHA-256 over the BUSCO environment's lock file (pins HMMER) and the BUSCO version."""
    return hashlib.sha256(Path(lock).read_bytes() + busco_version.encode()).hexdigest()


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
    if len(args) == 7 and args[0] == "key":
        faa, raw_sha256, lineage_rel, lock, version, arguments = args[1:]
        lineage = lineage_digest(Path(raw_sha256), lineage_rel)
        print(cache_key(Path(faa), lineage, tool_digest(Path(lock), version), arguments))
        return 0
    if len(args) == 3 and args[0] == "commit":
        commit(Path(args[1]), Path(args[2]))
        return 0
    print("usage: busco_cache.py key <faa> <raw.sha256> <lineage dir> <lock> <version> <args>\n"
          "       busco_cache.py commit <tmp_dir> <final_dir>", file=sys.stderr)  # fmt: skip
    return 2


if __name__ == "__main__":
    sys.exit(main())
