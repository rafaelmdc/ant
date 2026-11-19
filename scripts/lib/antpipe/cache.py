"""Content-addressed cache helpers for long step jobs (design system §3).

`key(*parts)` is a SHA-256 over the parts in order. A part is a file (its SHA-256), a directory
(the sorted relative paths and SHA-256 of its files) or a string marked `str:` (its UTF-8 bytes).
Each part is typed and length-prefixed, so different splits of the same bytes give different keys.
An unmarked string that is not an existing path is an error, so a mistyped path can never quietly
become part of a key. `commit(tmp, final)` publishes a finished job by one rename.

CLI: `python -m antpipe.cache key PART...` and `python -m antpipe.cache commit TMP FINAL`.
"""

import argparse
import hashlib
import os
import sys
from pathlib import Path

from antpipe.checksums import sha256

STR = "str:"


def _part(part: str | Path) -> bytes:
    if isinstance(part, str) and part.startswith(STR):
        return b"s" + part[len(STR) :].encode()
    path = Path(part)
    if path.is_file():
        return b"f" + sha256(path).encode()
    if path.is_dir():
        files = sorted(p for p in path.rglob("*") if p.is_file())
        listing = "".join(f"{p.relative_to(path).as_posix()}\0{sha256(p)}\n" for p in files)
        return b"d" + listing.encode()
    raise ValueError(f"cache key part is neither an existing path nor marked {STR!r}: {part}")


def key(*parts: str | Path) -> str:
    digest = hashlib.sha256()
    for part in parts:
        data = _part(part)
        digest.update(len(data).to_bytes(8, "big") + data)
    return digest.hexdigest()


def commit(tmp: Path, final: Path) -> None:
    """Rename a finished job's directory into place; never overwrite an existing entry."""
    if Path(final).exists():
        raise FileExistsError(f"cache entry exists: {final}")
    os.rename(tmp, final)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="antpipe.cache")
    sub = parser.add_subparsers(dest="command", required=True)
    key_cmd = sub.add_parser("key")
    key_cmd.add_argument("parts", nargs="+")
    commit_cmd = sub.add_parser("commit")
    commit_cmd.add_argument("tmp", type=Path)
    commit_cmd.add_argument("final", type=Path)
    args = parser.parse_args(argv)
    if args.command == "key":
        print(key(*args.parts))
    else:
        commit(args.tmp, args.final)
    return 0


if __name__ == "__main__":
    sys.exit(main())
