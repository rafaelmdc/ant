"""SHA-256 manifests compatible with `sha256sum -c`.

CLI: python -m antpipe.checksums write <manifest> <paths...>
     python -m antpipe.checksums verify <manifest>
Paths in the manifest are relative to the current directory (the repository root).
"""

import argparse
import hashlib
import sys
from pathlib import Path

CHUNK = 1 << 20


def hash_file(path: Path, *algorithms: str) -> dict[str, str]:
    """Hex digests of one file for each algorithm (default sha256), in a single read."""
    digests = {name: hashlib.new(name) for name in algorithms or ("sha256",)}
    with Path(path).open("rb") as handle:
        while block := handle.read(CHUNK):
            for digest in digests.values():
                digest.update(block)
    return {name: digest.hexdigest() for name, digest in digests.items()}


def sha256(path: Path) -> str:
    return hash_file(path, "sha256")["sha256"]


def expand(paths: list[Path]) -> list[Path]:
    """Expand directories recursively to the files they contain."""
    files = []
    for path in map(Path, paths):
        files.extend(sorted(p for p in path.rglob("*") if p.is_file()) if path.is_dir() else [path])
    return files


def write_manifest(paths: list[Path], manifest: Path, root: Path) -> None:
    root = Path(root).resolve()
    rows = sorted((str(p.resolve().relative_to(root)), sha256(p)) for p in expand(paths))
    Path(manifest).write_text("".join(f"{digest}  {rel}\n" for rel, digest in rows))


def verify_manifest(manifest: Path, root: Path) -> list[str]:
    """Return the relative paths that are missing or whose checksum changed."""
    bad = []
    for line in Path(manifest).read_text().splitlines():
        if not line.strip():
            continue
        digest, rel = line.split("  ", 1)
        target = Path(root) / rel
        if not target.is_file() or sha256(target) != digest:
            bad.append(rel)
    return bad


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="antpipe.checksums")
    sub = parser.add_subparsers(dest="command", required=True)
    write_cmd = sub.add_parser("write")
    write_cmd.add_argument("manifest")
    write_cmd.add_argument("paths", nargs="+")
    verify_cmd = sub.add_parser("verify")
    verify_cmd.add_argument("manifest")
    args = parser.parse_args(argv)
    root = Path.cwd()
    if args.command == "write":
        write_manifest([Path(p) for p in args.paths], Path(args.manifest), root)
        return 0
    bad = verify_manifest(Path(args.manifest), root)
    for rel in bad:
        print(rel)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
