#!/usr/bin/env python3
"""Safe taxon names for the tree programs, and their restoration (PDR, Steps 4-5 rules).

    names.py rename IN.faa OUT.faa NAMES.tsv
    names.py restore-fasta IN.aln OUT.aln NAMES.tsv
    names.py restore-newick IN.treefile OUT.treefile NAMES.tsv

The gene-set names (dataset__source__protein) hold '-' and '.', which NEXUS treats as
punctuation. Tools therefore see t0001, t0002, ... in input order; NAMES.tsv (safe, name) maps
them back. Standard library only.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "s03_homologs"))
from search import read_fasta  # noqa: E402

SAFE = re.compile(r"\bt\d{4}\b")


def safe_names(names: list[str]) -> dict[str, str]:
    return {name: f"t{i:04d}" for i, name in enumerate(names, 1)}


def read_names(table: Path) -> dict[str, str]:
    """safe -> original name."""
    lines = table.read_text().splitlines()[1:]
    return dict(line.split("\t") for line in lines if line)


def _write_fasta(records: list[tuple[str, str]], out: Path) -> None:
    out.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def rename_fasta(src: Path, out: Path, table: Path) -> None:
    records = read_fasta(src)
    mapping = safe_names([name for name, _ in records])
    _write_fasta([(mapping[name], seq) for name, seq in records], out)
    table.write_text(
        "safe\tname\n" + "".join(f"{safe}\t{name}\n" for name, safe in mapping.items())
    )


def restore_fasta(src: Path, out: Path, table: Path) -> None:
    back = read_names(table)
    _write_fasta([(back[name], seq) for name, seq in read_fasta(src)], out)


def restore_newick(text: str, table: Path) -> str:
    back = read_names(table)
    return SAFE.sub(lambda m: back.get(m.group(0), m.group(0)), text)


def main(argv: list[str]) -> int:
    command, src, out, table = argv
    if command == "rename":
        rename_fasta(Path(src), Path(out), Path(table))
    elif command == "restore-fasta":
        restore_fasta(Path(src), Path(out), Path(table))
    elif command == "restore-newick":
        Path(out).write_text(restore_newick(Path(src).read_text(), Path(table)))
    else:
        raise SystemExit(f"unknown command {command}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
