#!/usr/bin/env python3
"""Tip table for Fig. 2: each tip of a gene tree with its species, subfamily and venom mark.

    figure_tips.py --tree TREEFILE --manifest data/inventory/download_manifest.tsv \\
        --venom venom_models.tsv --out tips.tsv

Each tip's species, subfamily and role are those of its own annotation (au.annotations); source is
GAGA or RefSeq; venom names the venom reference the tip models (venom.py), if any. Standard
library only.
"""

import argparse
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from au import annotation_of, annotations  # noqa: E402
from tree import leaf_names, parse_newick  # noqa: E402

FIELDS = ["tip", "species", "subfamily", "role", "source", "protein", "venom"]


def tips(names: list[str], datasets: dict[str, dict], venom_models: list[dict]) -> list[dict]:
    marks = {m["tip"]: m["reference"] for m in venom_models}
    rows = []
    for name in names:
        row = datasets[annotation_of(name)]
        rows.append({"tip": name, "species": row["species"], "subfamily": row["subfamily"],
                     "role": "outgroup" if row["role"] == "outgroup" else "ant",
                     "source": "GAGA" if row["source"].startswith("GAGA") else "RefSeq",
                     "protein": name.split("__")[2], "venom": marks.get(name, "")})  # fmt: skip
    return rows


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("--tree", "--manifest", "--venom", "--out"):
        parser.add_argument(flag, type=Path, required=True)
    args = parser.parse_args(argv)
    names = leaf_names(parse_newick(args.tree.read_text()))
    rows = tips(names, annotations(_tsv(args.manifest)), _tsv(args.venom))
    lines = ["\t".join(FIELDS)] + ["\t".join(r[f] for f in FIELDS) for r in rows]
    args.out.write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
