#!/usr/bin/env python3
"""A simulated genome for testing the locus search: generate_toy.py OUT_DIR

Writes query.faa (one 221-residue protein) and genome.fa, one scaffold per case: `intact` (two
exons), `fs` (one base deleted), `stop` (an in-frame stop), `edge` (starts inside the gene), `gap`
(500 N before the gene's end part), `tandem` (two copies 3 kb apart) and `none`. Seeded. Standard
library only.
"""

import random
import sys
from pathlib import Path

CODON = {"A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA",
         "G": "GGT", "H": "CAT", "I": "ATT", "L": "CTT", "K": "AAA", "M": "ATG", "F": "TTT",
         "P": "CCT", "S": "TCT", "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT"}  # fmt: skip


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(5)
    protein = "M" + "".join(rng.choice("ACDEFGHIKLNPQRSTVWY") for _ in range(220))

    def filler(n: int) -> str:
        return "".join(rng.choice("ACGT") for _ in range(n))

    def gene(kind: str = "") -> str:
        c = "".join(CODON[a] for a in protein)
        if kind == "fs":
            c = c[:300] + c[301:]
        elif kind == "stop":
            c = c[:300] + "TAA" + c[303:]
        return c[:240] + "GTAAGT" + filler(120) + "TTTTTTTTTTTCAG" + c[240:] + "TAA"

    genome = {
        "intact": filler(5000) + gene() + filler(5000),
        "fs": filler(5000) + gene("fs") + filler(5000),
        "stop": filler(5000) + gene("stop") + filler(5000),
        "edge": gene()[200:] + filler(5000),
        "gap": filler(4000) + "N" * 500 + gene()[300:] + filler(5000),
        "tandem": filler(5000) + gene() + filler(3000) + gene() + filler(5000),
        "none": filler(12000),
    }
    (out / "query.faa").write_text(f">toy__gaga__q1\n{protein}\n")
    (out / "genome.fa").write_text("".join(f">{k}\n{v}\n" for k, v in genome.items()))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
