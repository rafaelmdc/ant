#!/usr/bin/env python3
"""A small simulated family for checking a GeneRax build: generax_toy.py OUT_DIR

Eight species, (((A,B),(C,D)),((E,F),(G,H))), and one duplication before they split, so every
species has copies 1 and 2 (900 sites, seeded random substitutions). Writes:

  species.nwk                       the rooted species tree, branches labelled N1..N7
  full.fna, full.map                all 16 copies
  missing.fna, missing.map          without C's two copies and D's copy 2
  full.nwk, missing.nwk             starting gene trees (unrooted)
  rooted_dup.nwk, rooted_tip.nwk    full.nwk rooted on the duplication, and on the branch to A1
  jc_first.txt, gtr_first.txt       partition files of the 900 sites, JC and GTR+G, in either order
  <name>.families                   GeneRax families files: full, missing, jc (one JC model),
                                    jc_first, gtr_first, rooted_dup, rooted_tip

Standard library only.
"""

import random
import sys
from pathlib import Path

SPECIES = "ABCDEFGH"
GONE = {"C1", "C2", "D2"}


def simulate(seed: int = 3) -> dict[str, str]:
    rng = random.Random(seed)

    def evolve(seq: str, rate: float) -> str:
        return "".join(rng.choice("ACGT") if rng.random() < rate else c for c in seq)

    def down(seq: str, names: str, copy: int) -> dict[str, str]:
        if len(names) == 1:
            return {f"{names}{copy}": evolve(seq, 0.05)}
        half, seq = len(names) // 2, evolve(seq, 0.06)
        return down(seq, names[:half], copy) | down(seq, names[half:], copy)

    root = "".join(rng.choice("ACGT") for _ in range(900))
    return {name: seq for copy in (1, 2) for name, seq in
            down(evolve(root, 0.1), SPECIES, copy).items()}  # fmt: skip


def subtree(names: str, copy: int, gone: set[str] = frozenset()) -> str:
    if len(names) == 1:
        return "" if f"{names}{copy}" in gone else f"{names}{copy}:0.05"
    half = len(names) // 2
    kids = [k for k in (subtree(names[:half], copy, gone), subtree(names[half:], copy, gone)) if k]
    return "".join(kids) if len(kids) < 2 else f"({','.join(kids)}):0.06"


def species_tree() -> str:
    count = iter(range(1, 8))

    def walk(names: str) -> str:
        if len(names) == 1:
            return names
        half = len(names) // 2
        inner = f"({walk(names[:half])},{walk(names[half:])})"
        return f"{inner}N{next(count)}"

    return walk(SPECIES) + ";"


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    sequences = simulate()
    (out / "species.nwk").write_text(species_tree() + "\n")
    for name, gone in (("full", set()), ("missing", GONE)):
        kept = {k: v for k, v in sequences.items() if k not in gone}
        (out / f"{name}.fna").write_text("".join(f">{k}\n{v}\n" for k, v in kept.items()))
        (out / f"{name}.map").write_text("".join(f"{k} {k[0]}\n" for k in kept))
        left, right = subtree("ABCD", 2, gone), subtree("EFGH", 2, gone)
        (out / f"{name}.nwk").write_text(f"({subtree(SPECIES, 1, gone)},{left},{right});\n")
    one, two = subtree(SPECIES, 1), subtree(SPECIES, 2)
    (out / "rooted_dup.nwk").write_text(f"({one},{two});\n")
    rest = f"(B1:0.05,({subtree('CD', 1)},({subtree('EFGH', 1)},{two}):0.06):0.06):0.03"
    (out / "rooted_tip.nwk").write_text(f"(A1:0.02,{rest});\n")
    (out / "jc_first.txt").write_text("JC, p1 = 1-300\nGTR+G, p2 = 301-900\n")
    (out / "gtr_first.txt").write_text("GTR+G, p1 = 1-600\nJC, p2 = 601-900\n")
    for family, tree, data, model in (
        ("full", "full", "full", "GTR+G"), ("missing", "missing", "missing", "GTR+G"),
        ("jc", "full", "full", "JC"),
        ("jc_first", "full", "full", str(out / "jc_first.txt")),
        ("gtr_first", "full", "full", str(out / "gtr_first.txt")),
        ("rooted_dup", "rooted_dup", "full", "GTR+G"),
        ("rooted_tip", "rooted_tip", "full", "GTR+G"),
    ):  # fmt: skip
        (out / f"{family}.families").write_text(
            f"[FAMILIES]\n- f\nstarting_gene_tree = {out}/{tree}.nwk\n"
            f"alignment = {out}/{data}.fna\nmapping = {out}/{data}.map\nsubst_model = {model}\n"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
