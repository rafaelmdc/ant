#!/usr/bin/env python3
"""Roots of a family's nucleotide gene tree: Step 5's rule (PDR, Step 8 rules).

    gene_roots.py scheme REPORT ALIGNMENT OUT
    gene_roots.py constraint TREE MANIFEST RULE OUT      (exit 3: no constrained tree is needed)
    gene_roots.py roots FAMILY TREE MANIFEST OUT_DIR HYPOTHESIS [AU_TSV CONSTRAINED_TREE]

`scheme` writes the partitioned models Step 6 chose, for the constrained tree and the AU test.
`constraint` writes the tree constraint when the outgroup copies are not one side of a split.
`roots` writes rooted_<root>.nwk and roots.tsv (family root tree reason p_au). Standard library
only.
"""

import csv
import importlib.util
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, midpoint_side, parse_newick, reroot, write_newick  # noqa: E402


def _load(name: str):
    """A Step 5 module, by path."""
    spec = importlib.util.spec_from_file_location(
        f"s05_{name}", HERE.parent / f"s05_gene_trees/{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


au, rooting = _load("au"), _load("rooting")
FIELDS = ["family", "root", "tree", "reason", "p_au"]


def scheme(report: str, positions: int) -> str:
    """NEXUS sets block: Step 6's best model per codon position, over `positions` sites."""
    found = re.search(r"^Best-fit model according to BIC: (\S+)$", report, re.M)
    if not found:
        raise ValueError("no partitioned best-fit model in the IQ-TREE report")
    sets = "".join(f"  charset pos{i} = {i}-{positions}\\3;\n" for i in (1, 2, 3))
    models = ", ".join(found[1].split(","))
    return f"#nexus\nbegin sets;\n{sets}  charpartition step6 = {models};\nend;\n"


def roots(ml: str, outgroup: set[str], constrained: str | None) -> dict[str, str]:
    """Root name -> rooted tree, IQ-TREE's labels kept."""
    tree = parse_newick(ml)
    everything = frozenset(leaf_names(tree))
    decision = rooting.root_decision(ml, outgroup)
    out = {}
    for name in decision["roots"]:
        side = frozenset(outgroup) if name == "outgroup" else midpoint_side(tree)
        out[name] = write_newick(reroot(tree, side))
    if constrained and outgroup and not decision["outgroup_is_one_side"]:
        side = frozenset(outgroup)
        other = parse_newick(constrained)
        if frozenset(leaf_names(other)) != everything:
            raise ValueError("the constrained tree does not hold the gene tree's copies")
        out["outgroup_constrained"] = write_newick(reroot(other, side))
    return out


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _manifest(path: Path) -> dict[str, dict]:
    return au.annotations(_tsv(path))


def _outgroup(names: list[str], manifest: dict[str, dict]) -> set[str]:
    return rooting.outgroup_tips(names, {k: r["role"] for k, r in manifest.items()})


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "scheme":
        report, aln, out = map(Path, args)
        sequences = "".join(
            line if not line.startswith(">") else "\n" for line in aln.read_text().splitlines()
        ).split()
        lengths = {len(s) for s in sequences}
        if len(lengths) != 1:
            raise ValueError(f"{aln}: sequences of different lengths")
        out.write_text(scheme(report.read_text(), lengths.pop()))
        return 0
    if command == "constraint":
        tree, manifest, rule, out = args
        text = Path(tree).read_text()
        names = leaf_names(parse_newick(text))
        table = _manifest(Path(manifest))
        if rooting.root_decision(text, _outgroup(names, table))["outgroup_is_one_side"]:
            return 3
        Path(out).write_text(au.constraint(names, au.clade_for(rule, names, table)) + "\n")
        return 0
    if command == "roots":
        family, tree, manifest, out, hypothesis, *tested = args
        text = Path(tree).read_text()
        names = leaf_names(parse_newick(text))
        outgroup = _outgroup(names, _manifest(Path(manifest)))
        decision = rooting.root_decision(text, outgroup)
        constrained, p_au, reason = None, "", decision["reason"]
        if tested:
            rows = _tsv(Path(tested[0]))
            [row] = [r for r in rows if r["hypothesis"] == hypothesis]
            p_au = row["p_au"]
            if rooting.use_constrained(decision, rows, hypothesis):
                constrained = Path(tested[1]).read_text()
                reason += f"; the {hypothesis} tree, not rejected by AU, is rooted on them"
            else:
                reason += f"; the {hypothesis} tree is rejected by AU and not used"
        table = []
        for root, rooted in roots(text, outgroup, constrained).items():
            (Path(out) / f"rooted_{root}.nwk").write_text(rooted.rstrip() + "\n")
            source = "constrained" if root == "outgroup_constrained" else "ml"
            table.append({"family": family, "root": root, "tree": source, "reason": reason,
                          "p_au": p_au})  # fmt: skip
        with (Path(out) / "roots.tsv").open("w") as handle:
            handle.write("\t".join(FIELDS) + "\n")
            handle.writelines("\t".join(r[f] for f in FIELDS) + "\n" for r in table)
        return 0
    raise SystemExit(f"unknown command {command}")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
