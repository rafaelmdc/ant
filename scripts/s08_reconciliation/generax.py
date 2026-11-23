"""GeneRax 2.1.3: its input files, its per-species event table and its failures.

GeneRax discards a family it cannot read and goes on, so check_log stops the step. It uses only
the first model of a partition file, so model_name refuses one. Standard library only.
"""

import importlib.util
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
from tree import leaf_names, parse_newick, write_newick  # noqa: E402

_spec = importlib.util.spec_from_file_location("s08_branches", HERE / "branches.py")
branches = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(branches)

HEADER = ["species_label", "speciations", "duplications", "losses", "transfers", "presence",
          "origination"]  # fmt: skip


def model_name(model: str) -> str:
    if re.search(r"[,/=]", model) or Path(model).exists():
        raise ValueError(f"{model!r}: one model only; GeneRax does not honour partitions")
    return model


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    for block in path.read_text().split(">")[1:]:
        name, *lines = block.splitlines()
        records.append((name.split()[0], "".join(lines)))
    return records


def prepare(family: str, tree: Path, alignment: Path, b, species_tree: str, model: str,
            out: Path) -> dict[str, str]:  # fmt: skip
    """Write GeneRax's input under `out`, in safe names; returns copy -> safe name."""
    root = parse_newick(tree.read_text())
    safe = branches.safe_copies(leaf_names(root), b)
    records = read_fasta(alignment)
    if sorted(n for n, _ in records) != sorted(safe):
        raise ValueError(f"{family}: the alignment and the gene tree do not hold the same copies")
    stack = [root]
    while stack:
        n = stack.pop()
        if n.children:
            n.label = ""
        else:
            n.name = safe[n.name]
        stack.extend(n.children)
    out.mkdir(parents=True, exist_ok=True)
    (out / "gene.nwk").write_text(write_newick(root) + "\n")
    (out / "aln.fna").write_text("".join(f">{safe[n]}\n{s}\n" for n, s in records))
    pairs = sorted(safe.values())
    (out / "mapping.txt").write_text("".join(f"{s} {s.split('_')[1]}\n" for s in pairs))
    (out / "species.nwk").write_text(b.newick(species_tree) + "\n")
    (out / "families.txt").write_text(
        f"[FAMILIES]\n- {family}\nstarting_gene_tree = {out}/gene.nwk\n"
        f"alignment = {out}/aln.fna\nmapping = {out}/mapping.txt\n"
        f"subst_model = {model_name(model)}\n"
    )
    return safe


def parse(text: str) -> dict[str, dict]:
    """Species-tree label -> duplications, losses and copies (GeneRax's speciations column)."""
    lines = [[v.strip() for v in line.split(",")] for line in text.splitlines() if line.strip()]
    if lines[0] != HEADER:
        raise ValueError(f"unexpected columns in GeneRax's event table: {lines[0]}")
    out = {}
    for row in lines[1:]:
        label, *values = row
        copies, dups, losses, transfers, _, _ = (int(float(v)) for v in values)
        if transfers:
            raise ValueError(f"{label}: a transfer under a model without transfers")
        out[label] = {"duplications": dups, "losses": losses, "copies": copies}
    return out


def check_log(log: str, family: str) -> None:
    discarded = re.search(r"Found [1-9]\d* invalid families", log)
    if discarded or "Error in family" in log or "End of GeneRax execution" not in log:
        raise ValueError(f"{family}: GeneRax discarded the family or did not finish")
