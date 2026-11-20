"""What every s03_homologs stage reads: parameters, families, anchors and datasets.

Standard library only.
"""

import csv
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s01_download"))
from consistency import dataset_files  # noqa: E402
from download import Dataset, dataset_dir, load_manifest  # noqa: E402

ROLES = ("ant", "outgroup", "refseq_comparison")
ANALYSED = ("ant", "outgroup")  # refseq_comparison annotations only measure annotation error
ANCHOR = "ANCHOR__"


@dataclass
class Context:
    root: Path
    params: dict  # [s03_homologs]
    families: dict[str, dict]  # config/families.tsv rows by family
    datasets: list[Dataset]  # genome datasets with a proteome, in manifest order
    species: dict[tuple[str, str], str]  # (dataset_id, role) -> species


def load(root: Path) -> Context:
    root = Path(root).resolve()
    params = tomllib.loads((root / "config/params.toml").read_text())
    with (root / "config/families.tsv").open(newline="") as handle:
        families = {r["family"]: r for r in csv.DictReader(handle, delimiter="\t")}
    manifest = root / "data/inventory/download_manifest.tsv"
    with manifest.open(newline="") as handle:
        species = {
            (r["dataset_id"], r["role"]): r["species"]
            for r in csv.DictReader(handle, delimiter="\t")
        }
    datasets = [d for d in load_manifest(manifest) if d.role in ROLES]
    return Context(
        root,
        params["s03_homologs"],
        families,
        datasets,
        species,
    )


# Exploratory-tree methods: support measure, threshold parameter, files the tree job leaves.
TREE_METHODS = {
    "iqtree": ("UFBoot (IQ-TREE)", "min_ufboot",
               ("exploratory.treefile", "exploratory.log", "exploratory.iqtree", "tree_input.aln")),
    "fasttree": ("SH-like (FastTree)", "min_sh_support",
                 ("exploratory.treefile", "exploratory.log", "tree_input.aln",
                  "tree_input.trimmed.aln")),
}  # fmt: skip


def tree_method(ctx: Context, family: str) -> tuple[str, float, tuple[str, ...]]:
    """(support measure, minimum support, tree files) of the family's exploratory tree."""
    method = ctx.params["exploratory_method"].get(family)
    if method not in TREE_METHODS:
        raise ValueError(f"[s03_homologs] exploratory_method for {family}: {method!r} is not one "
                         f"of {', '.join(TREE_METHODS)}")  # fmt: skip
    measure, threshold, names = TREE_METHODS[method]
    return measure, float(ctx.params[threshold]), names


def files(ctx: Context, d: Dataset) -> dict[str, Path]:
    return dataset_files(dataset_dir(ctx.root / "data/raw", d), d.source)


def name(d: Dataset) -> str:
    """The dataset's file stem in interim: <source>_<key>."""
    return f"{d.source}_{d.key}"


def anchors(ctx: Context, family: str) -> list[tuple[str, str, str]]:
    """[(role, accession, sequence)] from data/references/anchors/<family>.faa, in file order."""
    path = ctx.root / "data/references/anchors" / f"{family}.faa"
    found, header, lines = [], None, []
    for line in path.read_text().splitlines() + [">"]:
        if line.startswith(">"):
            if header:
                fields = dict(f.split("=", 1) for f in header.split()[1:] if "=" in f)
                found.append((fields["role"], header.split()[0], "".join(lines)))
            header, lines = line[1:], []
        else:
            lines.append(line.strip())
    return found


def clans_path(ctx: Context) -> Path:
    release = ctx.params["pfam_release"]
    return ctx.root / f"data/raw/pfam/Pfam-A.{release}/Pfam-A.clans.tsv.gz"


def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict]:
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))
