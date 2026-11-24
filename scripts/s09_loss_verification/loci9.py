#!/usr/bin/env python3
"""Regions of a genome with tblastn hits, and the gene loci miniprot models in them.

    loci9.py regions TBLASTN_TSV GENOME GAP FLANK REGIONS_TSV REGIONS_FASTA

A region joins hits on one scaffold closer than GAP, with FLANK bases on each side; regions that
then overlap are one. Its name (R00001, ...) is safe in every tool. Models are read from miniprot's
--gff output and put in the genome's own coordinates. A locus is the best-scoring of the models
whose coding sequences overlap on one strand. Standard library only.
"""

import importlib.util
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent


class Hit(NamedTuple):
    query: str
    scaffold: str
    start: int
    end: int


class Region(NamedTuple):
    name: str
    scaffold: str
    start: int
    end: int


class Model(NamedTuple):
    query: str
    scaffold: str
    start: int
    end: int
    strand: str
    cds: tuple[tuple[int, int], ...]
    score: int
    qstart: int
    qend: int
    qlen: int
    frameshifts: int
    stops: int
    protein: str


@dataclass(frozen=True)
class Locus:
    model: Model
    queries: tuple[str, ...]


def parse_tblastn(text: str) -> list[Hit]:
    out = []
    for line in text.splitlines():
        if not line.strip():
            continue
        query, scaffold, _, _, start, end, *_ = line.split("\t")
        a, b = sorted((int(start), int(end)))
        out.append(Hit(query, scaffold, a, b))
    return out


def regions(hits: list[Hit], lengths: dict[str, int], gap: int, flank: int) -> list[Region]:
    by_scaffold = defaultdict(list)
    for h in hits:
        by_scaffold[h.scaffold].append((h.start, h.end))
    spans = []
    for scaffold in sorted(by_scaffold):
        joined: list[list[int]] = []
        for start, end in sorted(by_scaffold[scaffold]):
            if joined and start - joined[-1][1] <= gap:
                joined[-1][1] = max(joined[-1][1], end)
            else:
                joined.append([start, end])
        padded: list[list[int]] = []
        for start, end in joined:
            start, end = max(1, start - flank), min(lengths[scaffold], end + flank)
            if padded and start <= padded[-1][1]:
                padded[-1][1] = max(padded[-1][1], end)
            else:
                padded.append([start, end])
        spans += [(scaffold, *p) for p in padded]
    return [Region(f"R{i:05d}", *s) for i, s in enumerate(spans, 1)]


def read_regions(path: Path) -> list[Region]:
    rows = [line.split("\t") for line in Path(path).read_text().splitlines()[1:]]
    return [Region(n, s, int(a), int(b)) for n, s, a, b in rows]


def parse_miniprot(gff: str, found: list[Region]) -> list[Model]:
    where = {r.name: r for r in found}
    out: list[Model] = []
    paf, protein, cds = None, "", []

    def flush() -> None:
        if paf is None or not cds:
            return
        r = where[paf[6]]
        shifted = tuple(sorted((r.start + a - 1, r.start + b - 1) for a, b in cds))
        tags = dict(t.split(":", 2)[::2] for t in paf[13:])
        out.append(Model(paf[1], r.scaffold, shifted[0][0], shifted[-1][1], paf[5], shifted,
                         int(tags["AS"]), int(paf[3]) + 1, int(paf[4]), int(paf[2]),
                         int(tags["fs"]), int(tags["st"]), protein))  # fmt: skip

    for line in gff.splitlines():
        if line.startswith("##PAF"):
            flush()
            paf, protein, cds = line.split("\t"), "", []
            if paf[5] == "*":  # an unmapped query
                paf = None
        elif line.startswith("##STA"):
            protein = line.split("\t")[1].rstrip("*")
        elif not line.startswith("#"):
            fields = line.split("\t")
            if len(fields) > 4 and fields[2] == "CDS":
                cds.append((int(fields[3]), int(fields[4])))
    flush()
    return out


def _bases(cds: tuple[tuple[int, int], ...]) -> int:
    return sum(b - a + 1 for a, b in cds)


def overlap(a: tuple[tuple[int, int], ...], b: tuple[tuple[int, int], ...]) -> int:
    return sum(max(0, min(x1, y1) - max(x0, y0) + 1) for x0, x1 in a for y0, y1 in b)


def set_aside(models: list[Model], min_coverage: float) -> tuple[list[Model], list[tuple]]:
    """The models, and those over several genes: (model, separate whole models inside it).

    A model is set aside when two or more other models with separate spans lie within its span, on
    its strand, and each covers `min_coverage` of its own query. Each gene is then its own locus.
    """
    places = defaultdict(list)
    for m in models:
        places[(m.scaffold, m.strand)].append(m)
    whole = {k: sorted((m for m in v if (m.qend - m.qstart + 1) / m.qlen >= min_coverage),
                       key=lambda m: m.end) for k, v in places.items()}  # fmt: skip
    kept, aside = [], []
    for m in models:
        inside, last = 0, None
        for other in whole[(m.scaffold, m.strand)]:
            if other is m or other.start < m.start or other.end > m.end:
                continue
            if last is None or other.start > last:  # the earliest ends first: the most that fit
                inside, last = inside + 1, other.end
        if inside > 1:
            aside.append((m, inside))
        else:
            kept.append(m)
    return kept, aside


def merge(models: list[Model], min_overlap: float) -> list[Locus]:
    """Best model first; a later one sharing enough coding sequence on the strand joins it."""
    chosen: list[tuple[Model, set[str]]] = []
    by_place = defaultdict(list)
    for m in sorted(models, key=lambda m: (-m.score, m.scaffold, m.start, m.query)):
        for best, queries in by_place[(m.scaffold, m.strand)]:
            shared = overlap(m.cds, best.cds)
            if shared and shared >= min_overlap * min(_bases(m.cds), _bases(best.cds)):
                queries.add(m.query)
                break
        else:
            entry = (m, {m.query})
            chosen.append(entry)
            by_place[(m.scaffold, m.strand)].append(entry)
    loci = [Locus(m, tuple(sorted(q))) for m, q in chosen]
    return sorted(loci, key=lambda x: (x.model.scaffold, x.model.start, x.model.strand))


def without_queries(models: list[Model], dataset_id: str) -> list[Model]:
    """Models whose query is not from the dataset (the sensitivity control)."""
    return [m for m in models if m.query.split("__")[0] != dataset_id]


def _genomes():
    spec = importlib.util.spec_from_file_location("s09_genomes", HERE / "genomes.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["s09_genomes"] = module  # its dataclass looks its module up
    spec.loader.exec_module(module)
    return module


def main(argv: list[str]) -> int:
    command, hits, genome, gap, flank, table, fasta = argv
    if command != "regions":
        raise SystemExit(f"unknown command {command}")
    genomes = _genomes()
    found = regions(parse_tblastn(Path(hits).read_text()), genomes.lengths(Path(genome)),
                    int(gap), int(flank))  # fmt: skip
    Path(table).write_text("name\tscaffold\tstart\tend\n" + "".join(
        "\t".join(map(str, r)) + "\n" for r in found))  # fmt: skip
    wanted = defaultdict(list)
    for r in found:
        wanted[r.scaffold].append(r)
    with Path(fasta).open("w") as out:
        for name, seq in genomes.sequences(Path(genome)):
            for r in wanted.get(name, []):
                out.write(
                    f">{r.name}\n{re.sub('[^ACGTN]', 'N', seq[r.start - 1 : r.end].upper())}\n"
                )
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
