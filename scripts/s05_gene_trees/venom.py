#!/usr/bin/env python3
"""The gene-set copies that model the venom references, for marking them in Fig. 2.

    venom.py --family ag5 --anchors data/references/anchors/ag5.faa --blast HITS.tsv \\
        --manifest data/inventory/download_manifest.tsv --out venom_models.tsv

HITS.tsv is blastp of the family's venom references (the in-anchors of Step 3) against its gene
set, `-outfmt "6 qseqid sseqid pident length evalue bitscore"`. A reference's model is, in each
annotation (GAGA or RefSeq) of the reference's own species, the member with the highest bitscore.
For Sol i 3 and Sol i 1 these are the S. invicta models Step 3 checks (scripts/s03_homologs/
checks.py). Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from au import annotation_of, annotations  # noqa: E402

REFERENCES = {"P35778": "Sol i 3", "Q05110": "Ves v 5", "Q68KK0": "Sol i 1", "P49369": "Ves v 1"}
FIELDS = ["family", "reference", "accession", "species", "tip", "pident", "bitscore"]


def parse_blast(text: str) -> list[dict]:
    rows = []
    for line in text.splitlines():
        if line.strip():
            query, subject, pident, _length, _evalue, bitscore = line.split("\t")
            rows.append({"query": query, "subject": subject, "pident": float(pident),
                         "bitscore": float(bitscore)})  # fmt: skip
    return rows


def in_anchors(fasta: str) -> dict[str, str]:
    """Venom reference accession -> species, from the anchor FASTA headers (role=in)."""
    anchors = {}
    for line in fasta.splitlines():
        if line.startswith(">") and "role=in" in line:
            fields = dict(f.split("=", 1) for f in line[1:].split()[1:])
            anchors[line[1:].split()[0]] = fields["species"].replace("_", " ")
    return anchors


def models(hits: list[dict], anchors: dict[str, str], datasets: dict[str, dict]) -> list[dict]:
    best: dict[tuple[str, str], dict] = {}
    for h in hits:
        species = anchors.get(h["query"])
        annotation = annotation_of(h["subject"])
        if species is None or datasets.get(annotation, {}).get("species") != species:
            continue
        key = (h["query"], annotation)
        if key not in best or h["bitscore"] > best[key]["bitscore"]:
            best[key] = h
    rows = []
    for (accession, _), h in sorted(best.items()):
        rows.append({"reference": REFERENCES.get(accession, accession), "accession": accession,
                     "species": anchors[accession], "tip": h["subject"], "pident": h["pident"],
                     "bitscore": h["bitscore"]})  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", required=True)
    for flag in ("--anchors", "--blast", "--manifest", "--out"):
        parser.add_argument(flag, type=Path, required=True)
    args = parser.parse_args(argv)
    with args.manifest.open(newline="") as handle:
        datasets = annotations(list(csv.DictReader(handle, delimiter="\t")))
    rows = models(parse_blast(args.blast.read_text()), in_anchors(args.anchors.read_text()),
                  datasets)  # fmt: skip
    lines = ["\t".join(FIELDS)] + [
        "\t".join(str({"family": args.family, **r}[f]) for f in FIELDS) for r in rows
    ]
    args.out.write_text("\n".join(lines) + "\n")
    for r in rows:
        print(f"{args.family}: {r['reference']} -> {r['tip']} ({r['pident']}% identity)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
