#!/usr/bin/env python3
"""Codon alignments for Step 6: the CDS of each gene-set protein, and the gappyout codon columns.

    codons.py prepare --faa F.faa --aln untrimmed.aln --names names.tsv --raw data/raw --out DIR \\
        [--extra-cds COPIES.fna]
    codons.py gappyout --codon DIR/codon_untrimmed.fna --protein untrimmed.aln \\
        --kept DIR/protein.aln --columns COLS.txt --out DIR
    codons.py check --protein gappyout.aln --codon DIR/codon_gappyout.fna

`prepare` finds each protein's CDS (GAGA: the full-set `*.cds.fasta.gz` of its bundle, never the
representative file; RefSeq: `*_cds_from_genomic.fna.gz`, by `protein_id`), removes the stop
codon, and writes DIR/cds.fna and DIR/protein.aln (safe names; copies whose CDS is not 3 x the
protein length are left out; X where the CDS encodes another residue, which PAL2NAL accepts) and
DIR/cds_match.tsv. PAL2NAL then back-translates protein.aln. `gappyout` gaps the codons that do
not encode Step 4's residue, keeps the codons of the columns trimAl's `-gappyout -colnumbering`
kept, and
writes DIR/codon_gappyout.fna, DIR/nt12_gappyout.fna (codon positions 1 and 2) and the partition
files DIR/pos123.nex and DIR/pos12.nex. `check` prints the number of codons PAL2NAL gapped, and
fails if a kept codon does not encode its residue. Standard library only.
"""

import argparse
import gzip
import re
import sys
from pathlib import Path

BASES = "TCAG"
CODE = dict(zip((a + b + c for a in BASES for b in BASES for c in BASES),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                strict=True))  # fmt: skip
STOPS = {c for c, aa in CODE.items() if aa == "*"}
MATCH_FIELDS = ["name", "safe", "status", "mismatched_codons", "kept"]


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """(header, sequence) records of a FASTA text."""
    records, name, seq = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = line[1:].strip(), []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def _fasta_text(records: list[tuple[str, str]]) -> str:
    return "".join(f">{n}\n{s}\n" for n, s in records)


def cds_path(raw: Path, dataset_id: str, source: str) -> Path:
    """The CDS file of a dataset: GAGA's full gene set, or RefSeq's cds_from_genomic."""
    if source == "gaga":
        path = raw / "gaga" / dataset_id / dataset_id / (
            f"{dataset_id}_final_annotation_repfilt_addreannot.cds.fasta.gz")  # fmt: skip
        if not path.exists():
            raise FileNotFoundError(path)
        return path
    found = sorted((raw / "refseq" / dataset_id).glob("*_cds_from_genomic.fna.gz"))
    if len(found) != 1:
        raise FileNotFoundError(f"{dataset_id}: {len(found)} cds_from_genomic files")
    return found[0]


def read_cds(path: Path, source: str, wanted: set[str] | None = None) -> dict[str, list[str]]:
    """Protein id -> its CDS records (GAGA: first header word; RefSeq: `[protein_id=...]`).

    Streamed, keeping only the `wanted` ids when given: a whole CDS file is too large to hold
    60 of on this machine."""
    out: dict[str, list[str]] = {}
    key, seq = None, []

    def flush() -> None:
        if key is not None:
            out.setdefault(key, []).append("".join(seq).upper())

    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                flush()
                if source == "gaga":
                    key = line[1:].split()[0]
                else:
                    found = re.search(r"\[protein_id=([^\]]+)\]", line)
                    key = found.group(1) if found else None
                if wanted is not None and key not in wanted:
                    key = None
                seq = []
            elif key is not None:
                seq.append(line.strip())
    flush()
    return out


def translate(cds: str) -> str:
    """Translation with the standard code; a gap codon is `-`, anything else unknown is `X`."""
    out = []
    for i in range(0, len(cds) - len(cds) % 3, 3):
        codon = cds[i : i + 3].upper()
        out.append("-" if codon == "---" else CODE.get(codon, "X"))
    return "".join(out)


def match(protein: str, records: list[str]) -> dict:
    """The record that encodes `protein`: exact, with mismatched codons, or none of its length."""
    protein = protein.rstrip("*")
    best = None
    for record in records:
        cds = record[:-3] if record[-3:].upper() in STOPS else record
        if len(cds) != 3 * len(protein):
            continue
        mismatched = sum(a != b for a, b in zip(translate(cds), protein, strict=True))
        if best is None or mismatched < best["mismatched"]:
            best = {"status": "exact" if mismatched == 0 else "mismatch", "cds": cds,
                    "mismatched": mismatched}  # fmt: skip
    return best or {"status": "frameshift", "cds": "", "mismatched": 0}


def x_mismatches(aligned: str, cds: str) -> str:
    """The aligned protein with X where its codon in `cds` encodes another residue.

    PAL2NAL stops at a residue its codon does not encode; it accepts X over any codon."""
    out, i = [], 0
    for aa in aligned:
        if aa == "-":
            out.append(aa)
            continue
        out.append("X" if translate(cds[3 * i : 3 * i + 3]) != aa.upper() else aa)
        i += 1
    return "".join(out)


def mask_mismatches(protein: list[tuple[str, str]],
                    codon: list[tuple[str, str]]) -> list[tuple[str, str]]:  # fmt: skip
    """The codon alignment with `---` where a codon does not encode the protein's residue.

    ValueError if a protein has no codon row (PAL2NAL reports errors with exit status 0)."""
    rows = dict(codon)
    out = []
    for name, prot in protein:
        nt = rows.get(name)
        if not nt or len(nt) != 3 * len(prot):
            raise ValueError(f"{name}: no codon alignment of {3 * len(prot)} nt from PAL2NAL")
        fixed = [nt[3 * i:3 * i + 3] if aa in "-Xx" or translate(nt[3 * i:3 * i + 3]) == aa.upper()
                 else "---" for i, aa in enumerate(prot)]  # fmt: skip
        out.append((name, "".join(fixed)))
    return out


def codon_columns(columns: list[int]) -> list[int]:
    """Nucleotide columns (0-based) of the given protein columns (0-based)."""
    return [3 * c + k for c in columns for k in range(3)]


def select_columns(records: list[tuple[str, str]], columns: list[int]) -> list[tuple[str, str]]:
    return [(n, "".join(s[c] for c in columns)) for n, s in records]


def positions(records: list[tuple[str, str]], keep: tuple[int, ...]) -> list[tuple[str, str]]:
    """Only the codon positions in `keep` (1-based)."""
    return [(n, "".join(s[i] for i in range(len(s)) if i % 3 + 1 in keep)) for n, s in records]


def masked_codons(protein_aln: str, codon_aln: str) -> int:
    """Residues whose codon is a gap; ValueError if a codon encodes another residue."""
    codon = dict(parse_fasta(codon_aln))
    masked = 0
    for name, prot in parse_fasta(protein_aln):
        if name not in codon:
            continue
        nt = codon[name]
        if len(nt) != 3 * len(prot):
            raise ValueError(f"{name}: {len(nt)} nt for {len(prot)} protein columns")
        for i, (aa, tr) in enumerate(zip(prot, translate(nt), strict=True)):
            if aa == "-" and tr == "-":
                continue
            if tr == "-":
                masked += 1
            elif tr != aa.upper() and aa.upper() != "X":
                raise ValueError(
                    f"{name}: column {i + 1} codon {nt[3 * i : 3 * i + 3]} is not {aa}"
                )
    return masked


def _names(table: Path) -> dict[str, str]:
    """Safe name -> real name, from Step 4's names.tsv."""
    rows = table.read_text().splitlines()[1:]
    return dict(line.split("\t")[:2] for line in rows if line)


def prepare(faa: Path, aln: Path, names: Path, raw: Path, out: Path,
            extra: Path | None = None) -> list[dict]:  # fmt: skip
    """`extra`: a FASTA of CDSs, by full name, of copies that no annotation holds."""
    real = _names(names)
    safe = {v: k for k, v in real.items()}
    proteins = dict(parse_fasta(faa.read_text()))
    found_cds: dict[str, list[str]] = {}
    for name, cds in parse_fasta(extra.read_text()) if extra else []:
        found_cds[name] = [cds.upper()]
    by_dataset: dict[str, list[str]] = {}
    for name in proteins:
        if name in found_cds:
            continue
        by_dataset.setdefault(name.split("__")[0], []).append(name)
    for dataset, names_here in sorted(by_dataset.items()):
        source = names_here[0].split("__")[1]
        wanted = {n.split("__", 2)[2] for n in names_here}
        records = read_cds(cds_path(raw, dataset, source), source, wanted)
        for n in names_here:
            found_cds[n] = records.get(n.split("__", 2)[2], [])
    rows, cds_records = [], []
    for name in sorted(proteins):
        dataset, source, protein_id = name.split("__", 2)
        records = found_cds[name]
        if not records:
            raise ValueError(f"{name}: no CDS for {protein_id} in {dataset}")
        found = match(proteins[name], records)
        kept = found["status"] != "frameshift"
        rows.append({"name": name, "safe": safe[name], "status": found["status"],
                     "mismatched_codons": str(found["mismatched"]),
                     "kept": "yes" if kept else "no"})  # fmt: skip
        if kept:
            cds_records.append((safe[name], found["cds"]))
    dropped = {r["safe"] for r in rows if r["kept"] == "no"}
    cds = dict(cds_records)
    out.mkdir(parents=True, exist_ok=True)
    (out / "cds.fna").write_text(_fasta_text(cds_records))
    (out / "protein.aln").write_text(_fasta_text(
        [(n, x_mismatches(s, cds[n])) for n, s in parse_fasta(aln.read_text())
         if n not in dropped]))  # fmt: skip
    (out / "cds_match.tsv").write_text("\t".join(MATCH_FIELDS) + "\n" + "".join(
        "\t".join(r[f] for f in MATCH_FIELDS) + "\n" for r in rows))  # fmt: skip
    return rows


def read_columns(text: str) -> list[int]:
    """Kept columns from trimAl's `-colnumbering` output (`#ColumnsMap\t0, 1, ...`)."""
    line = next(line for line in text.splitlines() if line.startswith("#ColumnsMap"))
    return [int(c) for c in line.split("\t", 1)[1].replace(" ", "").split(",") if c]


def gappyout(codon: Path, protein: Path, kept: Path, columns: Path, out: Path) -> None:
    """Mask the mismatched codons of PAL2NAL's output, then keep the gappyout columns.

    `protein` is Step 4's untrimmed alignment; `kept` the protein.aln PAL2NAL read."""
    names = [n for n, _ in parse_fasta(kept.read_text())]
    original = dict(parse_fasta(protein.read_text()))
    masked = mask_mismatches([(n, original[n]) for n in names], parse_fasta(codon.read_text()))
    records = select_columns(masked, codon_columns(read_columns(columns.read_text())))
    (out / "codon_gappyout.fna").write_text(_fasta_text(records))
    (out / "nt12_gappyout.fna").write_text(_fasta_text(positions(records, (1, 2))))
    (out / "pos123.nex").write_text(
        "#nexus\nbegin sets;\n  charset pos1 = 1-.\\3;\n  charset pos2 = 2-.\\3;\n"
        "  charset pos3 = 3-.\\3;\nend;\n"
    )
    (out / "pos12.nex").write_text(
        "#nexus\nbegin sets;\n  charset pos1 = 1-.\\2;\n  charset pos2 = 2-.\\2;\nend;\n"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    for flag in ("faa", "aln", "names", "raw", "out"):
        p.add_argument(f"--{flag}", type=Path, required=True)
    p.add_argument("--extra-cds", type=Path)
    g = sub.add_parser("gappyout")
    for flag in ("codon", "protein", "kept", "columns", "out"):
        g.add_argument(f"--{flag}", type=Path, required=True)
    c = sub.add_parser("check")
    for flag in ("protein", "codon"):
        c.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    if a.command == "prepare":
        rows = prepare(a.faa, a.aln, a.names, a.raw, a.out, a.extra_cds)
        counts = {
            s: sum(r["status"] == s for r in rows) for s in ("exact", "mismatch", "frameshift")
        }
        print(" ".join(f"{k}={v}" for k, v in counts.items()))
    elif a.command == "gappyout":
        gappyout(a.codon, a.protein, a.kept, a.columns, a.out)
    else:
        print(masked_codons(a.protein.read_text(), a.codon.read_text()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
