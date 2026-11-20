#!/usr/bin/env python3
"""Helpers for the MrBayes pilot (pilot.sh): safe names, the NEXUS input, and the diagnostics.

    pilot_tools.py rename IN.faa OUT.faa NAMES.tsv
    pilot_tools.py nexus ALN.faa TREEFILE IQTREE_REPORT NGEN SEED OUT.nex
    pilot_tools.py diagnostics RUN_PREFIX LOG OUT.tsv

Taxon names become t0001, t0002, ... before any tree program sees them: the family FASTA names
hold '-' and '.', which NEXUS treats as punctuation. The model is the best-fit model IQ-TREE's
ModelFinder chose, translated to MrBayes (matrix fixed, rate variation as chosen). Standard
library only.
"""

import re
import sys
from pathlib import Path

# IQ-TREE matrix -> MrBayes aamodelpr name (MrBayes 3.2.9 `help prset`).
MATRICES = {
    "LG": "lg", "WAG": "wag", "JTT": "jones", "Dayhoff": "dayhoff", "VT": "vt",
    "Blosum62": "blosum", "cpREV": "cprev", "rtREV": "rtrev", "Poisson": "poisson",
}  # fmt: skip


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records, name, seq = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq)))
            name, seq = line[1:].split()[0], []
        elif line.strip():
            seq.append(line.strip())
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def mrbayes_model(iqtree_model: str) -> tuple[str, str]:
    """'LG+I+G4' -> ('lg', 'invgamma'). Raises ValueError for anything MrBayes cannot run."""
    matrix, *parts = iqtree_model.split("+")
    if matrix not in MATRICES:
        raise ValueError(f"no MrBayes matrix for {matrix!r} ({iqtree_model})")
    inv = "I" in parts
    gamma = any(re.fullmatch(r"G\d*", p) for p in parts)
    other = [p for p in parts if p != "I" and not re.fullmatch(r"G\d*", p)]
    if other:
        raise ValueError(f"MrBayes cannot run {'+'.join(other)} ({iqtree_model})")
    rates = {(False, False): "equal", (True, False): "propinv", (False, True): "gamma",
             (True, True): "invgamma"}[(inv, gamma)]  # fmt: skip
    return MATRICES[matrix], rates


def best_model(iqtree_report: Path) -> str:
    match = re.search(r"Best-fit model according to \w+: (\S+)", iqtree_report.read_text())
    if not match:
        raise ValueError(f"no best-fit model in {iqtree_report}")
    return match.group(1)


def nexus(aln: Path, treefile: Path, report: Path, ngen: int, seed: int) -> str:
    records = read_fasta(aln)
    width = len(records[0][1])
    tree = re.sub(r"\)[^:,();]+", ")", treefile.read_text().strip())  # drop support labels
    matrix, rates = mrbayes_model(best_model(report))
    rows = "\n".join(f"  {name} {seq}" for name, seq in records)
    return f"""#NEXUS
begin data;
  dimensions ntax={len(records)} nchar={width};
  format datatype=protein gap=- missing=?;
  matrix
{rows}
  ;
end;

begin trees;
  tree mltree = [&U] {tree}
end;

begin mrbayes;
  set autoclose=yes nowarn=yes seed={seed} swapseed={seed};
  set usebeagle=yes beagledevice=cpu beagleprecision=double beaglesse=yes beaglescaling=dynamic;
  lset rates={rates} ngammacat=4;
  prset aamodelpr=fixed({matrix});
  mcmcp ngen={ngen} nruns=2 nchains=4 samplefreq=500 printfreq=1000 diagnfreq=5000
        stoprule=yes stopval=0.01 burninfrac=0.25 relburnin=yes nperts=5 checkpoint=no;
  startvals tau=mltree V=mltree;
  mcmc;
end;
"""


def diagnostics(prefix: str, log: Path) -> list[dict]:
    """ASDSF by generation from <prefix>.mcmc, with seconds per generation from the log."""
    rows = []
    mcmc = Path(f"{prefix}.mcmc")
    if mcmc.exists():
        lines = [x for x in mcmc.read_text().splitlines() if x and not x.startswith("[")]
        header = lines[0].split("\t")
        col = next(i for i, h in enumerate(header) if h.startswith("AvgStdDev"))
        for line in lines[1:]:
            fields = line.split("\t")
            rows.append({"generation": int(fields[0]), "asdsf": fields[col]})
    return rows


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "rename":
        src, out, names = map(Path, args)
        records = read_fasta(src)
        out.write_text("".join(f">t{i:04d}\n{seq}\n" for i, (_, seq) in enumerate(records, 1)))
        names.write_text("safe\tname\n" + "".join(
            f"t{i:04d}\t{name}\n" for i, (name, _) in enumerate(records, 1)))  # fmt: skip
    elif command == "nexus":
        aln, tree, report, ngen, seed, out = args
        Path(out).write_text(nexus(Path(aln), Path(tree), Path(report), int(ngen), int(seed)))
    elif command == "diagnostics":
        prefix, log, out = args
        rows = diagnostics(prefix, Path(log))
        Path(out).write_text("generation\tasdsf\n" + "".join(
            f"{r['generation']}\t{r['asdsf']}\n" for r in rows))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
