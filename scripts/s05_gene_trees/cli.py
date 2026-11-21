#!/usr/bin/env python3
"""Command-line entry points for s05_gene_trees/run.sh (PDR, Steps 4-5 rules).

    cli.py model REPORT                  -> "<IQ-TREE model> <MrBayes matrix> <MrBayes rates>"
    cli.py nexus ALN TREEFILE REPORT NGEN SEED OUT --settings k=v ...
    cli.py diagnostics PREFIX NGEN MAX_ASDSF MIN_ESS FAMILY OUT
    cli.py consensus CON_TRE OUT
    cli.py compare FAMILY ML_DIR BAYES NJ MIN_UFBOOT MIN_ALRT NAMES OUT_DIR
    cli.py constraint ALN NAMES MANIFEST RULE OUT     (exit 3 when the clade is empty or everything)
    cli.py au REPORT HYPOTHESES_TSV ALPHA OUT
    cli.py root TREEFILE NAMES MANIFEST FAMILY OUT_DIR

Trees are read and written with safe names; tables and the rooted trees are written with the
gene-set names (NAMES.tsv from s04_alignment). Standard library only.
"""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "s03_homologs"))
sys.path.insert(0, str(HERE.parent / "s04_alignment"))
import au  # noqa: E402
import compare  # noqa: E402
import diagnostics  # noqa: E402
import models  # noqa: E402
import nexus  # noqa: E402
import rooting  # noqa: E402
from names import read_names, restore_newick  # noqa: E402
from search import read_fasta  # noqa: E402
from tree import leaf_names, midpoint_side, parse_newick, reroot, write_newick  # noqa: E402

VERSIONS = ("untrimmed", "gappyout", "automated1")
# IQ-TREE matrix -> phangorn dist.ml model name (for nj.R).
PHANGORN = {"LG": "LG", "WAG": "WAG", "JTT": "JTT", "Dayhoff": "Dayhoff", "VT": "VT",
            "Blosum62": "Blosum62", "cpREV": "cpREV", "rtREV": "RtREV"}  # fmt: skip


def _write(path: Path, rows: list[dict], fields: list[str], names: Path | None = None) -> None:
    text = "\t".join(fields) + "\n"
    text += "".join("\t".join("" if r[f] is None else str(r[f]) for f in fields) + "\n"
                    for r in rows)  # fmt: skip
    path.write_text(restore_newick(text, names) if names else text)


def _datasets(manifest: Path) -> dict[str, dict]:
    """Manifest rows by annotation (au.annotations), not by dataset ID."""
    with manifest.open(newline="") as handle:
        return au.annotations(list(csv.DictReader(handle, delimiter="\t")))


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "model":
        best = models.best_model(Path(args[0]))
        matrix, rates = models.mrbayes_model(best)
        print(best, matrix, rates, PHANGORN[best.split("+")[0]])
    elif command == "nexus":
        aln, treefile, report, ngen, seed, out, *rest = args
        settings = dict(item.split("=", 1) for item in rest)
        model = models.mrbayes_model(models.best_model(Path(report)))
        Path(out).write_text(nexus.nexus(read_fasta(Path(aln)), Path(treefile).read_text(),
                                         model, settings, int(ngen), int(seed)))  # fmt: skip
    elif command == "diagnostics":
        prefix, ngen, max_asdsf, min_ess, family, out = args
        row = diagnostics.read_diagnostics(prefix, int(ngen), float(max_asdsf), float(min_ess))
        _write(Path(out), [{"family": family, **row}], ["family", *row])
    elif command == "consensus":
        Path(args[1]).write_text(nexus.read_consensus(Path(args[0])) + "\n")
    elif command == "compare":
        family, ml_dir, bayes, nj, min_ufboot, min_alrt, names, out_dir = args
        ml = {v: (Path(ml_dir) / f"ml_{v}.treefile").read_text() for v in VERSIONS}
        out, table = Path(out_dir), Path(names)
        pairs = [(a, b) for i, a in enumerate(VERSIONS) for b in VERSIONS[i + 1 :]]
        rf_rows = []
        for a, b in pairs:
            distance, normalised = compare.rf(ml[a], ml[b])
            rf_rows.append({"family": family, "a": a, "b": b, "rf": distance,
                            "rf_normalised": normalised})  # fmt: skip
        _write(out / "rf.tsv", rf_rows, ["family", "a", "b", "rf", "rf_normalised"])
        others = {v: ml[v] for v in VERSIONS if v != "gappyout"}
        rows = compare.sensitive_splits(ml["gappyout"], others)
        _write(out / "sensitive_splits.tsv", rows, list(rows[0]) if rows else ["split"], table)
        rows = compare.robust_nodes(
            ml["gappyout"],
            Path(bayes).read_text(),
            Path(nj).read_text(),
            float(min_ufboot),
            float(min_alrt),
        )
        _write(out / "robust_nodes.tsv", rows, list(rows[0]) if rows else ["split"], table)
    elif command == "constraint":
        aln, names, manifest, rule, out = args
        back = read_names(Path(names))
        safe = [name for name, _ in read_fasta(Path(aln))]
        original = [back[s] for s in safe]
        clade = au.clade_for(rule, original, _datasets(Path(manifest)))
        if not 2 <= len(clade) < len(original):
            print(f"{rule}: {len(clade)} of {len(original)} tips; not a testable clade")
            return 3
        chosen = {s for s, o in zip(safe, original, strict=True) if o in clade}
        Path(out).write_text(au.constraint(safe, chosen) + "\n")
    elif command == "au":
        report, hypotheses, alpha, out = args
        names = Path(hypotheses).read_text().split()  # tree 2, 3, ... in this order
        rows = []
        for r in au.read_au(Path(report)):
            hypothesis = "ml" if r["tree"] == 1 else names[r["tree"] - 2]
            rejected = "" if r["tree"] == 1 else ("yes" if r["p_au"] < float(alpha) else "no")
            rows.append({"hypothesis": hypothesis, **r, "rejected": rejected})
        _write(Path(out), rows, ["hypothesis", "tree", "logl", "p_au", "rejected"])
    elif command == "root":
        treefile, names, manifest, family, out_dir = args
        table, out = Path(names), Path(out_dir)
        newick = Path(treefile).read_text()
        back = read_names(table)
        roles = {k: v["role"] for k, v in _datasets(Path(manifest)).items()}
        safe_of = {back[s]: s for s in leaf_names(parse_newick(newick))}
        outgroup = {safe_of[o] for o in rooting.outgroup_tips(list(safe_of), roles)}
        decision = rooting.root_decision(newick, outgroup)
        for root in decision["roots"]:
            side = (
                frozenset(outgroup) if root == "outgroup" else midpoint_side(parse_newick(newick))
            )
            rooted = write_newick(reroot(parse_newick(newick), side))
            (out / f"rooted_{root}.treefile").write_text(restore_newick(rooted, table) + "\n")
        row = {"family": family, **decision, "roots": ",".join(decision["roots"])}
        _write(out / "rooting.tsv", [row], list(row), table)
    else:
        raise SystemExit(f"unknown command {command}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
