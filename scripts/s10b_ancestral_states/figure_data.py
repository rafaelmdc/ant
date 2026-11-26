#!/usr/bin/env python3
"""The tables and trees Fig. 3 and Fig. S5 are drawn from.

    figure_data.py --root . --out FIGURES

Writes FIGURES/fig_3/ and FIGURES/fig_s5/, one folder per figure.

Fig. 3 (one panel per family, on the concatenated tree): Fig. S4's losses as the genomes support
them (built by Step 9's figure_data.py), Step 8's robust duplications and tip copy numbers, and
the sting reconstruction of the main run: each ant node's share of stochastic maps in each state,
and each ant's coded state (never a sampled one). Fig. S5: the chemistry reconstruction alone, on
the 56-ant tree. Writes panels.tsv for figure.R. Standard library only.
"""

import argparse
import csv
import importlib.util
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from prepare import STATES  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "s09_figure_data", HERE.parent / "s09_loss_verification/figure_data.py"
)
s09 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(s09)

NAMES = {"ag5": "Ag5", "pla1": "PLA1"}
SUBTITLE = (
    "Concatenated tree, topology only; events inferred by every analysis. Pies: share of {maps} "
    "stochastic maps per sting state ({model}); squares: coded state"
)


def coded_state(row: dict, states: list[str]) -> str:
    """A tip's coded state from its Step 10 row: one state, `a|b`, or `unknown`."""
    possible = [s for s in states if float(row[s]) > 0]
    return "unknown" if len(possible) == len(states) else "|".join(possible)


def _tsv(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _selected(run_dir: Path) -> str:
    [model] = [r["model"] for r in _tsv(run_dir / "fits.tsv") if r["selected"] == "yes"]
    return model


def _states_rows(matrix: Path, character: str) -> list[dict]:
    return [
        {"dataset_id": r["dataset_id"], "state": coded_state(r, STATES[character])}
        for r in _tsv(matrix)
    ]


def _with_duplications(rows: list[dict], robust: list[dict], family: str) -> list[dict]:
    dups = {
        r["branch"]: int(r["robust"])
        for r in robust
        if (r["family"], r["event"]) == (family, "duplications") and int(r["robust"])
    }
    out = [r | {"duplications": dups.pop(r["branch"], 0)} for r in rows]
    if dups:
        raise SystemExit(f"robust duplications on branches not in the tree: {sorted(dups)}")
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    fig3, s5 = a.out / "fig_3", a.out / "fig_s5"
    fig3.mkdir(parents=True, exist_ok=True)
    s5.mkdir(parents=True, exist_ok=True)
    s07, s08 = a.root / "results/s07_species_tree", a.root / "results/s08_reconciliation"
    s09r, s10 = a.root / "results/s09_loss_verification", a.root / "results/s10_trait_evolution"
    out = a.root / "results/s10b_ancestral_states"
    maps = tomllib.loads((a.root / "config/params.toml").read_text())["s10b_ancestral_states"]
    ids = {frozenset(b["members"].split(",")): b["branch"] for b in _tsv(s08 / "branches.tsv")}
    verdicts = _tsv(s09r / "branch_verdicts.tsv")
    branches = _tsv(s08 / "branches.tsv")
    tip_branch = {b["branch"]: b["members"] for b in branches if b["n_taxa"] == "1"}
    lowest = _tsv(s08 / "copy_numbers.tsv")
    robust = _tsv(s08 / "robust.tsv")
    taxa = _tsv(s07 / "taxa.tsv")

    sting = STATES["sting"]
    pies = []
    for r in _tsv(out / "sting_main/map_share.tsv"):
        branch = ids.get(frozenset(r["key"].split(",")))
        if branch is None:
            raise SystemExit(f"ant node not a branch of the concatenated tree: {r['key']}")
        pies.append({"branch": branch} | {s: r[s] for s in sting})
    s09.write_tsv(fig3 / "sting_pies.tsv", pies)
    s09.write_tsv(fig3 / "sting_states.tsv", _states_rows(s10 / "sting_matrix.tsv", "sting"))

    subtitle = SUBTITLE.format(maps=maps["stochastic_maps"], model=_selected(out / "sting_main"))
    panels = []
    newick = (s07 / "rooted/concat.tre").read_text()
    for i, family in enumerate(NAMES):
        mine = [v for v in verdicts if v["family"] == family]
        # Step 8's copy numbers, so that the tips agree with the events drawn (PDR, Step 9 rules).
        copies = {tip_branch[r["branch"]]: int(r["lowest"]) for r in lowest
                  if r["family"] == family and r["branch"] in tip_branch}  # fmt: skip
        stem = fig3 / f"{family}_concat"
        Path(f"{stem}.tre").write_text(s09.labelled(newick, ids) + "\n")
        rows = _with_duplications(s09.branch_rows(newick, ids, mine, copies), robust, family)
        s09.write_tsv(Path(f"{stem}_branches.tsv"), rows)
        s09.write_tsv(Path(f"{stem}_tips.tsv"), [
            {k: t[k] for k in ("dataset_id", "species", "subfamily", "role")}
            | {"copies": copies[t["dataset_id"]]} for t in taxa])  # fmt: skip
        supported = sum(int(v["verified"]) for v in mine)
        losses = sum(int(v["robust"]) for v in mine)
        dups = sum(int(r["duplications"]) for r in rows)
        panels.append({
            "file": f"fig_3_{family}",
            "title": f"Fig. 3{'ab'[i]}. {NAMES[family]} on the ancestral sting: {dups} "
                     f"duplications, {supported} of {losses} losses supported by the genomes",
            "subtitle": subtitle, "tree": f"{stem}.tre", "branches": f"{stem}_branches.tsv",
            "tips": f"{stem}_tips.tsv", "pies": str(fig3 / "sting_pies.tsv"),
            "states": str(fig3 / "sting_states.tsv"),
        })  # fmt: skip
    s09.write_tsv(fig3 / "panels.tsv", panels)

    # Fig. S5: the chemistry tree from the main run, its node labels and pies.
    chem = out / "chem_main"
    (s5 / "fig_s5.tre").write_text((chem / "tree.nwk").read_text())
    label = {r["key"]: r["label"] for r in _tsv(chem / "node_keys.tsv")}
    states = STATES["chemistry"]
    s09.write_tsv(s5 / "fig_s5_pies.tsv", [
        {"label": label[r["key"]]} | {s: r[s] for s in states}
        for r in _tsv(chem / "map_share.tsv")])  # fmt: skip
    s09.write_tsv(s5 / "fig_s5_states.tsv", _states_rows(s10 / "chemistry_matrix.tsv", "chemistry"))
    s09.write_tsv(s5 / "fig_s5_tips.tsv", [
        {k: t[k] for k in ("dataset_id", "species", "subfamily", "role")} for t in taxa
        if t["role"] == "ant"])  # fmt: skip
    s09.write_tsv(s5 / "fig_s5_panel.tsv", [{
        "file": "fig_s5",
        "title": "Fig. S5. Venom chemistry: ancestral states",
        "subtitle": f"Concatenated species tree, ants only, topology only. Pies: share of "
                    f"{maps['stochastic_maps']} stochastic maps in each state ({_selected(chem)} "
                    "model); squares: the state coded from the literature",
        "tree": str(s5 / "fig_s5.tre"), "pies": str(s5 / "fig_s5_pies.tsv"),
        "states": str(s5 / "fig_s5_states.tsv"), "tips": str(s5 / "fig_s5_tips.tsv"),
    }])  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
