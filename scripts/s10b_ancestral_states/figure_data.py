#!/usr/bin/env python3
"""The tables and trees Fig. 3, Fig. S5 and Fig. S6 are drawn from.

    figure_data.py --root . --out FIGURES

Writes FIGURES/fig_3/, FIGURES/fig_s5/ and FIGURES/fig_s6/, one folder per figure.

Fig. 3 (sting) and Fig. S5 (venom chemistry): the reconstruction of the main run on the 56-ant
species tree alone: each node's share of stochastic maps in each state, and each ant's coded
state (never a sampled one). Fig. S6 (one panel per family, on the concatenated tree): Fig. S4's
losses as the genomes support them (built by Step 9's figure_data.py), Step 8's robust
duplications and tip copy numbers, with the sting reconstruction. Standard library only.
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


def _state_tree(folder: Path, name: str, run_dir: Path, character: str, matrix: Path,
                taxa: list[dict], title: str, subtitle: str) -> None:  # fmt: skip
    """One gene-agnostic figure: the run's ant tree, node pies and coded tip states."""
    (folder / f"{name}.tre").write_text((run_dir / "tree.nwk").read_text())
    label = {r["key"]: r["label"] for r in _tsv(run_dir / "node_keys.tsv")}
    states = STATES[character]
    s09.write_tsv(folder / f"{name}_pies.tsv", [
        {"label": label[r["key"]]} | {s: r[s] for s in states}
        for r in _tsv(run_dir / "map_share.tsv")])  # fmt: skip
    s09.write_tsv(folder / f"{name}_states.tsv", _states_rows(matrix, character))
    s09.write_tsv(folder / f"{name}_tips.tsv", [
        {k: t[k] for k in ("dataset_id", "species", "subfamily", "role")} for t in taxa
        if t["role"] == "ant"])  # fmt: skip
    s09.write_tsv(folder / f"{name}_panel.tsv", [{
        "file": name, "title": title, "subtitle": subtitle, "tree": str(folder / f"{name}.tre"),
        "pies": str(folder / f"{name}_pies.tsv"), "states": str(folder / f"{name}_states.tsv"),
        "tips": str(folder / f"{name}_tips.tsv"),
    }])  # fmt: skip


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    fig3, s5, s6 = a.out / "fig_3", a.out / "fig_s5", a.out / "fig_s6"
    for folder in (fig3, s5, s6):
        folder.mkdir(parents=True, exist_ok=True)
    s07, s08 = a.root / "results/s07_species_tree", a.root / "results/s08_reconciliation"
    s09r, s10 = a.root / "results/s09_loss_verification", a.root / "results/s10_trait_evolution"
    out = a.root / "results/s10b_ancestral_states"
    maps = tomllib.loads((a.root / "config/params.toml").read_text())["s10b_ancestral_states"]
    taxa = _tsv(s07 / "taxa.tsv")

    def subtitle(run: str) -> str:
        return (f"Concatenated species tree, ants only, topology only. Pies: share of "
                f"{maps['stochastic_maps']} stochastic maps in each state ({_selected(out / run)} "
                "model); squares: the state coded from the literature")  # fmt: skip

    _state_tree(fig3, "fig_3", out / "sting_main", "sting", s10 / "sting_matrix.tsv", taxa,
                "Fig. 3. The sting: ancestral states", subtitle("sting_main"))  # fmt: skip
    _state_tree(s5, "fig_s5", out / "chem_main", "chemistry", s10 / "chemistry_matrix.tsv", taxa,
                "Fig. S5. Venom chemistry: ancestral states", subtitle("chem_main"))  # fmt: skip

    # Fig. S6: Fig. S4's tree with the sting pies (branch ids at the nodes) and the gene events.
    ids = {frozenset(b["members"].split(",")): b["branch"] for b in _tsv(s08 / "branches.tsv")}
    verdicts = _tsv(s09r / "branch_verdicts.tsv")
    branches = _tsv(s08 / "branches.tsv")
    tip_branch = {b["branch"]: b["members"] for b in branches if b["n_taxa"] == "1"}
    lowest = _tsv(s08 / "copy_numbers.tsv")
    robust = _tsv(s08 / "robust.tsv")
    sting = STATES["sting"]
    pies = []
    for r in _tsv(out / "sting_main/map_share.tsv"):
        branch = ids.get(frozenset(r["key"].split(",")))
        if branch is None:
            raise SystemExit(f"ant node not a branch of the concatenated tree: {r['key']}")
        pies.append({"branch": branch} | {s: r[s] for s in sting})
    s09.write_tsv(s6 / "sting_pies.tsv", pies)
    s09.write_tsv(s6 / "sting_states.tsv", _states_rows(s10 / "sting_matrix.tsv", "sting"))

    events_subtitle = SUBTITLE.format(maps=maps["stochastic_maps"],
                                      model=_selected(out / "sting_main"))  # fmt: skip
    panels = []
    newick = (s07 / "rooted/concat.tre").read_text()
    for i, family in enumerate(NAMES):
        mine = [v for v in verdicts if v["family"] == family]
        # Step 8's copy numbers, so that the tips agree with the events drawn (PDR, Step 9 rules).
        copies = {tip_branch[r["branch"]]: int(r["lowest"]) for r in lowest
                  if r["family"] == family and r["branch"] in tip_branch}  # fmt: skip
        stem = s6 / f"{family}_concat"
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
            "file": f"fig_s6_{family}",
            "title": f"Fig. S6{'ab'[i]}. {NAMES[family]} on the ancestral sting: {dups} "
                     f"duplications, {supported} of {losses} losses supported by the genomes",
            "subtitle": events_subtitle, "tree": f"{stem}.tre",
            "branches": f"{stem}_branches.tsv", "tips": f"{stem}_tips.tsv",
            "pies": str(s6 / "sting_pies.tsv"), "states": str(s6 / "sting_states.tsv"),
        })  # fmt: skip
    s09.write_tsv(s6 / "panels.tsv", panels)
    return 0


if __name__ == "__main__":
    sys.exit(main())
