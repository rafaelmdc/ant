#!/usr/bin/env python3
"""Step 11: Ag5 against PLA1 on the species tree, and the conclusions of Table 2.

    synthesis.py --root . --out DIR

Reads the results of Steps 7-10b and writes DIR/totals.tsv (duplications and losses per family),
shared_losses.tsv (branches with a genome-verified loss in both families), trait_branches.tsv
(each branch where the sting or venom chemistry changes in Step 10b's main run, with the Ag5 and
PLA1 events on it), formicine_copies.tsv and conclusions.tsv (C1-C7: holds, or depends on a named
method choice). Events are Step 8's robust duplications and Step 9's verified losses; only
verified losses are interpreted. Standard library only.
"""

import argparse
import csv
import sys
from pathlib import Path

FAMILIES = ("ag5", "pla1")
TIERS = ["strongly supported", "most likely", "equivocal"]
NAMES = {"ag5": "Ag5", "pla1": "PLA1"}
CHARACTERS = {"sting": "sting_main", "chemistry": "chem_main"}
STATES = {
    "sting": ["functional", "reduced", "lost"],
    "chemistry": ["protein", "alkaloid", "formic_acid", "non_venom_defence"],
}


def _int(row: dict | None, column: str) -> int:
    return int(row[column]) if row else 0


def totals(robust: list[dict], verdicts: list[dict]) -> list[dict]:
    """Per family: robust duplications, and robust, verified, refuted and unresolved losses."""
    out = []
    for family in FAMILIES:
        mine = [v for v in verdicts if v["family"] == family]
        if not mine and not any(r["family"] == family for r in robust):
            continue
        losses = sum(int(v["robust"]) for v in mine)
        verified = sum(int(v["verified"]) for v in mine)
        refuted = sum(
            min(int(v["refuted_max"]), int(v["robust"]) - int(v["verified"])) for v in mine
        )
        dups = sum(
            int(r["robust"])
            for r in robust
            if (r["family"], r["event"]) == (family, "duplications")
        )
        out.append({"family": family, "duplications": dups, "losses": losses,
                    "verified": verified, "refuted": refuted,
                    "unresolved": losses - verified - refuted})  # fmt: skip
    return out


def shared_losses(verdicts: list[dict]) -> list[dict]:
    """Branches with a verified loss in both families, in branch order."""
    by = {(v["family"], v["branch"]): v for v in verdicts if int(v["verified"])}
    rows = []
    for branch in sorted({b for f, b in by if f == "ag5"} & {b for f, b in by if f == "pla1"}):
        a, p = by[("ag5", branch)], by[("pla1", branch)]
        rows.append(
            {
                "branch": branch,
                "label": a["label"],
                "ag5_verified": int(a["verified"]),
                "pla1_verified": int(p["verified"]),
            }
        )
    return rows


def _parent(members: frozenset, nodes: dict) -> str | None:
    above = [k for k, m in nodes.items() if members < m]
    return min(above, key=lambda k: len(nodes[k])) if above else None


def change_branches(nodes: list[dict], tips: dict[str, str | None]) -> list[dict]:
    """Branches whose end state differs from the state at their start.

    A node's state is its top state; a tip's, its coded state if it has one (None for two-state
    or unknown tips, which are never counted). Rows: members (sorted, joined by ","), from, to,
    and tier: the weaker of the two ends' tiers in Step 10b (strongly supported, most likely,
    equivocal); a coded tip counts as strongly supported.
    """
    sets = {r["key"]: frozenset(r["key"].split(",")) for r in nodes}
    state = {r["key"]: r["top_state"] for r in nodes}
    tier = {r["key"]: r["tier"] for r in nodes}
    rows = []
    children = [(k, state[k]) for k in sets] + [(t, s) for t, s in tips.items() if s]
    for key, end in sorted(children, key=lambda c: (-len(c[0].split(",")), c[0])):
        parent = _parent(frozenset(key.split(",")), sets)
        if parent is not None and state[parent] != end:
            members = ",".join(sorted(key.split(",")))
            ends = (tier[parent], tier.get(key, "strongly supported"))
            rows.append({"members": members, "from": state[parent], "to": end,
                         "tier": max(ends, key=TIERS.index)})  # fmt: skip
    return rows


def trait_branches(changes: dict[str, list[dict]], robust: list[dict], verdicts: list[dict],
                   branches: list[dict]) -> list[dict]:  # fmt: skip
    """Each change branch with its Step 8 id and the Ag5 and PLA1 events on it."""
    by_members = {",".join(sorted(b["members"].split(","))): b for b in branches}
    dups = {(r["family"], r["branch"]): r for r in robust if r["event"] == "duplications"}
    losses = {(v["family"], v["branch"]): v for v in verdicts}
    rows = []
    for character, found in changes.items():
        for c in found:
            b = by_members.get(c["members"], {})
            branch = b.get("branch", "")
            row = {"character": character, "branch": branch, "label": b.get("label", ""),
                   "from": c["from"], "to": c["to"], "tier": c["tier"]}  # fmt: skip
            for family in FAMILIES:
                row[f"{family}_duplications"] = _int(dups.get((family, branch)), "robust")
                row[f"{family}_robust_losses"] = _int(losses.get((family, branch)), "robust")
                row[f"{family}_verified_losses"] = _int(losses.get((family, branch)), "verified")
            rows.append(row)
    return rows


def formicine_copies(
    copy_numbers: list[dict], branches: list[dict], taxa: list[dict]
) -> list[dict]:
    """Each formicine's lowest copy number of each family (Step 8)."""
    tip_of = {b["branch"]: b["members"] for b in branches if b["n_taxa"] == "1"}
    lowest = {(r["family"], tip_of[r["branch"]]): int(r["lowest"])
              for r in copy_numbers if r["branch"] in tip_of}  # fmt: skip
    return [
        {"dataset_id": t["dataset_id"], "species": t["species"]}
        | {f: lowest[(f, t["dataset_id"])] for f in FAMILIES}
        for t in taxa
        if t["subfamily"] == "Formicinae"
    ]


def branch_baseline(nodes: list[dict], tips: list[str], verdicts: list[dict],
                    branches: list[dict]) -> list[dict]:  # fmt: skip
    """Per family: the ant branches of Step 10b's tree (inner, below the root; and tips), and how
    many carry a verified loss. The baseline for the losses on the branches where the sting changed.
    """
    by_members = {frozenset(b["members"].split(",")): b["branch"] for b in branches}
    keys = [frozenset(n["key"].split(",")) for n in nodes]
    root = max(keys, key=len)
    inner = [by_members[k] for k in keys if k != root]
    tip = [by_members[frozenset([t])] for t in tips]
    rows = []
    for family in FAMILIES:
        lost = {v["branch"] for v in verdicts if v["family"] == family and int(v["verified"])}
        for name, ids in (("inner", inner), ("tip", tip)):
            rows.append({"family": family, "branches": name, "total": len(ids),
                         "with_verified_loss": len(lost & set(ids))})  # fmt: skip
    return rows


def undetermined(losses: list[dict], family: str, branch: str, names: dict[str, str]) -> list[str]:
    """Species below a loss that Step 9 leaves unresolved in any analysis, by name."""
    found = set()
    for r in losses:
        if (r["family"], r["branch"]) == (family, branch):
            found |= {
                s.split("=")[0] for s in r["statuses"].split(",") if s.endswith("=unresolved")
            }
    return sorted(names[i] for i in found)


def verdict_of(holds: bool, depends_on: str = "") -> tuple[str, str]:
    """`yes` when the conclusion holds under every analysis, else `depends` on the named choice."""
    return ("yes", "") if holds else ("depends", depends_on)


def _read(path: Path) -> list[dict]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _write(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _coded(row: dict, states: list[str]) -> str | None:
    possible = [s for s in states if float(row[s]) > 0]
    return possible[0] if len(possible) == 1 else None


def conclusions(r: dict) -> list[dict]:
    """C1-C7b of the design, from the tables in `r` (see main)."""
    tot = {t["family"]: t for t in r["totals"]}
    ag5_b113 = next(v for v in r["verdicts"] if (v["family"], v["branch"]) == ("ag5", "B113"))
    form = r["formicine_copies"]
    agreement = r["agreement"]
    counts = {(a["check"], a["item"]): a for a in agreement if a["kind"] == "count"}
    sting_checks = sorted({a["check"] for a in agreement if a["check"].startswith("sting")})
    rerun = {(x["family"], x["item"]): x for x in r["rerun"]}
    rows = []

    def add(cid, question, statement, holds, depends_on, evidence):
        h, d = verdict_of(holds, depends_on)
        rows.append({"id": cid, "question": question, "statement": statement, "holds": h,
                     "depends_on": d, "evidence": evidence})  # fmt: skip

    a, p = tot["ag5"], tot["pla1"]
    add("C1", "Q1", "Ag5 is a multi-copy family that duplicated repeatedly", a["duplications"] > 0,
        "", f"{a['duplications']} robust duplications: the lowest count over both methods, both "
        "species trees and every root")  # fmt: skip
    gone = all(f["ag5"] == 0 for f in form)
    c2 = int(ag5_b113["robust"]) >= 1 and int(ag5_b113["verified"]) >= 1 and gone
    open_ = r["undetermined"]
    c2_text = "Ag5 was lost on the formicine stem, and no formicine has an annotated Ag5 copy"
    depends = ag5_b113["depends_on"].replace(",", " and ")
    c2_evidence = (
        f"{ag5_b113['robust']} robust losses on the formicine stem ({ag5_b113['max']} at most, "
        f"depending on the {depends}), {ag5_b113['verified']} supported by the genomes; no "
        f"working copy was recognised in any formicine genome, but {len(open_)} of {len(form)} "
        f"hold an undetermined locus ({', '.join(open_)})"
    )
    add("C2", "Q1", c2_text, c2, "", c2_evidence)
    kept = [f["pla1"] for f in form]
    add(
        "C3",
        "Q1",
        "PLA1 is kept in every formicine",
        min(kept) >= 1,
        "",
        f"{min(kept)}–{max(kept)} PLA1 copies in each of the {len(form)} formicines",
    )
    shift = "; ".join(f"{NAMES[f]} {x['main']} → {x['rerun']}"
                      for f in FAMILIES if (x := rerun.get((f, "robust losses"))))  # fmt: skip
    add("C4", "Q2", "Most robust losses are supported by the genomes", False,
        "the gene set (the rerun's added losses were not checked); close for PLA1",
        f"supported: Ag5 {a['verified']} of {a['losses']}, PLA1 {p['verified']} of {p['losses']} "
        f"(a majority by {2 * p['verified'] - p['losses']} loss); refuted: Ag5 {a['refuted']}, "
        f"PLA1 {p['refuted']}; with the missed copies, robust losses go {shift}")  # fmt: skip
    loss_ok = all(counts.get((c, "losses"), {}).get("agrees") == "yes" for c in sting_checks)
    red_bad = [c for c in sting_checks if counts.get((c, "reductions"), {}).get("agrees") == "no"]
    species = counts.get(("sting_species", "losses"), {})
    reductions = counts.get(("sting_species", "reductions"), {})
    add("C5", "Q3", "The sting was lost once and reduced about four times in the sample",
        loss_ok and not red_bad, "the evidence level of the trait codes, for the reductions",
        f"losses: every check agrees by the rule (the main median inside the check's interval); "
        f"with species-level tips only the median is {species.get('in_check', '?')} against "
        f"{species.get('main', '?')}. Reductions: {reductions.get('in_check', '?')} with "
        f"species-level tips only, against {reductions.get('main', '?')}")  # fmt: skip
    key = r["b113_key"]
    matched = [x for x in agreement if x["kind"] == "node" and x["item"] == key]
    nodes_ok = bool(matched) and all(x["agrees"] == "yes" for x in matched)
    changes = {(t["character"], t["branch"]): t for t in r["trait_branches"]}
    on_stem = (changes.get(("sting", "B113"), {}).get("to") == "lost"
               and changes.get(("chemistry", "B113"), {}).get("to") == "formic_acid")  # fmt: skip
    add("C6", "Q3", "Ag5's formicine loss, the sting loss and the switch to formic acid fall on "
        "the same branch", c2 and on_stem and nodes_ok, "",
        "Step 10b changes the formicine stem to lost and to formic acid, and every check agrees "
        "on that node; C2 holds. The order of the three along the branch is not known")  # fmt: skip
    shared = r["shared_losses"]
    attine = r["attine_members"]
    in_attines = [s for s in shared if set(r["members"][s["branch"]].split(",")) <= attine]
    add("C7a", "Q3", f"Ag5 and PLA1 have verified losses on the same {len(shared)} branches",
        True, "", "; ".join(s["label"] for s in shared))  # fmt: skip
    species_attine = [x for x in agreement if x["check"] == "sting_species" and x["kind"] == "node"
                      and x["agrees"] == "no" and set(x["item"].split(",")) <= attine]  # fmt: skip
    add("C7b", "Q3", f"{len(in_attines)} of them are in the attines, whose sting is reduced",
        not species_attine, "the evidence level of the trait codes (the attine nodes are `reduced` "
        "only with genus-level tips)", "; ".join(s["label"] for s in in_attines))  # fmt: skip
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for flag in ("root", "out"):
        parser.add_argument(f"--{flag}", type=Path, required=True)
    a = parser.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)
    res = a.root / "results"
    robust = _read(res / "s08_reconciliation/robust.tsv")
    branches = _read(res / "s08_reconciliation/branches.tsv")
    verdicts = _read(res / "s09_loss_verification/branch_verdicts.tsv")
    taxa = _read(res / "s07_species_tree/taxa.tsv")
    s10b = res / "s10b_ancestral_states"
    changes = {}
    for character, run in CHARACTERS.items():
        matrix = _read(res / f"s10_trait_evolution/{character}_matrix.tsv")
        tips = {m["dataset_id"]: _coded(m, STATES[character]) for m in matrix}
        changes[character] = change_branches(_read(s10b / run / "nodes.tsv"), tips)
    nodes_sting = _read(s10b / "sting_main/nodes.tsv")
    ants = [m["dataset_id"] for m in _read(res / "s10_trait_evolution/sting_matrix.tsv")]
    tables = {
        "totals": totals(robust, verdicts),
        "baseline": branch_baseline(nodes_sting, ants, verdicts, branches),
        "shared_losses": shared_losses(verdicts),
        "trait_branches": trait_branches(changes, robust, verdicts, branches),
        "formicine_copies": formicine_copies(
            _read(res / "s08_reconciliation/copy_numbers.tsv"), branches, taxa
        ),
    }
    members = {b["branch"]: b["members"] for b in branches}
    attine = next(b for b in branches if b["label"].startswith("MRCA of Cyphomyrmex costatus"))
    names = {t["dataset_id"]: t["species"] for t in taxa}
    for t in _read(a.root / "config/taxa_selection.tsv"):
        names.setdefault(t["refseq_accession"], t["species"])
    losses = _read(res / "s09_loss_verification/losses.tsv")
    tables["conclusions"] = conclusions(tables | {
        "undetermined": undetermined(losses, "ag5", "B113", names),
        "rerun": _read(res / "s09_loss_verification_rerun/comparison.tsv"),
        "verdicts": verdicts, "agreement": _read(s10b / "agreement.tsv"), "members": members,
        "attine_members": set(attine["members"].split(",")),
        "b113_key": ",".join(sorted(members["B113"].split(","))),
    })  # fmt: skip
    for name, rows in tables.items():
        _write(a.out / f"{name}.tsv", rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
