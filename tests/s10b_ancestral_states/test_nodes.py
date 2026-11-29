"""Tests for node tiers, Step 8 labels and agreement in s10b_ancestral_states (nodes.py)."""

import csv
import importlib.util

from tests.conftest import ROOT

STEP = ROOT / "scripts/s10b_ancestral_states"
_spec = importlib.util.spec_from_file_location("nodes", STEP / "nodes.py")
nodes = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(nodes)

STING = ["functional", "reduced", "lost"]
BRANCHES = [{"branch": "B007", "label": "Formicinae", "members": "A,B"}]


def probs(key, f, r, lost):
    return {"key": key, "functional": str(f), "reduced": str(r), "lost": str(lost)}


def node(key, state, tier, p=0.9):
    return {"key": key, "top_state": state, "tier": tier, "probability": f"{p:g}"}


def test_tier_boundaries():
    assert nodes.tier(0.95) == "strongly supported"
    assert nodes.tier(0.9499) == "most likely"
    assert nodes.tier(0.70) == "most likely"
    assert nodes.tier(0.6999) == "equivocal"
    assert nodes.tier(0.8, strong=0.9, likely=0.85) == "equivocal"


def test_node_labels_from_step8():
    [row] = nodes.node_table(
        [probs("B,A", 0.01, 0.02, 0.97)], [probs("B,A", 0, 0.05, 0.95)], BRANCHES, STING
    )
    assert (row["branch"], row["label"]) == ("B007", "Formicinae")
    assert (row["top_state"], row["tier"], row["probability"]) == (
        "lost",
        "strongly supported",
        "0.97",
    )
    assert row["probability_reduced"] == "0.02" and row["share_lost"] == "0.95"


def test_node_without_step8_branch():
    [row] = nodes.node_table(
        [probs("A,C", 0.5, 0.3, 0.2)], [probs("A,C", 0.5, 0.3, 0.2)], BRANCHES, STING
    )
    assert (row["branch"], row["label"], row["tier"]) == ("", "", "equivocal")


def test_agreement_same_state_lower_tier():
    [row] = nodes.agreement(
        [node("A,B", "reduced", "strongly supported", 0.97)],
        [node("A,B", "reduced", "most likely", 0.8)],
        [],
        [],
    )
    assert (row["kind"], row["item"], row["agrees"]) == ("node", "A,B", "yes")
    assert row["note"] == "strongly supported→most likely"
    assert (
        row["main"] == "strongly supported reduced (0.97)"
        and row["check"] == "most likely reduced (0.8)"
    )


def test_agreement_other_state_or_equivocal_disagrees():
    rows = nodes.agreement(
        [node("A,B", "reduced", "strongly supported"), node("C,D", "lost", "most likely")],
        [node("A,B", "lost", "strongly supported"), node("C,D", "lost", "equivocal", 0.6)],
        [],
        [],
    )
    assert [r["agrees"] for r in rows] == ["no", "no"]


def test_agreement_equivocal_main_not_tested():
    [row] = nodes.agreement(
        [node("A,B", "reduced", "equivocal", 0.5)],
        [node("A,B", "reduced", "strongly supported")],
        [],
        [],
    )
    assert row["agrees"] == "not tested"


def test_agreement_missing_clade():
    [row] = nodes.agreement(
        [node("A,B", "reduced", "strongly supported")],
        [node("A,C", "x", "strongly supported")],
        [],
        [],
    )
    assert row["agrees"] == "not in this tree" and row["check"] == ""


def test_count_agreement():
    main = [{"count": "losses", "median": "3", "low": "2", "high": "4"}]
    inside = [{"count": "losses", "median": "4", "low": "2", "high": "5"}]
    outside = [{"count": "losses", "median": "5", "low": "4", "high": "6"}]
    [yes] = nodes.agreement([], [], main, inside)
    [no] = nodes.agreement([], [], main, outside)
    assert (yes["kind"], yes["item"], yes["agrees"]) == ("count", "losses", "yes")
    assert no["agrees"] == "no" and no["main"] == "3 (2–4)" and no["check"] == "5 (4–6)"


def test_main_run_of_each_check():
    assert nodes.main_run("sting_astral") == "sting_main"
    assert nodes.main_run("chem_species") == "chem_main"


def write(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def test_cli_stacks_runs_and_writes_agreement(tmp_path):
    base = {"character": "sting", "tree": "concat", "tips": "full"}
    runs = [
        base | {"run": "sting_main", "root": "open"},
        base | {"run": "sting_root", "root": "functional"},
    ]
    write(tmp_path / "runs.tsv", runs)
    for run, p in [("sting_main", 0.97), ("sting_root", 0.99)]:
        d = tmp_path / run
        d.mkdir()
        write(d / "marginal.tsv", [probs("A,B", 0, 1 - p, p)])
        write(d / "map_share.tsv", [probs("A,B", 0, 1 - p, p)])
        write(d / "fits.tsv", [{"model": "ER", "k": "1", "lnL": "-1", "AIC": "4",
                                 "selected": "yes", "warning": ""}])  # fmt: skip
        write(d / "counts.tsv", [{"count": "losses", "median": "1", "low": "1", "high": "1"}])
    write(tmp_path / "branches.tsv", [BRANCHES[0] | {"trees": "concat", "n_taxa": "2"}])
    assert nodes.main(["--runs", str(tmp_path / "runs.tsv"), "--asr", str(tmp_path),
                       "--branches", str(tmp_path / "branches.tsv")]) == 0  # fmt: skip

    def read(name):
        with (tmp_path / name).open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    assert [r["run"] for r in read("fits.tsv")] == ["sting_main", "sting_root"]
    assert [r["run"] for r in read("counts.tsv")] == ["sting_main", "sting_root"]
    assert read("sting_main/nodes.tsv")[0]["branch"] == "B007"
    agreement = read("agreement.tsv")
    assert [(r["check"], r["kind"], r["agrees"]) for r in agreement] == [
        ("sting_root", "node", "yes"),
        ("sting_root", "count", "yes"),
    ]


def test_excluded_is_not_a_tested_count():
    main = [{"count": "excluded", "median": "0", "low": "0", "high": "2"}]
    check = [{"count": "excluded", "median": "2", "low": "1", "high": "6"}]
    [row] = nodes.agreement([], [], main, check)
    assert row["agrees"] == "not tested"
