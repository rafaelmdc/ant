"""Notung input and output (s08 notung.py)."""

import importlib.util
import re
import subprocess

import pytest

from tests.conftest import ROOT, has_env

S08 = ROOT / "scripts/s08_reconciliation"


def load(name):
    spec = importlib.util.spec_from_file_location(f"s08_{name}", S08 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


notung, branches = load("notung"), load("branches")
JAR = ROOT / "tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar"
SAFE = {c: f"g{i:03d}_S{i:02d}" for i, c in enumerate("abcde", 1)}

# Notung 2.9.1.5 --parsable output, shortened to the rows that are read.
PARSABLE = """3.5	1	0	0	2	5	9	7	3	2	true	n0	n0	90.0,100.0
Cost	nD	nCD	nT	nL	|L(G)|	|G|	|S|	h(G)	h(S)	isRoot	 root(G)	 root(S)

#D	Gene Node	L. Bound	U. Bound
#D	n8	n0	N/A

#LinS	Species	Losses
#L	n2	1

#S	Species	Dups	cDs	Trans_from	Trans_to	Losses
#S	n2	0	0	0	0	1
#S	C	0	0	0	0	0
#S	B	0	0	0	0	1
#S	A	0	0	0	0	0
#S	n1	0	0	0	0	0
#S	D	0	0	0	0	0
#S	n0	1	0	0	0	0

#R	SpeciesAtRoot
#R	n0
"""


def test_a_branch_needs_both_thresholds_to_be_strong():
    rooted = "(((a:1,b:1)80/95:1,c:1)79/100:1,(d:1,e:1)99/94:1);"
    text = notung.gene_newick(rooted, SAFE, 95, 80)
    assert "(g001_S01:1,g002_S02:1)100:1" in text


def test_a_branch_below_one_threshold_is_weak():
    inner = "((((a:1,b:1)99/94:1,c:1)99/99:1,d:1)99/99:1,e:1);"
    assert "(g001_S01:1,g002_S02:1)0:1" in notung.gene_newick(inner, SAFE, 95, 80)
    inner = inner.replace("99/94", "79/100")
    assert "(g001_S01:1,g002_S02:1)0:1" in notung.gene_newick(inner, SAFE, 95, 80)


def test_the_root_edge_is_strong_whatever_its_support():
    rooted = "(((a:1,b:1)10/10:1,c:1)10/10:1,(d:1,e:1)10/10:1);"
    text = notung.gene_newick(rooted, SAFE, 95, 80)
    assert text.count(")100:") == 2 and text.count(")0:") == 1


def test_the_sister_of_a_root_leaf_is_strong_even_without_a_label():
    text = notung.gene_newick("(a:1,((b:1,c:1)10/10:1,(d:1,e:1)10/10:1):1);", SAFE, 95, 80)
    assert text.count(")100:") == 1 and text.count(")0:") == 2


def test_an_internal_branch_without_support_is_refused():
    with pytest.raises(ValueError, match="support"):
        notung.gene_newick("(a:1,((b:1,c:1):1,(d:1,e:1)99/99:1)99/99:1);", SAFE, 95, 80)


def test_parse_reads_events_per_species():
    found = notung.parse(PARSABLE)
    assert (found["cost"], found["duplications"], found["losses"]) == (3.5, 1, 2)
    assert found["root"] == "n0" and found["dup"]["n0"] == 1
    assert {k for k, v in found["loss"].items() if v} == {"n2", "B"}


def test_parse_rejects_counts_that_do_not_add_up():
    with pytest.raises(ValueError):
        notung.parse(PARSABLE.replace("#S\tB\t0\t0\t0\t0\t1", "#S\tB\t0\t0\t0\t0\t0"))


def test_parse_rejects_transfers_and_codivergences():
    with pytest.raises(ValueError):
        notung.parse(PARSABLE.replace("3.5\t1\t0\t0\t2", "3.5\t1\t0\t1\t2"))


def test_copies_follow_the_branches_from_the_root():
    parent = {"n0": None, "n1": "n0", "n2": "n0", "A": "n1", "B": "n1", "C": "n2", "D": "n2"}
    found = notung.copies(notung.parse(PARSABLE), parent)
    assert found == {"n0": 2, "n1": 2, "n2": 1, "A": 2, "B": 1, "C": 1, "D": 1}


def test_copies_are_zero_outside_the_root():
    parent = {"r": None, "n0": "r", "o": "r", "n1": "n0", "n2": "n0", "A": "n1", "B": "n1",
              "C": "n2", "D": "n2"}  # fmt: skip
    found = notung.copies(notung.parse(PARSABLE), parent)
    assert (found["r"], found["o"], found["n0"]) == (0, 0, 2)


def test_negative_copies_are_an_error():
    parent = {"n0": None, "n1": "n0", "n2": "n1", "B": "n2", "A": "n2"}
    with pytest.raises(ValueError):
        notung.copies({"root": "n0", "dup": {}, "loss": {"n2": 1, "B": 1}}, parent)


def test_histories_reads_how_many_optima_notung_found():
    assert notung.histories("|  12 optimal histories found, reporting up to 1000 of them.\n") == 12
    with pytest.raises(ValueError):
        notung.histories("nothing")


real = pytest.mark.skipif(not (JAR.is_file() and has_env("ant-phylo")), reason="needs Notung")


def run_notung(tmp_path, gene, mode, *extra):
    (tmp_path / "g.nwk").write_text(gene + "\n")
    subprocess.run(
        ["bash", "-c", 'source scripts/lib/common.sh && in_env ant-phylo java -jar "$@"', "x", JAR,
         "-g", tmp_path / "g.nwk", "-s", tmp_path / "s.nwk", f"--{mode}", "--speciestag",
         "postfix", "--edgeweights", "name", "--parsable", "--treeoutput", "newick", "--nolosses",
         "--outputdir", tmp_path / "out", *extra],
        cwd=ROOT, check=True, capture_output=True,
    )  # fmt: skip
    [table] = (tmp_path / "out").glob("*.parsable.txt")
    [tree] = [p for p in (tmp_path / "out").iterdir() if p.suffix != ".txt"]
    return notung.parse(table.read_text()), tree.read_text()


@real
def test_notung_counts_the_loss_in_a_species_without_copies(tmp_path):
    b = branches.Branches({"concat": "((A,B),(C,D));"})
    (tmp_path / "s.nwk").write_text(b.newick("concat") + "\n")
    names = [f"{s}__g__{n}" for s in "ABC" for n in (1, 2)]
    safe = branches.safe_copies(names, b)
    half = "((A__g__{0}:1,B__g__{0}:1)99/99:1,C__g__{0}:1)99/99:1"
    tree = f"({half.format(1)},{half.format(2)});"
    found, _ = run_notung(tmp_path, notung.gene_newick(tree, safe, 95, 80), "reconcile")
    parent = {b.branch(k): v for k, v in b.parent["concat"].items()}
    by_branch = {
        "root": b.branch(found["root"]),
        "dup": {b.branch(k): v for k, v in found["dup"].items()},
        "loss": {b.branch(k): v for k, v in found["loss"].items()},
    }
    copies = notung.copies(by_branch, parent)
    tips = {s: copies[b.id[frozenset(s)]] for s in "ABCD"}
    assert tips == {"A": 2, "B": 2, "C": 2, "D": 0}
    assert by_branch["loss"][b.id[frozenset("D")]] == 2


@real
def test_notung_moves_weak_branches_only(tmp_path):
    b = branches.Branches({"concat": "((A,B),(C,D));"})
    (tmp_path / "s.nwk").write_text(b.newick("concat") + "\n")
    names = [f"{s}__g__1" for s in "ABCD"] + ["A__g__2"]
    safe = branches.safe_copies(names, b)
    # (A1,C1) conflicts with the species tree; weak, so it may move. The root edge may not.
    tree = "(((A__g__1:1,C__g__1:1)10/10:1,B__g__1:1)10/10:1,(D__g__1:1,A__g__2:1)99/99:1);"
    _, moved = run_notung(tmp_path, notung.gene_newick(tree, safe, 95, 80), "rearrange",
                          "--threshold", "50")  # fmt: skip
    kept = notung.gene_newick(tree.replace("10/10", "99/99"), safe, 95, 80)
    (tmp_path / "out").rename(tmp_path / "first")
    _, same = run_notung(tmp_path, kept, "rearrange", "--threshold", "50")
    pair = {safe["A__g__1"], safe["C__g__1"]}

    def has_pair(text):
        found = re.findall(r"\(([^(),:]+)[^(),]*,([^(),:]+)[^(),]*\)", text)
        return pair in [set(x) for x in found]

    assert has_pair(same) and not has_pair(moved)
