"""End-to-end tests of scripts/s08_reconciliation/run.sh with stand-in IQ-TREE, Notung, GeneRax."""

import csv
import os
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

ANTS = ["GAGA-0001", "GAGA-0002", "NCBI-0003"]
OUTS = ["GCF_8.1", "GCF_9.1"]
SPECIES = "((GAGA-0001,(GAGA-0002,NCBI-0003)),(GCF_8.1,GCF_9.1));\n"


def copy(dataset):
    return f"{dataset}__{'refseq' if dataset.startswith('GCF') else 'gaga'}__p_{dataset[-1]}"


C = {d: copy(d) for d in ANTS + OUTS}
A1, A2, A3 = (f"{C[d]}:1" for d in ANTS)
O8, O9 = (f"{C[d]}:1" for d in OUTS)
TREES = {
    "ag5": f"(({O8},{A1})90/99:1,({O9},{A2})90/99:1,{A3[:-1]}9);\n",  # outgroup copies split
    "pla1": f"(({O8},{O9})90/99:9,({A2},{A3})90/99:1,{A1});\n",  # on one side, at the midpoint
}
CONSTRAINED = f"(({O8},{O9})90/99:1,({A2},{A3})90/99:1,{A1});\n"
REPORT = "Best-fit model according to BIC: GTR+F:pos1,HKY+F:pos2,TN+F:pos3\n"
AU_REPORT = """Tree      logL    deltaL  bp-RELL    p-KH     p-SH       c-ELW       p-AU
-------------------------------------------------------------------------
  1 -100.0       0   0.9 +  0.9 +      1 +   0.9 +     0.9 +
  2 -101.0     1.0   0.1 +  0.1 +   0.1 +   0.1 +   {p} +

"""
IQTREE = r"""#!/usr/bin/env bash
echo "iqtree2 $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do case "$1" in --prefix) prefix="$2" ;; esac; shift; done
cp "$FAKE_DIR/constrained.nwk" "$prefix.treefile"
cp "$FAKE_DIR/au.iqtree" "$prefix.iqtree"
"""
# Notung and GeneRax stand-ins: one duplication on the branch of all species, no losses, so every
# species gets two copies; the table is in each tool's own format, from the species tree given.
JAVA = r"""#!/usr/bin/env bash
echo "java $*" >> "$FAKE_CALLS"
exec python3 "$FAKE_DIR/notung.py" "$@"
"""
NOTUNG = r"""import re, sys
from pathlib import Path
a = sys.argv[1:]
get = lambda f: a[a.index(f) + 1]
mode = "rearrange" if "--rearrange" in a else "reconcile"
species = Path(get("-s")).read_text()
labels = re.findall(r"[SB]\d+", species)
gene = Path(get("-g"))
out = Path(get("--outputdir")); out.mkdir(parents=True, exist_ok=True)
stem = out / (gene.name + (".rearrange.0" if mode == "rearrange" else ".reconciled"))
stem.write_text(gene.read_text())
root = labels[-1]
table = "1.5\t1\t0\t0\t0\t5\n"
table += "".join(f"#S\t{x}\t{int(x == root)}\t0\t0\t0\t0\n" for x in labels)
Path(str(stem) + ".parsable.txt").write_text(table + f"#R\t{root}\n")
if mode == "rearrange":
    print(f"|  {HIST} optimal histories found, reporting up to 1000 of them.")
"""
GENERAX = r"""#!/usr/bin/env bash
echo "generax $*" >> "$FAKE_CALLS"
exec python3 "$FAKE_DIR/generax.py" "$@"
"""
GENERAX_PY = r"""import re, sys
from pathlib import Path
a = sys.argv[1:]
get = lambda f: a[a.index(f) + 1]
fam = re.search(r"^- (\S+)", Path(get("-f")).read_text(), re.M)[1]
labels = re.findall(r"[SB]\d+", Path(get("-s")).read_text())
out = Path(get("-p"))
(out / "reconciliations").mkdir(parents=True); (out / f"results/{fam}").mkdir(parents=True)
rows = "".join(f"{x}, 2, {int(x == labels[-1])}, 0, 0, 1, 0\n" for x in labels)
head = "species_label, speciations, duplications, losses, transfers, presence, origination\n"
(out / f"reconciliations/{fam}_speciesEventCounts.txt").write_text(head + rows)
tree = re.search(r"starting_gene_tree = (\S+)", Path(get("-f")).read_text())[1]
(out / f"results/{fam}/geneTree.newick").write_text(Path(tree).read_text())
print("End of GeneRax execution")
"""


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in ("scripts/lib", "scripts/s03_homologs", "scripts/s04_alignment",
                 "scripts/s05_gene_trees", "scripts/s08_reconciliation"):  # fmt: skip
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    for part in ("config/params.toml", "config/au_hypotheses.tsv"):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / part, root / part)
    for part in ("envs/ant-phylo.linux-64.lock.txt", "envs/ant-generax.linux-64.lock.txt",
                 "tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar"):  # fmt: skip
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        (root / part).write_text("stand-in\n")
    manifest = root / "data/inventory/download_manifest.tsv"
    manifest.parent.mkdir(parents=True)
    rows = [f"{d}\tX x\tXinae\tant\tGAGA study annotation" for d in ANTS]
    rows += [f"{d}\tO o\tVespinae\toutgroup\tNCBI RefSeq" for d in OUTS]
    manifest.write_text("dataset_id\tspecies\tsubfamily\trole\tsource\n" + "\n".join(rows) + "\n")
    queue = root / "docs/reports/s03_homologs/tables/step9_queue.tsv"
    queue.parent.mkdir(parents=True)
    queue.write_text("dataset_id\tsource\tfamily\treason\titem\tdetail\n"
                     "GAGA-0001\tgaga\tag5\tabsent\t\t\n")  # fmt: skip
    s07 = root / "results/s07_species_tree"
    (s07 / "rooted").mkdir(parents=True)
    for name in ("concat", "astral"):
        (s07 / "rooted" / f"{name}.tre").write_text(SPECIES)
    (s07 / "taxa.tsv").write_text("\n".join(
        ["dataset_id\tspecies\tsubfamily\trole"]
        + [f"{d}\tX {d[-1]}\tXinae\tant" for d in ANTS]
        + [f"{d}\tO {d[-3]}\tVespinae\toutgroup" for d in OUTS]) + "\n")  # fmt: skip
    for family, tree in TREES.items():
        d = root / "results/s06_codon_signal" / family
        d.mkdir(parents=True)
        (d / "ml_nt.treefile").write_text(tree)
        (d / "ml_nt.iqtree").write_text(REPORT)
        (d / "codon_gappyout.fna").write_text("".join(f">{c}\nATGATG\n" for c in C.values()))
    envs, fake = tmp_path / "envs", tmp_path / "fake"
    fake.mkdir()
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    for path, text in {"ant-phylo/bin/iqtree2": IQTREE, "ant-phylo/bin/java": JAVA,
                       "ant-generax/bin/generax": GENERAX}.items():  # fmt: skip
        tool = envs / path
        tool.parent.mkdir(parents=True, exist_ok=True)
        tool.write_text(text)
        tool.chmod(0o755)
    (fake / "constrained.nwk").write_text(CONSTRAINED)
    (fake / "notung.py").write_text(NOTUNG.replace("{HIST}", "1"))
    (fake / "generax.py").write_text(GENERAX_PY)
    (fake / "au.iqtree").write_text(AU_REPORT.format(p="0.3"))
    return root


def run(repo, tmp_path):
    out, interim = repo / "results/s08_reconciliation", repo / "data/interim/s08_reconciliation"
    for path in (out, interim):
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    (tmp_path / "run0").mkdir(exist_ok=True)
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s08_reconciliation", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(tmp_path / "run0"), FAKE_CALLS=str(tmp_path / "calls.txt"),
               FAKE_DIR=str(tmp_path / "fake"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s08_reconciliation/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def calls(tmp_path, tool):
    return [c for c in (tmp_path / "calls.txt").read_text().splitlines() if c.split()[0] == tool]


def table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def roots_of(repo, family):
    return {r["root"] for r in table(repo / f"results/s08_reconciliation/{family}/roots.tsv")}


def test_every_table_is_written_in_real_names(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    out = repo / "results/s08_reconciliation"
    for name in ("branches", "events", "robust", "copy_numbers", "totals", "losses_to_verify"):
        assert (out / f"{name}.tsv").is_file(), name
    for path in out.rglob("*"):
        if path.is_file():
            text = path.read_text()
            assert "g001_" not in text and "S01" not in text, path
    assert C["GAGA-0001"] in (out / "ag5/generax_concat.nwk").read_text()


def test_iqtree_runs_only_where_the_outgroup_is_split(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    search, test = calls(tmp_path, "iqtree2")
    assert "ag5" in search and "-g " in search and "-B 1000" in search and "-alrt 1000" in search
    assert "-z " in test and "-au" in test and "-zb 10000" in test and "ag5" in test
    assert roots_of(repo, "ag5") == {"midpoint", "outgroup_constrained"}
    assert roots_of(repo, "pla1") == {"outgroup"}


def test_a_rejected_constraint_gives_no_constrained_root(repo, tmp_path):
    (tmp_path / "fake/au.iqtree").write_text(AU_REPORT.format(p="0.01"))
    assert run(repo, tmp_path).returncode == 0
    assert roots_of(repo, "ag5") == {"midpoint"}
    [row] = table(repo / "results/s08_reconciliation/ag5/roots.tsv")
    assert row["p_au"] == "0.01" and "rejected" in row["reason"]


def test_both_tools_get_the_agreed_settings(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    generax = calls(tmp_path, "generax")
    assert len(generax) == 4  # families x species trees
    assert all("-r UndatedDL" in c and "--seed 20261117" in c and "--max-spr-radius 5" in c
               and "--geneSearchStrategy SPR" in c for c in generax)  # fmt: skip
    notung = calls(tmp_path, "java")
    assert len(notung) == 3 * 2 * 2  # roots x species trees x modes
    assert all("--speciestag postfix" in c and "--costdup 1.5" in c and "--costloss 1.0" in c
               for c in notung)  # fmt: skip
    moved = [c for c in notung if "--rearrange" in c]
    assert len(moved) == 6 and all("--threshold 50" in c and "--edgeweights name" in c
                                   and "--maxtrees 1000" in c for c in moved)  # fmt: skip


def test_every_analysis_has_a_row_per_branch(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    rows = table(repo / "results/s08_reconciliation/events.tsv")
    ag5 = [r for r in rows if r["family"] == "ag5"]
    branches = len(table(repo / "results/s08_reconciliation/branches.tsv"))
    assert branches == 9
    assert len(ag5) == branches * (2 * 2 * 2 + 2)  # Notung roots x trees x modes, GeneRax trees
    robust = table(repo / "results/s08_reconciliation/robust.tsv")
    assert [r["robust"] for r in robust if r["family"] == "ag5"] == ["1"]


def test_more_optima_than_are_kept_stops_the_step(repo, tmp_path):
    (tmp_path / "fake/notung.py").write_text(NOTUNG.replace("{HIST}", "1001"))
    result = run(repo, tmp_path)
    assert result.returncode != 0 and "1001" in result.stderr


def test_a_discarded_generax_family_stops_the_step(repo, tmp_path):
    text = GENERAX_PY.replace("End of GeneRax execution", "Error in family ag5: bad")
    (tmp_path / "fake/generax.py").write_text(text)
    result = run(repo, tmp_path)
    assert result.returncode != 0 and "GeneRax discarded" in result.stderr


def test_a_crash_of_generax_names_the_family_and_the_tree(repo, tmp_path):
    (tmp_path / "fake/generax.py").write_text("import sys; print('segfault'); sys.exit(134)\n")
    result = run(repo, tmp_path)
    assert result.returncode != 0
    assert "GeneRax failed on ag5 (concat)" in result.stderr
