"""End-to-end tests of scripts/s09_loss_verification/run.sh with stand-in BLAST and miniprot."""

import csv
import gzip
import hashlib
import os
import shutil
import subprocess
import sys

import pytest

from tests.conftest import ROOT

A, B, W = "GAGA-0001", "GAGA-0002", "GCF_000000009.1"
SPECIES = f"(({A},{B}),{W});\n"
COPY = {A: f"{A}__gaga__g1_i1", W: f"{W}__refseq__XP_9.1"}
GENOME = {A: "ACGT" * 5000, B: "ACGT" * 4000, W: "ACGT" * 3000}
# Where each genome's stand-in tblastn and miniprot find loci: (start, end, frameshifts).
LOCI = {A: [(1001, 1300, 0), (9001, 9300, 0)], B: [(5001, 5300, 0)], W: [(2001, 2300, 0)]}

TBLASTN = r"""#!/usr/bin/env bash
echo "tblastn $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do case "$1" in -db) db="$2" ;; -out) out="$2" ;; esac; shift; done
cat "$FAKE_DIR/$(cat "$db.name").tblastn" > "${out:-/dev/stdout}"
"""
MAKEBLASTDB = r"""#!/usr/bin/env bash
echo "makeblastdb $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do case "$1" in -in) in="$2" ;; -out) out="$2" ;; esac; shift; done
head -1 "$in" | sed 's/^>//' > "$out.name"
"""
MINIPROT = r"""#!/usr/bin/env bash
echo "miniprot $*" >> "$FAKE_CALLS"
exec python3 "$FAKE_DIR/miniprot.py" "$@"
"""
MINIPROT_PY = r"""import os, sys
from pathlib import Path
regions, query = [a for a in sys.argv[1:] if a.endswith(".fa") or a.endswith(".faa")][:2]
regs = [l[1:].strip() for l in Path(regions).read_text().splitlines() if l.startswith(">")]
first = Path(query).read_text().split(">")[1].split()[0]
spec = Path(os.environ["FAKE_DIR"], "regions.tsv").read_text().splitlines()
table = Path(regions).with_name("regions.tsv").read_text().splitlines()[1:]
for line in table:
    name, scaffold, start, end = line.split("\t")
    for s in spec:
        sc, a, b, fs = s.split("\t")
        if sc != scaffold or not int(start) <= int(a) <= int(end):
            continue
        x, y = int(a) - int(start) + 1, int(b) - int(start) + 1
        print(f"##PAF\t{first}\t100\t0\t100\t+\t{name}\t9\t{x-1}\t{y}\t9\t9\t0\tAS:i:500\tms:i:1"
              f"\tnp:i:1\tfs:i:{fs}\tst:i:0")
        print(f"##STA\tM{sc.replace('_', '')}{a}K")
        print(f"{name}\tminiprot\tmRNA\t{x}\t{y}\t500\t+\t.\tID=M;Target={first} 1 100")
        print(f"{name}\tminiprot\tCDS\t{x}\t{y}\t500\t+\t0\tParent=M;Target={first} 1 100")
"""
BLASTP = r"""#!/usr/bin/env bash
echo "blastp $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do case "$1" in -query) q="$2" ;; -out) out="$2" ;; esac; shift; done
grep '>' "$q" | sed 's/>//' | while read -r name; do
  printf '%s\t%s\t%s\n' "$name" "$(cat "$FAKE_DIR/best")" 200
done > "${out:-/dev/stdout}"
"""


def gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(text.encode()))


def tsv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\t".join(fields) + "\n" + "".join(
        "\t".join(str(v) for v in r) + "\n" for r in rows))  # fmt: skip


def table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def step8(root):
    r8 = root / "docs/reports/s08_reconciliation"
    r7 = root / "docs/reports/s07_species_tree/trees"
    r7.mkdir(parents=True)
    for t in ("concat", "astral"):
        (r7 / f"{t}_rooted.tre").write_text(SPECIES)
    clades = {"B001": [A], "B002": [B], "B003": [W], "B004": [A, B], "B005": [A, B, W]}
    tsv(
        r8 / "tables/branches.tsv",
        ["branch", "label", "trees", "n_taxa", "members"],
        [[b, b, "concat,astral", len(m), ",".join(sorted(m))] for b, m in clades.items()],
    )
    (r8 / "trees").mkdir()
    trees = {"ag5": f"({COPY[A]},{COPY[W]});\n", "pla1": ""}
    events = []
    for family in ("ag5", "pla1"):
        for tree in ("concat", "astral"):
            for method, mode, root_name in (("notung", "rearranged", "midpoint"),
                                            ("generax", "joint", "own")):  # fmt: skip
                name = (f"notung_rearranged_{tree}_midpoint" if method == "notung"
                        else f"generax_{tree}")  # fmt: skip
                text = (
                    trees["ag5"]
                    if family == "ag5"
                    else f"(({A}__gaga__p1,{B}__gaga__p2),{W}__refseq__p9);\n"
                )
                (r8 / f"trees/{family}_{name}.nwk").write_text(text)
                events += [[family, method, mode, tree, root_name, 0, b, 0,
                            int(family == "ag5" and b == "B002"), 1] for b in clades]  # fmt: skip
    tsv(
        r8 / "tables/events.tsv",
        [
            "family",
            "method",
            "mode",
            "species_tree",
            "root",
            "optimum",
            "branch",
            "duplications",
            "losses",
            "copies",
        ],
        events,
    )
    tsv(r8 / "tables/robust.tsv", ["family", "event", "branch", "robust", "max", "depends_on"],
        [["ag5", "losses", "B002", 1, 1, ""]])  # fmt: skip
    tsv(r8 / "tables/losses_to_verify.tsv",
        ["family", "branch", "dataset_id", "species", "robust_losses", "max_losses", "depends_on",
         "in_step3_queue"], [["ag5", "B002", B, "B b", 1, 1, "", "yes"]])  # fmt: skip


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo"
    ignore = shutil.ignore_patterns("__pycache__")
    for part in ("scripts/lib", "scripts/s01_download", "scripts/s02_busco_qc",
                 "scripts/s03_homologs", "scripts/s09_loss_verification"):  # fmt: skip
        shutil.copytree(ROOT / part, root / part, ignore=ignore)
    for part in ("config/params.toml", "envs/ant-phylo.linux-64.lock.txt"):
        (root / part).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / part, root / part)
    fields = ["dataset_id", "species", "subfamily", "role", "source", "assembly_accession"]
    tsv(root / "data/inventory/download_manifest.tsv", fields,
        [[A, "A a", "Xinae", "ant", "GAGA study annotation (ERDA)", ""],
         [B, "B b", "Xinae", "ant", "GAGA study annotation (ERDA)", ""],
         [W, "W w", "Vespinae", "outgroup", "NCBI RefSeq", W]])  # fmt: skip
    raw, sums = root / "data/raw", []
    for d in (A, B):
        stem = raw / f"gaga/{d}/{d}/{d}_x"
        gz(stem.with_name(f"{d}_x.softMasked.fasta.gz"), f">{d}\n{GENOME[d]}\n")
        gene = ("s\tmRNA\t1001\t1300\t.\t+\t.\tID=g1_i1;Parent=g1\n"
                "s\tCDS\t1001\t1300\t.\t+\t0\tParent=g1_i1\n") if d == A else ""  # fmt: skip
        gff = "".join(f"{d}\tx\t{line[2:]}\n" for line in gene.splitlines())
        gz(stem.with_name(f"{d}_x_addreannot_v3fixed.gff3.gz"), gff)
        gz(
            stem.with_name(f"{d}_x_addreannot.pep.fasta.gz"),
            ">g1_i1\nMKL\n" if d == A else ">z\nM\n",
        )
    gz(raw / f"refseq/{W}/{W}_T_genomic.fna.gz", f">{W}\n{GENOME[W]}\n")
    gz(raw / f"refseq/{W}/{W}_T_genomic.gff.gz",
       f"{W}\tG\tCDS\t2001\t2300\t.\t+\t0\tDbxref=GeneID:9,Genbank:XP_9.1\n")  # fmt: skip
    gz(raw / f"refseq/{W}/{W}_T_protein.faa.gz", ">XP_9.1 x\nMKL\n")
    for p in sorted(raw.rglob("*.gz")):
        sums.append(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root)}")
    (root / "data/checksums").mkdir(parents=True)
    (root / "data/checksums/raw.sha256").write_text("\n".join(sums) + "\n")
    s03 = root / "results/s03_homologs"
    cand = ["dataset_id", "source", "protein", "gene", "status"]
    rows = [[A, "gaga", "g1_i1", "g1", "included"], [W, "refseq", "XP_9.1", "GeneID:9", "included"]]
    tsv(s03 / "ag5/candidates.tsv", cand, rows)
    tsv(s03 / "pla1/candidates.tsv", cand, [])
    (s03 / "ag5/ag5.faa").write_text(f">{COPY[A]}\nMKL\n>{COPY[W]}\nMKL\n")
    (s03 / "pla1/pla1.faa").write_text(f">{A}__gaga__p1\nMML\n")
    tsv(s03 / "annotation_comparison.tsv", ["dataset_id", "family", "shared_assembly"], [])
    tsv(s03 / "locus_comparison.tsv", ["dataset_id", "family", "gaga_genes", "refseq_genes",
                                       "class"], [])  # fmt: skip
    tsv(s03 / "step9_queue.tsv", ["dataset_id", "source", "family", "reason", "item", "detail"],
        [[B, "gaga", "ag5", "absent", "", ""]])  # fmt: skip
    tsv(s03 / "copy_number.tsv", ["dataset_id", "source", "role", "species", "family", "members",
                                  "busco_complete", "busco_below_threshold"],
        [[A, "gaga", "ant", "A a", "ag5", 1, 97.0, "no"],
         [B, "gaga", "ant", "B b", "ag5", 0, 88.0, "yes"],
         [W, "refseq", "outgroup", "W w", "ag5", 1, 99.0, "no"]])  # fmt: skip
    (root / "data/references/anchors").mkdir(parents=True)
    for f in ("ag5", "pla1"):
        (root / f"data/references/anchors/{f}.faa").write_text(
            f">H1 family={f} role=out species=X\nMMM\n>P1 family={f} role=in species=Y\nMKK\n"
        )
        nt = root / f"results/s06_codon_signal/{f}/ml_nt.treefile"
        nt.parent.mkdir(parents=True)
        nt.write_text(f"({COPY[A]}:1,{COPY[W]}:1);\n")
    step8(root)
    envs, fake = tmp_path / "envs", tmp_path / "fake"
    fake.mkdir()
    (envs / "ant-py/bin").mkdir(parents=True)
    os.symlink(sys.executable, envs / "ant-py/bin/python")
    for name, text in (("tblastn", TBLASTN), ("makeblastdb", MAKEBLASTDB), ("blastp", BLASTP),
                       ("miniprot", MINIPROT)):  # fmt: skip
        tool = envs / f"ant-phylo/bin/{name}"
        tool.parent.mkdir(parents=True, exist_ok=True)
        tool.write_text(text)
        tool.chmod(0o755)
    (fake / "miniprot.py").write_text(MINIPROT_PY)
    (fake / "best").write_text(COPY[A])
    spec = []
    for d, loci in LOCI.items():
        (fake / f"{d}.tblastn").write_text("".join(
            f"{COPY[A]}\t{d}\t1\t100\t{a}\t{b}\t1e-30\t200\n" for a, b, _ in loci))  # fmt: skip
        spec += [f"{d}\t{a}\t{b}\t{fs}" for a, b, fs in loci]
    (fake / "regions.tsv").write_text("\n".join(spec) + "\n")
    return root


def run(repo, tmp_path, n=0):
    out, interim = (
        repo / "results/s09_loss_verification",
        repo / "data/interim/s09_loss_verification",
    )
    for path in (out, interim):
        shutil.rmtree(path, ignore_errors=True)
        path.mkdir(parents=True)
    run_dir = tmp_path / f"run{n}"
    run_dir.mkdir(exist_ok=True)
    env = dict(os.environ, ANT_ROOT=str(repo), ANT_CONDA_ENVS=str(tmp_path / "envs"),
               STEP="s09_loss_verification", OUT_DIR=str(out), INTERIM_DIR=str(interim),
               RUN_DIR=str(run_dir), FAKE_CALLS=str(tmp_path / "calls.txt"),
               FAKE_DIR=str(tmp_path / "fake"))  # fmt: skip
    return subprocess.run(["bash", str(repo / "scripts/s09_loss_verification/run.sh")], cwd=repo,
                          env=env, capture_output=True, text=True)  # fmt: skip


def calls(tmp_path, tool):
    path = tmp_path / "calls.txt"
    lines = path.read_text().splitlines() if path.exists() else []
    return [c for c in lines if c.split()[0] == tool]


def out(repo, name):
    return table(repo / f"results/s09_loss_verification/{name}.tsv")


def test_every_table_is_written(repo, tmp_path):
    result = run(repo, tmp_path)
    assert result.returncode == 0, result.stderr
    for name in (
        "loci", "losses", "branch_verdicts", "surviving", "absences", "missed_copies",
        "merged_models", "comparison", "queue", "sensitivity", "sensitivity_rates", "positions",
        "clusters",
    ):  # fmt: skip
        assert (repo / f"results/s09_loss_verification/{name}.tsv").is_file(), name


def test_an_intact_unannotated_copy_refutes_the_loss(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    losses = out(repo, "losses")
    assert len(losses) == 4 and {r["verdict"] for r in losses} == {"refuted"}
    assert {r["statuses"] for r in losses} == {f"{B}=annotation_miss"}
    [branch] = out(repo, "branch_verdicts")
    assert (branch["robust"], branch["verified"], branch["refuted_max"]) == ("1", "0", "1")
    [absence] = out(repo, "absences")
    assert (absence["dataset_id"], absence["class"], absence["busco_complete"]) == (
        B, "annotation_miss", "88.0")  # fmt: skip
    [item] = out(repo, "queue")
    assert item["verdict"] == "annotation_miss"


def test_a_broken_copy_verifies_the_loss_as_a_pseudogene(repo, tmp_path):
    spec = tmp_path / "fake/regions.tsv"
    spec.write_text(spec.read_text().replace(f"{B}\t5001\t5300\t0", f"{B}\t5001\t5300\t1"))
    assert run(repo, tmp_path).returncode == 0
    assert {r["verdict"] for r in out(repo, "losses")} == {"verified"}
    [absence] = out(repo, "absences")
    assert absence["class"] == "pseudogene" and absence["defects"] == "1"


def test_missed_copies_are_the_intact_unannotated_family_loci(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    found = {(r["dataset_id"], r["start"], r["sample"]) for r in out(repo, "missed_copies")}
    assert found == {(A, "9001", "yes"), (B, "5001", "yes")}
    assert all(r["protein"] for r in out(repo, "missed_copies"))


def test_a_reject_as_best_hit_is_not_family(repo, tmp_path):
    (tmp_path / "fake/best").write_text("ANCHOR__H1")
    assert run(repo, tmp_path).returncode == 0
    assert out(repo, "missed_copies") == []
    assert {r["verdict"] for r in out(repo, "losses")} == {"verified"}


def test_the_control_leaves_out_own_queries(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    rows = {(r["dataset_id"], r["family"]): r for r in out(repo, "sensitivity")}
    # every stand-in model has the first query, A's own copy, so A's is not recovered
    assert rows[(A, "ag5")]["recovered"] == "0" and rows[(W, "ag5")]["recovered"] == "1"


def test_a_second_run_reuses_every_search(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    n = len(calls(tmp_path, "tblastn"))
    assert n == 3
    assert run(repo, tmp_path, 1).returncode == 0
    assert len(calls(tmp_path, "tblastn")) == n
    assert (tmp_path / "run1/cache_hits.tsv").read_text().count("search:") == 3


def test_changed_raw_data_stop_the_step_before_any_search(repo, tmp_path):
    genome = next((repo / "data/raw/gaga").rglob(f"{B}*softMasked.fasta.gz"))
    gz(genome, ">x\nA\n")
    result = run(repo, tmp_path)
    assert result.returncode != 0 and calls(tmp_path, "tblastn") == []


def test_a_failed_search_stops_the_step(repo, tmp_path):
    (tmp_path / f"fake/{B}.tblastn").unlink()
    assert run(repo, tmp_path).returncode != 0


def test_raw_data_are_declared_by_their_manifests(repo, tmp_path):
    assert run(repo, tmp_path).returncode == 0
    declared = (tmp_path / "run0/inputs.txt").read_text().split()
    assert "data/checksums/raw.sha256" in declared
    assert not any(d.startswith("data/raw") for d in declared)
