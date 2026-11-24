"""The numbers of the Step 5 report and its checks, against their committed tables."""

import re
from collections import Counter

import pytest

from tests.conftest import ROOT, agrees, md_table, number, report, says, tsv

TEXT = report("s05_gene_trees")
BASE = "docs/reports/s05_gene_trees/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}
VERSIONS = ("untrimmed", "gappyout", "automated1")


def table(family, name):
    return tsv(f"{BASE}tables/{family}/{name}.tsv")


def _iqtree(family, version):
    text = (ROOT / f"{BASE}trees/{family}/ml_{version}.iqtree").read_text()

    def find(pattern):
        return re.search(pattern, text)[1]

    return {
        "columns": find(r"with (\d+) amino-acid sites"),
        "informative": find(r"parsimony informative sites: (\d+)"),
        "model": find(r"Best-fit model according to BIC: (\S+)"),
        "logl": find(r"Log-likelihood of the tree: (-[\d.]+)"),
        "length": find(r"Total tree length \(sum of branch lengths\): ([\d.]+)"),
        "minutes": float(find(r"Total wall-clock time used: ([\d.]+)")) / 60,
    }


def test_ml_trees():
    shown = md_table(TEXT, "Family", "Alignment", "Columns")
    assert len(shown) == 6
    for family, version, columns, informative, model, logl, length, time in shown:
        r = _iqtree(FAMILIES[family], version.strip("`"))
        assert agrees(columns, r["columns"]) and agrees(informative, r["informative"])
        assert model == r["model"] and agrees(logl, r["logl"]), (family, version)
        assert agrees(length, r["length"]) and agrees(time, r["minutes"]), (family, version)


def test_robinson_foulds_distances():
    shown = {r[0]: r[1:] for r in md_table(TEXT, "Family", "untrimmed – `gappyout`")}
    for name, f in FAMILIES.items():
        for cell, r in zip(shown[name], table(f, "rf"), strict=True):
            distance, share = cell.rstrip(")").split(" (")
            assert int(distance) == int(r["rf"]) and agrees(share, r["rf_normalised"]), (name, r)
    spans = []
    for f in FAMILIES.values():
        v = [float(r["rf_normalised"]) for r in table(f, "rf")]
        spans.append(f"{min(v):.2f}–{max(v):.2f}")
    assert says(TEXT, f"is {spans[0]}, against {spans[1]} for PLA1") == []


@pytest.mark.parametrize("name", FAMILIES)
def test_alignment_sensitive_splits(name):
    f = FAMILIES[name]
    splits = table(f, "sensitive_splits")
    robust = {r["split"]: r for r in table(f, "robust_nodes")}
    sensitive = [r for r in splits if r["sensitive"] == "yes"]
    missing = Counter(r["missing_from"] for r in sensitive)
    [shown] = [
        r
        for r in md_table(TEXT, "Family", "`gappyout` splits", "Alignment-sensitive")
        if r[0] == name
    ]
    assert [int(x) for x in shown[1:]] == [
        len(splits),
        len(sensitive),
        missing["untrimmed"],
        missing["automated1"],
        missing["untrimmed,automated1"],
        sum(robust[r["split"]]["resolved"] == "yes" for r in sensitive),
        sum(robust[r["split"]]["robust"] == "yes" for r in sensitive),
    ]


@pytest.mark.parametrize("name", FAMILIES)
def test_support_across_methods(name):
    nodes = table(FAMILIES[name], "robust_nodes")
    [shown] = [
        r for r in md_table(TEXT, "Family", "`gappyout` splits", "Resolved in ML") if r[0] == name
    ]
    counts = [
        sum(r[c] == "yes" for r in nodes) for c in ("resolved", "in_bayes", "in_nj", "robust")
    ]
    assert [int(x) for x in shown[1:]] == [len(nodes), *counts]
    assert says(TEXT, f"{counts[3]} of {len(nodes)} {name} splits") == []
    for r in nodes:  # robust means resolved and in both other trees
        resolved = float(r["ufboot"] or 0) >= 95 and float(r["alrt"] or 0) >= 80
        assert (r["resolved"] == "yes") == resolved
        assert (r["robust"] == "yes") == (
            resolved and r["in_bayes"] == "yes" and r["in_nj"] == "yes"
        )


@pytest.mark.parametrize("name", FAMILIES)
def test_mrbayes(name):
    [r] = table(FAMILIES[name], "mrbayes_diagnostics")
    [shown] = [x for x in md_table(TEXT, "Family", "Generations") if x[0] == name]
    _, generations, stopped, _, asdsf, ess, psrf, converged = shown
    assert agrees(generations, r["generations"]) and stopped == r["stopped_by"]
    assert agrees(asdsf, r["asdsf"]) and agrees(ess, r["min_ess"]) and agrees(psrf, r["max_psrf"])
    assert converged == ("yes" if r["converged"] == "True" else "no")


@pytest.mark.parametrize("name", FAMILIES)
def test_robust_nodes_on_which_the_runs_disagree(name):
    rows = tsv(f"{BASE}checks/robust_agreement/{FAMILIES[name]}.tsv")
    above = sorted((r for r in rows if float(r["sd"]) > 0.01), key=lambda r: -float(r["sd"]))
    shown = [r for r in md_table(TEXT, "Family", "Clade", "Posterior (each run)") if r[0] == name]
    assert len(shown) == len(above)
    for (_, _, posterior, sd), r in zip(shown, above, strict=True):
        mean, span = posterior.rstrip(")").split(" (")
        low, high = span.split("–")
        assert agrees(sd, r["sd"]) and agrees(mean, r["pp"]), (name, posterior)
        assert agrees(low, r["min"]) and agrees(high, r["max"]), (name, posterior)
    agree = len(rows) - len(above)
    assert says(TEXT, f"{agree} of {len(rows)} for {name}") == []


def test_agreement_check():
    text = report("s05_gene_trees", "checks/robust_agreement.md")
    for name, f in FAMILIES.items():
        rows = tsv(f"{BASE}checks/robust_agreement/{f}.tsv")
        [shown] = [r for r in md_table(text, "Family", "Robust nodes") if r[0] == name]
        lows = [float(r["min"]) for r in rows]
        assert [int(x) for x in shown[1:5]] == [
            len(rows),
            sum(float(r["sd"]) <= 0.01 for r in rows),
            sum(x >= 1.0 for x in lows),
            sum(x >= 0.95 for x in lows),
        ], name
        assert agrees(shown[5], max(float(r["sd"]) for r in rows))
        assert agrees(shown[6], min(float(r["pp"]) for r in rows))
        by_support = tsv(f"{BASE}checks/robust_agreement/{f}_by_support.tsv")
        classes = [r for r in md_table(text, "Family", "Posterior class") if r[0] == name]
        for cells, r in zip(classes, by_support, strict=True):
            assert agrees(cells[2], r["splits"]) and agrees(cells[3], r["mean_sd"])
            assert agrees(cells[4], r["max_sd"])


@pytest.mark.parametrize("name", FAMILIES)
def test_au_tests(name):
    rows = {r["hypothesis"]: r for r in table(FAMILIES[name], "au")}
    shown = [r for r in md_table(TEXT, "Family", "Tree", "Log-likelihood") if r[0] == name]
    assert len(shown) == len(rows)
    keys = {
        "ML": "ml",
        "all ant copies one clade": "ant_copies_monophyletic",
        "Sol i 3 lineage one clade (12 copies)": "sol_i_3_lineage_monophyletic",
        "Ves v 1 model in the Sol i 1 lineage (72 copies)": "ves_v_1_in_sol_i_1_lineage",
    }
    for _, tree, logl, p, rejected in shown:
        tree = tree.strip("*")
        key = keys.get(tree) or tree.split()[0].lower() + "_monophyletic"
        r = rows[key]
        assert agrees(logl, r["logl"]), (name, tree)
        if "10⁻³⁸" in p:
            assert 2.5e-38 <= float(r["p_au"]) < 3.5e-38
        else:
            assert agrees(p, r["p_au"]), (name, tree)
        assert rejected.strip("*") == {"": "", "yes": "yes", "no": "no"}[r["rejected"]], (
            name,
            tree,
        )


def test_hypotheses_and_costs():
    other = (
        "ml",
        "ant_copies_monophyletic",
        "sol_i_3_lineage_monophyletic",
        "ves_v_1_in_sol_i_1_lineage",
    )
    logl = {
        (f, r["hypothesis"]): float(r["logl"]) for f in FAMILIES.values() for r in table(f, "au")
    }
    subfamily = [
        r for f in FAMILIES.values() for r in table(f, "au") if r["hypothesis"] not in other
    ]
    assert [r["hypothesis"] for r in subfamily if r["rejected"] == "yes"] == [
        "dorylinae_monophyletic"
    ]
    assert (
        says(
            TEXT,
            f"Of the {len(subfamily)} subfamily hypotheses",
            f"Only one of {len(subfamily)} subfamily hypotheses is rejected",
        )
        == []
    )
    ag5 = len(table("ag5", "au")) - 1
    assert says(TEXT, f"Ag5's seven hypotheses (0.05/{ag5} = {0.05 / ag5:.3f})") == [] and ag5 == 7
    for shown, f, hypothesis, phrase in (
        ("53.8", "ag5", "sol_i_3_lineage_monophyletic", "costs 53.8 log-likelihood units"),
        ("114.7", "pla1", "ves_v_1_in_sol_i_1_lineage", "it costs 114.7 log-likelihood units"),
        ("97.6", "ag5", "dorylinae_monophyletic", "costs 97.6 log-likelihood units"),
        ("5.0", "pla1", "myrmicinae_monophyletic", "costs 5.0 units"),
        ("-3.4", "pla1", "ant_copies_monophyletic", "3.4 log-likelihood units better"),
    ):
        assert agrees(shown, logl[(f, "ml")] - logl[(f, hypothesis)]), hypothesis
        assert says(TEXT, phrase) == []


def test_rooting_and_outgroups():
    for family, species, copies, own, nearest in md_table(TEXT, "Family", "Species", "Copies"):
        [r] = [
            x
            for x in table(FAMILIES[family], "outgroup_placement")
            if x["species"] == species.strip("*")
        ]
        assert int(copies) == int(r["copies"])
        if r["own_clade"] == "yes":
            assert own == f"yes ({r['own_support']})"
        assert r["nearest_support"] in nearest, (family, species)


def test_annotation_sources():
    roles = {
        (r["dataset_id"], "gaga" if r["source"].startswith("GAGA") else "refseq"): r["role"]
        for r in tsv("data/inventory/download_manifest.tsv")
    }
    for name, *cells in md_table(TEXT, "Family", "Ant copies, GAGA annotations"):
        faa = ROOT / f"docs/reports/s03_homologs/gene_sets/{FAMILIES[name]}/{FAMILIES[name]}.faa"
        count = Counter()
        for line in faa.read_text().splitlines():
            if line.startswith(">"):
                dataset, source, _ = line[1:].split("__", 2)
                role = roles[(dataset, source)]
                count["out" if role == "outgroup" else source] += 1
        assert [int(c) for c in cells] == [count["gaga"], count["refseq"], count["out"]], name


def test_run_checks():
    rows = tsv(BASE + "checks/run_checks.tsv")
    failed = sum(r["pass"] == "no" for r in rows)
    assert (
        says(
            TEXT,
            f"{len(rows) - failed} of {len(rows)} checks pass or only report. The {failed} "
            "failures",
        )
        == []
    )


def test_mrbayes_pilot():
    text = report("s05_gene_trees", "checks/mrbayes_pilot.md")
    rows = {
        (r["family"], r["stage"]): float(r["seconds"])
        for r in tsv(BASE + "checks/mrbayes_pilot/pilot.tsv")
    }
    shown = {r[0]: r[1:] for r in md_table(text, "", "Ag5", "PLA1")}
    for label, stage in (("MAFFT L-INS-i", "mafft_linsi"), ("IQ-TREE on `gappyout`", "iqtree")):
        for cell, f in zip(shown[label], FAMILIES.values(), strict=True):
            assert agrees(cell, rows[(f, stage)]), (label, f)
    # MrBayes's own time, which the caps rest on; the stage's wall time is in pilot.tsv.
    for cell, rate, f in zip(
        shown["MrBayes, 50,000 generations (its own time)"],
        shown["Seconds per generation"],
        FAMILIES.values(),
        strict=True,
    ):
        assert 0 <= rows[(f, "mrbayes")] - number(cell) <= 2, f
        assert agrees(rate, number(cell) / rows[(f, "mrbayes_generations")]), f
    assert (rows[("ag5", "mrbayes")], rows[("pla1", "mrbayes")]) == (769, 1013)
    for cells in md_table(text, "Generations", "5,000"):
        f = FAMILIES[cells[0]]
        asdsf = {
            int(r["generation"]): r["asdsf"]
            for r in tsv(f"{BASE}checks/mrbayes_pilot/{f}_asdsf.tsv")
        }
        for cell, generation in zip(
            cells[1:], (5000, 10000, 20000, 30000, 40000, 50000), strict=True
        ):
            assert agrees(cell, asdsf[generation]), (f, generation)
    caps = [number(c) for c in shown["Generations in 3 h (cap, multiple of 5,000)"]]
    diagnostics = [table(f, "mrbayes_diagnostics")[0] for f in FAMILIES.values()]
    assert caps == [float(r["generations"]) for r in diagnostics] == [700000, 530000]
    ended = " and ".join(
        f"{float(r['asdsf']):.3f} ({n})" for r, n in zip(diagnostics, FAMILIES, strict=True)
    )
    assert says(text, f"both runs stopped at their caps, with ASDSF {ended}") == []
    assert says(text, "`pilot.tsv` has the stage's 769 and 1,013 s of wall time") == []
    walls = [rows[(f, "mrbayes")] for f in FAMILIES.values()]
    assert agrees("769", walls[0]) and agrees("1,013", walls[1])


@pytest.mark.parametrize("nth, name", list(enumerate(FAMILIES)))
def test_the_nodes_above_the_agreement_bar(nth, name):
    text = report("s05_gene_trees", "checks/robust_agreement.md")
    f = FAMILIES[name]
    support = {r["split"]: r for r in table(f, "robust_nodes")}
    above = [r for r in tsv(f"{BASE}checks/robust_agreement/{f}.tsv") if float(r["sd"]) > 0.01]
    above.sort(key=lambda r: -float(r["sd"]))
    shown = md_table(text, "Tips", "Species", "Annotations", nth=nth)
    species = {r["dataset_id"]: r["species"] for r in tsv("config/taxa_selection.tsv")}
    for (tips, names, sources, posterior, sd, *bars), r in zip(shown, above, strict=True):
        copies = [c.split("__") for c in r["split"].split(",")]
        assert int(tips) == len(copies)
        assert {"GAGA + RefSeq": {"gaga", "refseq"}, "GAGA": {"gaga"}}[sources] == {
            c[1] for c in copies
        }
        for taxon in {
            species[c[0]] for c in copies
        }:  # "four *Temnothorax* species": the genus only
            genus, epithet = taxon.split()[:2]
            assert genus in names or f"{genus[0]}. {epithet}" in names.replace("*", ""), taxon
        mean, (low, high) = (
            posterior.split(" (")[0],
            posterior.rstrip(")").split(" (")[1].split("–"),
        )
        assert agrees(mean, r["pp"]) and agrees(low, r["min"]) and agrees(high, r["max"]), names
        node = support[r["split"]]
        for cell, column in zip(bars, ("ufboot", "alrt", "nj_bootstrap"), strict=True):
            assert agrees(cell, node[column]), (names, column)
        assert agrees(sd, r["sd"]), names


def test_the_venom_hypotheses_of_the_script_readme():
    clades = {
        r["hypothesis"]: tsv(r["clade"].partition("=")[2])
        for r in tsv("config/au_hypotheses.tsv")
        if r["clade"].startswith("clade_file=")
    }
    sizes = {h: len(rows) for h, rows in clades.items()}
    assert sizes == {"sol_i_3_lineage_monophyletic": 12, "ves_v_1_in_sol_i_1_lineage": 72}
    wasps = [r for r in clades["ves_v_1_in_sol_i_1_lineage"] if r["species"].startswith("Vespula")]
    assert len(wasps) == 1
    text = (ROOT / "scripts/s05_gene_trees/README.md").read_text()
    assert (
        says(
            text,
            "for Ag5, the 12 copies of the Sol i 3 lineage form one clade",
            "for PLA1, the Ves v 1 model joins the 71 ant copies of the Sol i 1 lineage",
        )
        == []
    )


def test_the_doryline_copies_in_the_genomes():
    dorylines = {
        r["dataset_id"]: r["species"]
        for r in tsv("config/taxa_selection.tsv")
        if r["subfamily"] == "Dorylinae"
    }
    loci = [
        r
        for r in tsv("docs/reports/s09_loss_verification/tables/loci.tsv")
        if r["dataset_id"] in dorylines
        and r["family"] == "ag5"
        and r["source"] == "gaga"
        and r["annotation"] == "member"
    ]
    broken = [r for r in loci if r["status"] != "intact"]
    assert [(r["genes"], r["stops"], r["refseq_label"]) for r in broken] == [
        ("Obir_g02315", "2", "pseudogene")
    ]
    tree = (ROOT / f"{BASE}trees/ag5/ml_gappyout.treefile").read_text()
    assert re.search(
        r"\(NCBI-0001__gaga__Obir_g02315_i2:[\d.]+,NCBI-0001__gaga__Obir_g02317_i1:", tree
    )
    lineages = (  # the two Ag5 lineages of the report
        {"Csul_g00372", "Dori_g10008", "Obir_g02318"},
        {"Csul_g00373", "Csul_g00374", "Dori_g10009", "Obir_g02317"},
    )
    whole = {r["genes"] for r in loci if r["status"] == "intact"}
    for lineage in lineages:
        assert {g[:4] for g in lineage & whole} == {"Csul", "Dori", "Obir"}
    assert (
        says(
            TEXT,
            "sister to another O. biroi copy, so both lineages keep an intact copy in all three",
        )
        == []
    )
    intact = Counter(dorylines[r["dataset_id"]] for r in loci if r["status"] == "intact")
    assert len(dorylines) == 3 and min(intact.values()) >= 2
    assert (
        says(
            TEXT,
            "an intact locus on every annotated doryline copy except one of the three of "
            "O. biroi (Obir_g02315): its locus has two in-frame stops, and RefSeq labels the "
            "gene a pseudogene",
        )
        == []
    )


def test_the_genera_of_the_sol_i_3_lineage():
    rows = tsv("config/au_clades/sol_i_3_lineage_monophyletic.tsv")
    genera = {r["species"].split()[0] for r in rows}
    assert len(genera) == 6 and says(TEXT, "and six genera kept it") == []
    bullet = TEXT[TEXT.index("A separate myrmicine Sol i 3 lineage") :].split("\n- ")[0]
    assert [g for g in genera if g not in bullet] == []


def test_the_roots():
    ag5, pla1 = (table(f, "rooting")[0] for f in FAMILIES.values())
    assert (ag5["outgroup_is_one_side"], pla1["outgroup_is_one_side"]) == ("False", "True")
    assert "midpoint" in ag5["roots"] and "outgroup" not in ag5["roots"].split(",")
