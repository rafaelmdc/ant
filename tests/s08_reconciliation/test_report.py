"""The numbers of the Step 8 report and its checks, against their committed tables."""

from collections import Counter, defaultdict

from tests.conftest import leptanilla_loci, md_table, report, says, tsv

TEXT = report("s08_reconciliation")
TABLES = "docs/reports/s08_reconciliation/tables/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}
TREES = {"concatenated": "concat", "ASTRAL": "astral"}
ROOTS = {"midpoint": "midpoint", "ant clade": "outgroup_constrained", "outgroup": "outgroup"}
ROBUST = tsv(TABLES + "robust.tsv")
BRANCHES = {r["branch"]: r for r in tsv(TABLES + "branches.tsv")}
TOTALS = tsv(TABLES + "totals.tsv")
EVENTS = tsv(TABLES + "events.tsv")
TIPS = {b for b, r in BRANCHES.items() if r["n_taxa"] == "1"}


def robust(family, event, column="robust"):
    return {
        r["branch"]: int(r[column])
        for r in ROBUST
        if (r["family"], r["event"]) == (family, event) and int(r[column])
    }


def span(values):
    low, high = min(values), max(values)
    return str(low) if low == high else f"{low}–{high}"


def total(family, method, mode, column):
    return [
        int(r[column])
        for r in TOTALS
        if (r["family"], r["method"], r["mode"]) == (family, method, mode)
    ]


def test_robust_counts():
    counts = {
        (f, e): sum(robust(f, e).values())
        for f in ("ag5", "pla1")
        for e in ("duplications", "losses")
    }
    tips = {k: sum(n for b, n in robust(*k).items() if b in TIPS) for k in counts}
    a, p = ((counts[(f, "duplications")], counts[(f, "losses")]) for f in ("ag5", "pla1"))
    assert (
        says(
            TEXT,
            f"Ag5 has {a[0]} robust duplications and {a[1]} robust losses; PLA1 has {p[0]} "
            f"and {p[1]}",
            f"{tips[('ag5', 'duplications')]} of the {a[0]} in Ag5 and "
            f"{tips[('pla1', 'duplications')]} of the {p[0]} in PLA1",
            f"The other {tips[('ag5', 'losses')]} are on terminal branches",
            f"The other {tips[('pla1', 'losses')]} are on terminal branches",
        )
        == []
    )


def test_raw_against_rearranged():
    rows = {
        (r["family"], r["root"], r["species_tree"]): r for r in tsv(TABLES + "rearrangement.tsv")
    }
    shown = md_table(TEXT, "Family", "Root", "Species tree")
    assert len(shown) == len(rows) == 6
    for family, root, tree, duplications, losses in shown:
        r = rows[(FAMILIES[family], ROOTS[root], TREES[tree])]
        assert duplications == f"{r['duplications_raw']} → {r['duplications_rearranged']}"
        assert losses == f"{r['losses_raw']} → {r['losses_rearranged']}"
    for column, phrase in (
        ("duplications_removed_pct", "{} of the duplications"),
        ("losses_removed_pct", "{} of the losses"),
    ):
        v = [float(r[column]) for r in rows.values()]
        assert says(TEXT, phrase.format(f"{min(v):.0f}–{max(v):.0f}%")) == [], column


def test_notung_against_generax():
    g = {
        f: [span(total(f, "generax", "joint", c)) for c in ("duplications", "losses")]
        for f in ("ag5", "pla1")
    }
    n = {
        f: [span(total(f, "notung", "rearranged", c)) for c in ("duplications", "losses")]
        for f in ("ag5", "pla1")
    }
    assert (
        says(
            TEXT,
            f"GeneRax infers {g['ag5'][0]} duplications and {g['ag5'][1]} losses in Ag5, and "
            f"{g['pla1'][0]} and {g['pla1'][1]} in PLA1",
            f"close to Notung's ({n['ag5'][0]} and {n['pla1'][0]})",
            f"above Notung's in Ag5 ({n['ag5'][1]}) and below them in PLA1 ({n['pla1'][1]})",
        )
        == []
    )


def test_event_summary():
    rows = {(r["family"], r["event"]): r for r in tsv(TABLES + "event_summary.tsv")}
    for label, *cells in md_table(TEXT, "", "Robust events"):
        family, event = label.split()
        r = rows[(FAMILIES[family], event)]
        assert cells == [r[c] for c in ("robust", "branches", "all_agree", "sum_highest")], label
    assert (
        says(
            TEXT,
            *(
                f"all analyses agree on {rows[('ag5', 'losses')]['all_agree']} of "
                f"{rows[('ag5', 'losses')]['branches']} in Ag5 and "
                f"{rows[('pla1', 'losses')]['all_agree']} of "
                f"{rows[('pla1', 'losses')]['branches']} in PLA1 (duplications: "
                f"{rows[('ag5', 'duplications')]['all_agree']} of "
                f"{rows[('ag5', 'duplications')]['branches']} and "
                f"{rows[('pla1', 'duplications')]['all_agree']} of "
                f"{rows[('pla1', 'duplications')]['branches']})",
            ),
        )
        == []
    )


def test_the_two_species_trees():
    by = defaultdict(dict)
    for r in TOTALS:
        by[(r["family"], r["method"], r["mode"], r["root"])][r["species_tree"]] = r
    gap = {m: defaultdict(int) for m in ("raw", "other")}
    for (_, _, mode, _), pair in by.items():
        for c in ("duplications", "losses"):
            d = abs(int(pair["concat"][c]) - int(pair["astral"][c]))
            k = "raw" if mode == "raw" else "other"
            gap[k][c] = max(gap[k][c], d)
    assert max(gap["raw"]["duplications"], gap["other"]["duplications"]) == 1
    assert gap["raw"]["losses"] == 10 and gap["other"]["losses"] == 2
    assert (
        says(
            TEXT,
            "differ by at most one duplication, and by up to ten losses on the raw gene trees "
            "and two otherwise",
        )
        == []
    )
    alone = Counter(r["trees"] for r in BRANCHES.values())
    assert alone["concat"] == alone["astral"] == 4


def _at(branch, column, **where):
    return {
        int(r[column])
        for r in EVENTS
        if r["branch"] == branch
        and r["family"] == "ag5"
        and all(r[k] == v for k, v in where.items())
    }


def test_roots():
    rows = tsv(TABLES + "roots_ag5.tsv")
    assert {r["p_au"] for r in rows} == {"0.498"}
    logl = {r["hypothesis"]: float(r["logl"]) for r in tsv(TABLES + "au_ag5.tsv")}
    constrained = logl["ant_copies_monophyletic"]
    assert (
        says(
            TEXT,
            f"log-likelihood −{-constrained:,.1f} against −{-logl['ml']:,.1f}",
            f"{logl['ml'] - constrained:.1f} log-likelihood units worse",
        )
        == []
    )
    losses = {
        r: [
            int(t["losses"])
            for t in TOTALS
            if t["family"] == "ag5" and t["root"] == r and t["mode"] == "rearranged"
        ]
        for r in ("midpoint", "outgroup_constrained")
    }
    assert {
        a - b for a, b in zip(losses["midpoint"], losses["outgroup_constrained"], strict=True)
    } == {11}
    [stem] = [b for b, r in BRANCHES.items() if r["label"] == "Formicinae"]
    assert _at(stem, "losses", mode="rearranged", root="midpoint") == {4}
    assert _at(stem, "losses", mode="rearranged", root="outgroup_constrained") == {3}
    assert _at(stem, "losses", mode="joint") == {3} and _at(stem, "losses", mode="raw") == {8}
    [ants] = [b for b, r in BRANCHES.items() if r["label"] == "Formicidae"]
    assert _at(ants, "copies", mode="rearranged", root="outgroup_constrained") == {1}
    assert _at(ants, "copies", mode="rearranged", root="midpoint") == {2}
    assert _at(ants, "copies", mode="joint", species_tree="astral") == {1}
    assert _at(ants, "copies", mode="joint", species_tree="concat") == {2}


def label_counts(family, event, tips):
    return {
        BRANCHES[b]["label"]: n for b, n in robust(family, event).items() if (b in TIPS) == tips
    }


def test_where_the_robust_events_are():
    d = label_counts("ag5", "duplications", True)
    assert (d["Leptanilla sp."], d["Nasonia vitripennis"], d["Wasmannia auropunctata"]) == (
        12,
        5,
        4,
    )
    assert {s for s, n in d.items() if n == 3} == {
        "Myrmica rubra",
        "Tetramorium bicarinatum",
        "Stictoponera bicolor",
    }
    assert (
        len([n for n in d.values() if n < 3]) == 9
        and says(TEXT, "one or two in nine other species") == []
    )
    d = label_counts("pla1", "duplications", True)
    assert d["Vollenhovia emeryi"] == 4 and len([n for n in d.values() if n == 1]) == 7
    assert {s for s, n in d.items() if n == 2} == {
        "Polistes canadensis",
        "Lasius flavus s1",
        "Pheidole pallidula",
        "Tetramorium bicarinatum",
    }
    assert (
        says(
            TEXT,
            "Leptanilla 12, Nasonia 5, Wasmannia 4, Myrmica, Tetramorium and Stictoponera 3 each",
            "Vollenhovia 4, Polistes, Lasius, Pheidole and Tetramorium 2 each, and one in seven",
            "Formicinae 3, and one each on the branches to Myrmicinae",
            "The other 19 are on terminal branches",
            "Myrmeciinae 2, and one each in the fungus-growing ants",
        )
        == []
    )
    assert sum(label_counts("ag5", "losses", True).values()) == 19
    internal = label_counts("ag5", "losses", False)
    assert internal["Formicinae"] == 3 and len(internal) == 10 and sum(internal.values()) == 12
    internal = label_counts("ag5", "duplications", False)
    assert internal["Myrmeciinae"] == 2 and sorted(internal.values()) == [1, 1, 1, 1, 2]
    internal = label_counts("pla1", "duplications", False)
    assert sorted(internal.values()) == [1, 1, 1, 2]
    assert sorted(label_counts("pla1", "losses", False).values()) == [1, 1, 2, 2]


def test_losses_sent_to_the_genome_check():
    rows = tsv(TABLES + "losses_to_verify.tsv")
    summary = {r["family"]: r for r in tsv(TABLES + "queue_summary.tsv")}

    def both(column):
        return sum(int(r[column]) for r in summary.values())

    assert both("rows") == len(rows)
    assert (
        says(
            TEXT,
            f"{both('branches')} branches with a loss, which concern {both('species')} pairs of "
            f"species and family",
            f"({both('with_copies')} of {len(rows)})",
            f"The list has {len(rows)} rows",
            f"{both('robust_rows')} of them rest on a robust loss",
            f"In {both('no_copies')} the species has no copy",
            f"In {both('in_step3_queue')}, the homologue search",
            f"all {summary['ag5']['species']} species are listed for Ag5 and "
            f"{summary['pla1']['species']} for PLA1",
        )
        == []
    )


def test_duplication_identity_check():
    base = "docs/reports/s08_reconciliation/checks/duplication_identity/"
    rows = tsv(base + "branches.tsv")
    same = {
        f: sum(int(r["same_copies"]) for r in rows if r["family"] == f) for f in ("ag5", "pla1")
    }
    every = {f: sum(int(r["robust"]) for r in rows if r["family"] == f) for f in ("ag5", "pla1")}
    split = sum(int(r["same_split"]) for r in rows if r["family"] == "ag5")
    text = report("s08_reconciliation", "checks/duplication_identity.md")
    assert same["pla1"] == every["pla1"] == 24
    summary = {(r["family"], r["place"]): r for r in tsv(base + "summary.tsv")}
    i, t = summary[("ag5", "internal")], summary[("ag5", "terminal")]
    assert (
        says(
            text,
            f"All {every['pla1']} robust duplications",
            f"{same['ag5']} of {every['ag5']} "
            f"({i['same_copies']} of {i['robust']} on internal branches, {t['same_copies']} of "
            f"{t['robust']} on terminal branches); {split} of them",
        )
        == []
    )
    assert (
        says(TEXT, f"{same['ag5']} of Ag5's {every['ag5']} and all {every['pla1']} of PLA1's") == []
    )
    for genus in ("Leptanilla", "Nasonia", "Vollenhovia", "Wasmannia"):
        [r] = [r for r in rows if r["family"] == "ag5" and r["label"].startswith(genus)]
        apart = int(r["robust"]) - int(r["same_copies"])
        assert says(text, f"{genus} ({apart} of {r['robust']})") == []
    sides = {
        (r["branch"], r["method"], r["species_tree"], r["root"]): r["copies_per_side"]
        for r in tsv(base + "sides.tsv")
        if r["family"] == "ag5"
    }
    shown = {r[0]: r[1:] for r in md_table(text, "Analysis", "All ants except *Leptanilla*")}
    runs = {
        "Notung, midpoint root, either species tree": [
            ("notung", "concat", "midpoint"),
            ("notung", "astral", "midpoint"),
        ],
        "Notung, ant-clade root, either species tree": [
            ("notung", t, "outgroup_constrained") for t in ("concat", "astral")
        ],
        "GeneRax, concatenated": [("generax", "concat", "own")],
        "GeneRax, ASTRAL": [("generax", "astral", "own")],
    }
    assert set(shown) == set(runs)
    for label, keys in runs.items():
        for key in keys:
            assert shown[label] == [sides[(branch, *key)] for branch in ("B121", "B119")], label


def test_generax_build_check():
    rows = tsv("docs/reports/s08_reconciliation/checks/generax_build/results.tsv")
    seen = {(r["environment"], r["test"]): r for r in rows}
    exits = defaultdict(set)
    for r in rows:
        exits[r["environment"]].add(r["exit"])
    assert exits == {"ant-phylo": {"134", "139"}, "ant-generax": {"0"}}

    def observed(test):
        return seen[("ant-generax", test)]["observed"]

    # a partition file scores as its first model alone; a given root does not change the events
    assert observed("jc_first:SPR") == observed("jc:SPR")
    assert observed("gtr_first:SPR") == observed("full:SPR")
    events = [observed(t).split(" |")[0] for t in ("rooted_dup:EVAL", "rooted_tip:EVAL")]
    assert len(set(events)) == 1
    assert " SL:2 " in observed("missing:SPR") and " L:0 " in observed("missing:SPR")
    text = report("s08_reconciliation", "checks/generax_build.md")
    assert {r["build"].rsplit("-", 1)[1] for r in rows} == {"hf316886_3", "h103dbdd_1"}
    assert (
        says(
            text,
            "hf316886_3",
            "h103dbdd_1",
            "(134 and 139 are crashes)",
            "GeneRax reports the two losses this implies",
        )
        == []
    )


def test_the_outcomes_of_step_9():
    tables = "docs/reports/s09_loss_verification/tables/"
    verdicts = tsv(tables + "branch_verdicts.tsv")

    def total(column):
        return sum(int(r[column]) for r in verdicts)

    robust_losses, verified = total("robust"), total("verified")
    unresolved = robust_losses - verified
    assert (
        says(
            TEXT,
            f"{verified} of the {robust_losses} robust losses are supported and "
            f"{unresolved} unresolved",
            f"{verified} of the {robust_losses} robust ones are "
            f"supported and {unresolved} are unresolved",
        )
        == []
    )
    [f] = [r for r in verdicts if (r["family"], r["label"]) == ("ag5", "Formicinae")]
    assert (f["robust"], f["verified"]) == ("3", "2")
    assert (
        says(
            TEXT,
            "nine of the 11 formicine genomes hold no locus that could be Ag5, and two "
            "hold an undetermined one; of the three robust losses on this branch, two are "
            "supported and one is unresolved",
        )
        == []
    )
    assert leptanilla_loci() == ({"intact": 10, "broken": 3}, {("0", "1")}, 5, 2)
    assert (
        says(
            TEXT,
            "each of the 13 has its own locus in the genome, ten intact and three with "
            "one in-frame stop, and five lie in two tandem clusters",
        )
        == []
    )


def test_run_checks():
    rows = tsv("docs/reports/s08_reconciliation/checks/run_checks.tsv")
    assert "no" not in {r["pass"] for r in rows}
