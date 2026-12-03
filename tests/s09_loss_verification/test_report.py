"""The numbers of the Step 9 report and its checks, against their committed tables."""

from collections import Counter

from tests.conftest import md_table, report, says, tsv

TEXT = report("s09_loss_verification")
BASE = "docs/reports/s09_loss_verification/"
TABLES = BASE + "tables/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}
VERDICTS = tsv(TABLES + "branch_verdicts.tsv")
LOCI = [r for r in tsv(TABLES + "loci.tsv") if r["sample"] == "yes"]


def both(column, family=None):
    return sum(int(r[column]) for r in VERDICTS if family in (None, r["family"]))


def span(rows, column):
    values = [int(r[column]) for r in rows]
    return str(min(values)) if len(set(values)) == 1 else f"{min(values)}–{max(values)}"


def test_the_losses_before_and_after():
    for label, *cells in md_table(TEXT, "Robust losses", "Inferred (before)"):
        f = FAMILIES.get(label)
        supported, robust = both("verified", f), both("robust", f)
        refuted = sum(
            min(int(r["refuted_max"]), int(r["robust"]) - int(r["verified"]))
            for r in VERDICTS
            if f in (None, r["family"])
        )
        assert [int(c) for c in cells] == [robust, supported, robust - supported - refuted, refuted]
    a, p = ((both("verified", f), both("robust", f)) for f in ("ag5", "pla1"))
    assert (
        says(
            TEXT,
            f"support {both('verified')} of the {both('robust')} robust losses",
            f"{a[0]} of {a[1]} in Ag5 and {p[0]} of {p[1]} in PLA1",
        )
        == []
    )
    text = report("s08_reconciliation")
    assert (
        says(
            text,
            f"{both('verified')} of the {both('robust')} robust losses are supported and "
            f"{both('robust') - both('verified')} unresolved",
        )
        == []
    )


def test_the_unresolved_branches():
    left = {
        (r["family"], r["label"]): int(r["robust"]) - int(r["verified"])
        for r in VERDICTS
        if int(r["robust"]) > int(r["verified"])
    }
    assert {k[1] for k in left if k[0] == "ag5"} == {
        "Formicinae",
        "Myrmicinae",
        "Ectatomminae",
        "Monomorium pharaonis",
        "Pseudomyrmex spinicola",
        "MRCA of Acromyrmex echinatior + Atta cephalotes",
    }
    assert left[("pla1", "MRCA of Atta cephalotes + Atta colombica")] == 2
    assert (
        says(
            TEXT,
            "Ag5, one loss each: Formicinae, Myrmicinae, Ectatomminae, Monomorium, Pseudomyrmex "
            "spinicola, and Acromyrmex with Atta. PLA1: both losses of Atta, one of two on "
            "Cyphomyrmex, Trachymyrmex zeteki and T. cornetzi to Acromyrmex, and the single losses "
            "of Apis, Nasonia, Pogonomyrmex and the formicoids except Dorylinae.",
        )
        == []
    )
    pla1 = {k[1]: n for k, n in left.items() if k[0] == "pla1"}
    single = {"Apis mellifera", "Nasonia vitripennis", "Pogonomyrmex barbatus"}
    two = {"Cyphomyrmex costatus", "Trachymyrmex zeteki"}
    two.add("MRCA of Trachymyrmex cornetzi + Acromyrmex echinatior")
    robust = {r["label"]: int(r["robust"]) for r in VERDICTS if r["family"] == "pla1"}
    assert {k for k in pla1 if robust[k] == 1} == single | {
        "MRCA of Tapinoma melanocephalum + Acromyrmex echinatior"
    }
    assert {k for k, n in pla1.items() if robust[k] == 2 and n == 1} == two
    assert len([k for k in left if k[0] == "pla1"]) == 8
    ambiguous = [r for r in VERDICTS if r["ambiguous"] == "yes"]
    assert {r["family"] for r in ambiguous} == {"ag5"} and len(ambiguous) == 7
    assert sum(int(r["robust"]) > 0 for r in ambiguous) == 4


def test_per_analysis():
    rows = tsv(TABLES + "surviving.tsv")
    a, p = ([r for r in rows if r["family"] == f] for f in ("ag5", "pla1"))
    assert (
        says(
            TEXT,
            f"{span(a, 'verified')} Ag5 losses are verified of the {span(a, 'losses')} each "
            f"analysis infers, with {span(a, 'unresolved')} unresolved; {span(p, 'verified')} of "
            f"{span(p, 'losses')} in PLA1, with {span(p, 'unresolved')} unresolved",
        )
        == []
    )
    assert {r["refuted"] for r in rows} == {"0"}


def test_the_control():
    rates = {r["family"]: r for r in tsv(TABLES + "sensitivity_rates.tsv")}
    for label, copies, found, rate in md_table(TEXT, "Family", "Annotated copies"):
        r = rates[FAMILIES[label]]
        assert (copies, found) == (r["copies"], r["recovered"])
        assert rate == f"{100 * int(found) / int(copies):.1f}%".replace("100.0", "100")
    members = [r for r in LOCI if r["annotation"] == "member"]
    broken = sum(r["status"] == "broken" for r in members)
    undetermined = sum(r["call"] == "undetermined" for r in members)
    assert (
        says(
            TEXT,
            f"Of the {len(members)} loci on annotated copies, {broken} "
            f"({100 * broken / len(members):.0f}%) are called broken and {undetermined} "
            "undetermined",
        )
        == []
    )
    [missed] = [r["missed"] for r in tsv(TABLES + "sensitivity.tsv") if r["missed"]]
    assert says(TEXT, missed) == []


def test_absences():
    rows = tsv(TABLES + "absences.tsv")
    count = Counter((r["class"], r["family"]) for r in rows)
    for label, *cells in md_table(TEXT, "Class", "Ag5", "PLA1"):
        kind = label.split(" (")[0].lower()
        assert [int(c) for c in cells] == [count[(kind, f)] for f in FAMILIES.values()], label
    assert len(rows) == 18 and {r["busco_below_threshold"] for r in rows} == {"no"}
    formicines = {
        r["dataset_id"] for r in tsv("config/taxa_selection.tsv") if r["subfamily"] == "Formicinae"
    }
    deleted = {r["species"] for r in rows if (r["class"], r["family"]) == ("deleted", "ag5")}
    assert sum(r["dataset_id"] in formicines for r in rows if r["class"] == "deleted") == 9
    assert {"Leptogenys diminuta", "Polistes canadensis"} <= deleted


def test_missed_copies_and_unannotated_loci():
    missed = [r for r in tsv(TABLES + "missed_copies.tsv") if r["sample"] == "yes"]
    assert Counter(r["family"] for r in missed) == {"ag5": 2, "pla1": 2}
    assert {r["dataset_id"] for r in missed} == {"GAGA-0392", "GAGA-0365", "GAGA-0306", "NCBI-0013"}
    mine = [r for r in LOCI if r["annotation"] == "none" and r["call"] == "family"]
    count = Counter(r["status"] for r in mine)
    assert (
        says(
            TEXT,
            f"Another {count['unresolved']} unannotated family loci are incomplete and "
            f"{count['broken']} broken",
        )
        == []
    )
    merged = tsv(TABLES + "merged_models.tsv")
    genomes = {(r["dataset_id"], r["source"]) for r in merged}
    assert says(TEXT, f"{len(merged):,} models, in {len(genomes)} of the 63 genomes") == []


def test_one_defect_and_several():
    for label, f in FAMILIES.items():
        broken = [
            int(r["defects"])
            for r in LOCI
            if r["annotation"] == "none"
            and (r["call"], r["family"], r["status"]) == ("family", f, "broken")
        ]
        phrase = f"{sum(d == 1 for d in broken)} of {len(broken)}"
        assert says(TEXT, phrase + (" broken Ag5 loci" if label == "Ag5" else " in PLA1")) == []


def test_the_rerun():
    names = {
        "copies": "copies",
        "roots": "roots",
        "robust duplications": "robust duplications",
        "robust losses": "robust losses",
        "losses on the formicine branch, robust/highest": "Formicinae stem: losses, robust/highest",
    }
    rows = {(r["family"], r["item"]): r for r in tsv(TABLES + "rerun/comparison.tsv")}
    roots = {"midpoint": "midpoint", "outgroup": "outgroup", "ant clade": "outgroup_constrained"}
    for label, main, again in md_table(TEXT, "", "Main", "Rerun"):
        family, item = label.split(" ", 1)
        r = rows[(FAMILIES[family], names[item])]
        if item == "roots":
            shown = [",".join(sorted(roots[x] for x in c.split(", "))) for c in (main, again)]
            assert shown == [",".join(sorted(r[k].split(","))) for k in ("main", "rerun")]
        else:
            assert (main, again) == (r["main"], r["rerun"]), label
    changed = {
        (f, e): sum(
            r["robust"] != r["rerun_robust"]
            for r in tsv(TABLES + "rerun/branch_changes.tsv")
            if (r["family"], r["event"]) == (f, e)
        )
        for f in FAMILIES.values()
        for e in ("duplications", "losses")
    }
    # Expected: Leptanilla's, Stictoponera's and Vollenhovia's own duplication, Tetraponera's loss.
    assert changed == {
        ("ag5", "duplications"): 8 + 1,
        ("pla1", "duplications"): 4 + 2,
        ("ag5", "losses"): 12 + 1,
        ("pla1", "losses"): 4,
    }
    assert (
        says(
            TEXT,
            "eight other Ag5 and four other PLA1 branches for duplications",
            "twelve other Ag5 and four PLA1 branches for losses",
        )
        == []
    )


def test_the_tetraponera_loss():
    [copy] = [r for r in tsv(TABLES + "rerun/copies.tsv") if r["name"].startswith("GAGA-0365__")]
    assert copy["nearest"] == "GAGA-0365__gaga__Truf_g13089_i1"
    lost = {
        r["sister_copies"]
        for r in tsv(TABLES + "losses.tsv")
        if (r["family"], r["branch"]) == ("ag5", "B020")
    }
    assert lost == {"GAGA-0343__gaga__Pspi_g12104_i1,GCF_002006095.1__refseq__XP_020284654.1"}
    [main] = [r for r in VERDICTS if (r["family"], r["branch"]) == ("ag5", "B020")]
    assert (main["robust"], main["verified"]) == ("1", "1")
    again = [
        r
        for r in tsv(TABLES + "rerun/branch_changes.tsv")
        if (r["family"], r["event"], r["branch"]) == ("ag5", "losses", "B020")
    ]
    assert [r["rerun_robust"] for r in again] == ["0"]
    assert says(TEXT, "Its best hit is a two-domain copy of Tetraponera itself") == []
    assert (
        says(TEXT, "The lost lineage is one Pseudomyrmex spinicola and one P. gracilis copy") == []
    )


def test_unresolved_absences_with_supported_losses():
    absent = {
        (r["species"], r["family"])
        for r in tsv(TABLES + "absences.tsv")
        if r["class"] == "unresolved"
    }
    supported = {
        (r["label"], r["family"])
        for r in VERDICTS
        if int(r["robust"]) and r["robust"] == r["verified"]
    }
    assert absent & supported == {("Harpegnathos saltator", "pla1"), ("Apis mellifera", "ag5")}
    assert (
        says(TEXT, "Harpegnathos PLA1 and Apis Ag5 are unresolved here, but their losses are") == []
    )


def test_incomplete_loci_with_a_defect():
    rows = [
        r for r in LOCI if r["status"] == "unresolved" and int(r["frameshifts"]) + int(r["stops"])
    ]
    assert says(TEXT, f"{len(rows)} loci of the sample have a defect and are unresolved") == []
    busco = {
        r["dataset_id"]: r["complete"]
        for r in tsv("docs/reports/s02_busco_qc/tables/busco_summary.tsv")
    }
    assert (
        says(
            TEXT,
            f"(Proceratium {busco['GAGA-0537']}% and Probolomyrmex {busco['GAGA-0580']}% complete)",
        )
        == []
    )


def test_comparison_ants_and_queue():
    verdicts = Counter(r["verdict"] for r in tsv(TABLES + "comparison.tsv"))
    g, r, u = (verdicts[k] for k in ("gaga_right", "refseq_right", "unresolved"))
    assert (
        says(
            TEXT,
            f"of the {g + r + u} disagreements, the genome agrees with GAGA in {g} and with "
            f"RefSeq in {r}, and {u} are unresolved",
            f"wrong at {r} to {r + u} of the 41 loci compared in the homologue search, "
            f"and RefSeq at {g} to {g + u}",
        )
        == []
    )
    queue = Counter((x["reason"], x["verdict"]) for x in tsv(TABLES + "queue.tsv"))
    absent = {k[1]: n for k, n in queue.items() if k[0] == "absent"}
    assert (
        says(
            TEXT,
            f"of {sum(absent.values())} absences, {absent['deleted']} are deletions, "
            f"{absent['pseudogene']} a pseudogene and {absent['unresolved']} unresolved",
            f"{queue[('refseq_surplus', 'annotated')]} are annotated in GAGA and "
            f"{queue[('refseq_surplus', 'not_in_gaga_genome')]} are not in GAGA's genome",
            f"{queue[('repeated_domain', 'one_locus')]} are one locus and "
            f"{queue[('repeated_domain', 'two_or_more_loci')]} are two or more",
        )
        == []
    )
    assert sum(queue.values()) == 51


def test_gene_positions():
    positions, clusters = tsv(TABLES + "positions.tsv"), tsv(TABLES + "clusters.tsv")

    def inside(f):
        mine = [r for r in positions if r["family"] == f]
        found = [r for r in clusters if r["family"] == f]
        return (
            sum(bool(r["cluster"]) for r in mine),
            len(mine),
            len(found),
            sum(int(r["sister_pairs"]) for r in found),
            sum(int(r["neighbour_pairs"]) for r in found),
        )

    a, p = inside("ag5"), inside("pla1")
    assert (
        says(
            TEXT,
            f"{a[0]} of {a[1]} Ag5 copies lie in {a[2]} tandem clusters, and {p[0]} of {p[1]} PLA1 "
            f"copies in {p[2]}",
            f"{a[3]} of {a[4]} neighbouring pairs in Ag5 and {p[3]} of {p[4]} in PLA1",
        )
        == []
    )
    n50 = {r["dataset_id"]: int(r["scaffold_n50"]) for r in positions}
    assert (
        says(
            TEXT,
            f"ranges from {min(n50.values()) / 1e3:.0f} kb to {max(n50.values()) / 1e6:.0f} Mb",
            f"has an N50 of {n50['GAGA-0392'] / 1e3:.0f} kb",
        )
        == []
    )


def test_the_post_hoc_checks():
    kinds = {
        (r["family"], r["annotation"], r["kind"]): int(r["loci"])
        for r in tsv(BASE + "checks/splice_stops/kinds.tsv")
    }

    def of(family, annotation, kind=None):
        return sum(
            n for k, n in kinds.items() if k[:2] == (family, annotation) and kind in (None, k[2])
        )

    near = "stop at splice boundary"
    text = report("s09_loss_verification", "checks/splice_stops.md")
    members = of("ag5", "member") + of("pla1", "member")
    at = of("ag5", "member", near) + of("pla1", "member", near)
    assert (
        says(
            text,
            f"{of('ag5', 'none', near)} of {of('ag5', 'none')} broken Ag5 loci, and "
            f"{of('pla1', 'none', near)} of {of('pla1', 'none')} broken PLA1 loci",
            f"{at} of the {members} annotated copies whose locus is called broken",
        )
        == []
    )
    models = tsv(BASE + "checks/hidden_models/models.tsv")
    count = Counter(r["family"] for r in models)
    text = report("s09_loss_verification", "checks/hidden_models.md")
    assert (
        says(text, f"{len(models)} unannotated loci", f"({count['ag5']} Ag5, {count['pla1']} PLA1)")
        == []
    )
    losses = [r for r in tsv(BASE + "checks/hidden_models/losses.tsv") if int(r["robust"])]
    assert {(r["family"], r["branch"]) for r in losses} == {("pla1", "B097"), ("pla1", "B049")}
    assert {r["verdict"] for r in losses} == {"unresolved"}


def test_run_checks():
    for name in ("run_checks", "rerun_checks"):
        assert "no" not in {r["pass"] for r in tsv(f"{BASE}checks/{name}.tsv")}
