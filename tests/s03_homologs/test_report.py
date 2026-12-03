"""The numbers of the Step 3 report and its method checks, against their committed tables."""

from collections import Counter, defaultdict
from statistics import median

import pytest

from tests.conftest import ROOT, agrees, leptanilla_loci, md_table, number, report, says, tsv

TEXT = report("s03_homologs")
BASE = "docs/reports/s03_homologs/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}
CANDIDATES = {f: tsv(f"{BASE}gene_sets/{f}/candidates.tsv") for f in FAMILIES.values()}
COPIES = tsv(BASE + "tables/copy_number.tsv")
SAMPLE = [r for r in COPIES if r["role"] in ("ant", "outgroup")]
SUBFAMILY = {r["dataset_id"]: r["subfamily"] for r in tsv("data/inventory/download_manifest.tsv")}
ANTS = {
    r["dataset_id"]: r["subfamily"] for r in tsv("config/taxa_selection.tsv") if r["role"] == "ant"
}


def _n(rows, column="members"):
    return sum(int(r[column]) for r in rows)


@pytest.mark.parametrize("name", FAMILIES)
def test_gene_sets(name):
    mine = [r for r in SAMPLE if r["family"] == FAMILIES[name]]
    ants = [r for r in mine if r["role"] == "ant"]
    held = sum(int(r["members"]) > 0 for r in ants)
    out = _n(mine) - _n(ants)
    assert (
        says(
            TEXT,
            f"{_n(mine)} {name} members ({_n(ants)} in {held} of {len(ants)} ants, {out} "
            "in outgroups)",
        )
        == []
    )
    [shown] = [r for r in md_table(TEXT, "Family", "Members", "Ants with members") if r[0] == name]
    counts = [int(r["members"]) for r in mine]
    assert shown[1] == f"{_n(mine)} ({_n(ants)} ant, {out} outgroup)"
    assert shown[2] == f"{held} of {len(ants)}"
    assert agrees(shown[3], median(counts)) and agrees(shown[4], max(counts))
    for cell, column in zip(
        shown[5:],
        ("fragments", "uncertain", "repeated_domain", "extra_domain_members"),
        strict=True,
    ):
        assert int(cell) == _n(mine, column), column


def test_copy_number_ranges():
    spans = []
    for f in FAMILIES.values():
        ants = [int(r["members"]) for r in SAMPLE if r["family"] == f]
        spans.append(f"{min(ants)}–{max(ants)}")
    assert says(TEXT, f"({spans[0]} against {spans[1]})") == []


def test_absences():
    absent = defaultdict(set)
    for r in SAMPLE:
        if r["members"] == "0":
            absent[(r["family"], r["role"])].add(r["species"])
    formicines = {r["species"] for r in SAMPLE if ANTS.get(r["dataset_id"]) == "Formicinae"}
    assert absent[("ag5", "ant")] == formicines | {"Leptogenys diminuta"} and len(formicines) == 11
    assert absent[("ag5", "outgroup")] == {"Polistes canadensis", "Apis mellifera"}
    assert absent[("pla1", "ant")] == {"Paraponera clavata", "Harpegnathos saltator"}
    assert absent[("pla1", "outgroup")] == {"Apis mellifera", "Nasonia vitripennis"}
    busco = [float(r["busco_complete"]) for r in SAMPLE if r["members"] == "0"]
    assert (
        says(
            TEXT,
            f"at least {min(busco)}% BUSCO-complete",
            f"all are at {min(busco)}–{max(busco)}% complete",
        )
        == []
    )


def test_candidates_outside_the_family():
    for name, f in FAMILIES.items():
        status = Counter(r["status"] for r in CANDIDATES[f])
        tree = status["included"] + status["excluded:outside_clade"]
        assert says(TEXT, f"{tree:,} {name} candidates") == []
    a, p = (Counter(r["status"] for r in CANDIDATES[f]) for f in ("ag5", "pla1"))
    out = [x["excluded:outside_clade"] for x in (a, p)]
    share = [100 * o / (o + x["included"]) for o, x in zip(out, (a, p), strict=True)]
    assert (
        says(TEXT, f"{out[0]} ({share[0]:.0f}%) and {out[1]} ({share[1]:.0f}%) fall outside") == []
    )


def test_support_of_the_defining_splits():
    ag5, pla1 = (tsv(f"{BASE}gene_sets/{f}/family.tsv")[0] for f in ("ag5", "pla1"))
    assert (
        says(
            TEXT,
            f"UFBoot {float(ag5['defining_support']):.0f} for Ag5 (IQ-TREE) and SH-like "
            f"support {pla1['defining_support']} for PLA1",
            f"{ag5['complete_domain_coverage']} for Ag5 and {pla1['complete_domain_coverage']} "
            "for PLA1",
        )
        == []
    )


def test_gaga_against_refseq_counts():
    rows = tsv(BASE + "tables/annotation_comparison.tsv")
    equal = sum(r["difference"] == "0" for r in rows)
    assert (
        says(
            TEXT,
            f"{equal} of the {len(rows)} ant × family counts agree",
            f"Of the {len(rows)} ant × family counts, {equal} agree",
        )
        == []
    )
    for name, gaga, refseq, same, other in md_table(TEXT, "Family", "GAGA members"):
        mine = [r for r in rows if r["family"] == FAMILIES[name]]
        assert int(gaga) == _n(mine, "gaga_members") and int(refseq) == _n(mine, "refseq_members")
        for cell, shared in ((same, "yes"), (other, "no")):
            group = [r for r in mine if r["shared_assembly"] == shared]
            assert cell == f"{sum(r['difference'] == '0' for r in group)} of {len(group)}"
    differ = [r for r in rows if r["shared_assembly"] == "yes" and r["difference"] != "0"]
    assert (
        says(
            TEXT,
            f"{len(differ)} of 20 counts differ",
            f"RefSeq has more in {sum(int(r['difference']) > 0 for r in differ)} of them",
        )
        == []
    )


def test_loci():
    rows = tsv(BASE + "tables/locus_comparison.tsv")
    columns = ("match", "refseq_only", "gaga_only", "merged_in_gaga", "split_in_gaga")
    for name, n, *cells in md_table(TEXT, "Family", "Loci", "Match"):
        mine = [r for r in rows if name == "Both" or r["family"] == FAMILIES[name]]
        count = Counter(r["class"] for r in mine)
        assert int(n) == len(mine) and [int(number(c)) for c in cells] == [
            count[c] for c in columns
        ]
    different = sum(r["class"] != "match" for r in rows)
    assert (
        says(
            TEXT,
            f"{100 * different / len(rows):.0f}% of loci ({different} of {len(rows)}) differ",
            f"{different} of {len(rows)} loci (37%) differ",
        )
        == []
    )


def test_names_against_homology():
    rows = tsv(BASE + "tables/names_vs_homology.tsv")
    patterns = {"ag5": ("venom allergen", "antigen 5"), "pla1": ("phospholipase a1",)}
    shares = {}
    for name, hits, _, inside, outside, unnamed in md_table(TEXT, "Family", "RefSeq hits"):
        f = FAMILIES[name]
        mine = [r for r in rows if r["family"] == f]
        named = [r for r in mine if any(p in r["product"].lower() for p in patterns[f])]
        count = Counter(r["status"] for r in named)
        out = len(named) - count["included"]
        assert int(hits) == len(mine) and int(inside) == count["included"], name
        assert outside == (
            f"{out} ({count['excluded:outside_clade']} outside the clade, "
            f"{count['excluded:not_secreted']} not secreted, "
            f"{count['excluded:other_isoform']} other isoforms)"
        ), name
        assert number(unnamed) == sum(r["status"] == "included" and r not in named for r in mine)
        shares[name] = 100 * out / len(named)
    assert (
        says(TEXT, f"{shares['Ag5']:.0f}% (Ag5) and {shares['PLA1']:.0f}% (PLA1) fall outside")
        == []
    )


def test_step9_queue():
    rows = tsv(BASE + "tables/step9_queue.tsv")
    reasons = ("absent", "refseq_only_locus", "refseq_surplus", "repeated_domain")
    for name, *cells, total in md_table(TEXT, "Family", "Absent"):
        count = Counter(r["reason"] for r in rows if r["family"] == FAMILIES[name])
        assert [int(c) for c in cells] == [count[r] for r in reasons]
        assert int(total) == sum(count.values())
    assert says(TEXT, f"The genome check receives {len(rows)} items") == []


def test_formicine_hits_and_the_weakest_member():
    best = max(
        float(r["bitscore"])
        for r in CANDIDATES["ag5"]
        if ANTS.get(r["dataset_id"]) == "Formicinae"
        or SUBFAMILY.get(r["dataset_id"]) == "Formicinae"
    )
    weakest = min(
        float(r["bitscore"])
        for r in CANDIDATES["ag5"]
        if r["status"] == "included" and r["role"] == "ant"
    )
    assert says(TEXT, f"the best reach bitscore {best:.0f}", f"go down to {weakest:.0f}") == []


def test_fig_s1_members():
    members = {f: [r for r in CANDIDATES[f] if r["status"] == "included"] for f in CANDIDATES}
    assert says(TEXT, f"({len(members['ag5'])} and {len(members['pla1'])})") == []
    myrmicines = sum(SUBFAMILY[r["dataset_id"]] == "Myrmicinae" for r in members["pla1"])
    assert says(TEXT, f"give {myrmicines} of its {len(members['pla1'])} proteins") == []
    seen = {SUBFAMILY[r["dataset_id"]] for r in members["pla1"] if r["role"] != "outgroup"}
    assert set(ANTS.values()) - seen == {"Paraponerinae"}


def test_run_checks():
    rows = tsv(BASE + "checks/run_checks.tsv")
    assert "no" not in {r["pass"] for r in rows}
    assert says(TEXT, f"All {len(rows)} checks on the run pass") == []


def test_domain_coverage_check():
    text = report("s03_homologs", "checks/domain_coverage.md")
    family = ""
    for cells in md_table(text, "Family", "Anchor", "Role"):
        family = next((f for n, f in FAMILIES.items() if cells[0].startswith(n)), family)
        [r] = [
            x
            for x in tsv(f"{BASE}checks/domain_coverage/{family}_anchor_coverage.tsv")
            if cells[1].startswith(x["anchor"])
        ]
        assert agrees(cells[3], r["coverage"])
        assert cells[4].strip("*") == r["fragment_by_rule"]
    bins = {"< 200": "0-199", "200–299": "200-299", "300–399": "300-399", "≥ 400": ">=400"}
    for cells in md_table(text, "Family", "Length (aa)"):
        family = FAMILIES.get(cells[0], family)
        [r] = [
            x
            for x in tsv(f"{BASE}checks/domain_coverage/{family}_member_coverage.tsv")
            if x["length_aa"] == bins[cells[1]]
        ]
        assert cells[2] == r["members"] and cells[3] == r["fragment_by_rule"]
        assert agrees(cells[4], r["median_coverage"])
    fragments = {f: sum("fragment" in r["flags"] for r in CANDIDATES[f]) for f in CANDIDATES}
    assert fragments == {"ag5": 7, "pla1": 5}
    assert says(text, "5 PLA1 members are flagged", "151 members, 7 fragments") == []


def test_exploratory_tree_check():
    text = report("s03_homologs", "checks/exploratory_tree_method.md")
    [run] = tsv(BASE + "checks/exploratory_tree_method/first_run_tree.tsv")
    [cols] = tsv(BASE + "checks/exploratory_tree_method/first_run_columns.tsv")
    shown = {r[0]: r[1] for r in md_table(text, "", "Ag5")}
    assert agrees(shown["Sequences"], run["sequences"])
    assert agrees(shown["Alignment columns"], run["columns"])
    assert agrees(shown["Columns with residues in ≥ 10% of sequences"], cols["kept_columns"])
    assert agrees(shown["Residues in those columns"], 100 * float(cols["kept_residues"]))
    assert agrees(shown["Iterations"], run["iterations"])
    assert agrees(shown["Wall time (8 threads)"], run["wall_hours"])
    assert agrees(shown["Best log-likelihood by iteration 300"], run["best_loglik_at"])
    assert agrees(shown["Best log-likelihood at the end"], run["best_loglik_final"])
    rows = tsv(BASE + "checks/exploratory_tree_method/ag5_variants/variants.tsv")
    table = md_table(text, "Variant", "Alignment", "Wall time", "Result")
    assert len(table) == len(rows) == 6
    errors = [r for r in rows if r["test_anchor_error"] == "Q9H4G4"]
    assert (
        len(errors) == 5
        and says(
            text,
            "five placed the out-anchor GAPR-1 inside the family, "
            "and the sixth left the defining split at SH-like 0.127",
        )
        == []
    )
    for shown, r in zip(table, rows, strict=True):
        assert ("anchor error" in shown[3]) == bool(r["test_anchor_error"]), r["variant"]
        assert agrees(shown[4], r["test_side_with_reference"]), r["variant"]
        wall = shown[2]
        seconds = int(r["wall_seconds"])
        minutes = f"{seconds // 3600} h {seconds % 3600 // 60} min"
        assert wall == f"{seconds} s" or wall.startswith(minutes), r["variant"]


def test_family_boundary_check():
    text = report("s03_homologs", "checks/family_boundary.md")
    rows = {}
    for f in ("ag5", "pla1"):
        for r in tsv(f"{BASE}checks/family_boundary/{f}_boundary_and_names.tsv"):
            if (r["out_anchor"] or "").startswith("ANCHOR__"):
                rows[r["out_anchor"].removeprefix("ANCHOR__")] = r
    for cells in md_table(text, "Family", "Tree", "Family (with in-anchors)"):
        accession = cells[3].split()[-1]
        r = rows[accession]
        assert number(cells[4].strip("*")) == int(r["joint_side"]), accession
        assert [float(x) for x in cells[5].split(";")] == [
            float(x) for x in r["path_supports"].split(";")
        ]
    variants = tsv(BASE + "checks/family_boundary/pla1_variants/variants.tsv")
    assert len(variants) == 4 and {r["agrees"] for r in variants} == {"yes"}


def test_the_extra_domain_criterion():
    decided = {
        f: [
            r
            for r in rows
            if r["status"] == "excluded:other_isoform" and ": extra domain (" in r["rule"]
        ]
        for f, rows in CANDIDATES.items()
    }
    genes = {(r["dataset_id"], r["source"], r["gene"]) for r in decided["pla1"]}
    assert decided["ag5"] == [] and (len(decided["pla1"]), len(genes)) == (13, 9)
    isoforms = [r for r in CANDIDATES["pla1"] if (r["dataset_id"], r["source"], r["gene"]) in genes]
    assert "yes" not in {r["in_family"] for r in isoforms}
    phrase = (
        "criterion decided 13 PLA1 isoforms of nine genes, none of them in the family, and no Ag5"
    )
    assert (
        says(TEXT, phrase) == []
        and says((ROOT / "docs/decision-record.md").read_text(), phrase) == []
    )


def test_the_outcomes_of_step_9():
    tables = "docs/reports/s09_loss_verification/tables/"
    absences = tsv(tables + "absences.tsv")
    count = Counter(r["class"] for r in absences)
    assert (count["pseudogene"], count["unresolved"]) == (1, 6)
    assert (
        says(
            TEXT,
            f"of the {len(absences)} absences in the sample, {count['deleted']} are "
            "deletions, one is a pseudogene and six are unresolved",
        )
        == []
    )
    formicine = [r for r in absences if ANTS.get(r["dataset_id"]) == "Formicinae"]
    assert Counter(r["class"] for r in formicine) == {"deleted": 9, "unresolved": 2}
    unresolved = [r["species"] for r in formicine if r["class"] == "unresolved"]
    assert (
        says(
            TEXT,
            f"nine of the {len(formicine)} formicine genomes hold no locus that could be "
            f"Ag5, and two ({' and '.join(unresolved)}) hold an undetermined one",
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
