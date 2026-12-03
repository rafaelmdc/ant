"""The numbers of the Step 2 report, against its committed tables."""

from tests.conftest import agrees, md_table, report, says, tsv

TEXT = report("s02_busco_qc")
TABLES = "docs/reports/s02_busco_qc/tables/"
BUSCO = tsv(TABLES + "busco_summary.tsv")
SAMPLE = [r for r in BUSCO if r["role"] in ("ant", "outgroup")]


def _complete(r):
    return float(r["complete"])


def test_completeness():
    values = [_complete(r) for r in BUSCO]
    low = [r for r in BUSCO if _complete(r) < 90]
    rest = [_complete(r) for r in SAMPLE if _complete(r) >= 90]
    assert (
        says(
            TEXT,
            f"ranged from {min(values)}% to {max(values)}%",
            f"The other {len(rest)} sample datasets are at {min(rest)}% or above",
        )
        == []
    )
    for dataset, _, complete, fragmented, missing, published in md_table(
        TEXT, "Dataset", "Species", "Complete", "Fragmented"
    ):
        [r] = [x for x in low if x["dataset_id"] == dataset]
        for cell, column in (
            (complete, "complete"),
            (fragmented, "fragmented"),
            (missing, "missing"),
            (published, "published_complete"),
        ):
            assert agrees(cell, r[column]), (dataset, column)
    assert len(low) == 2


def test_the_lowest_of_the_rest():
    rest = sorted((r for r in SAMPLE if _complete(r) >= 90), key=_complete)
    shown = md_table(TEXT, "Dataset", "Species", "Complete", "Note")
    assert [r[0] for r in shown] == [r["dataset_id"] for r in rest[: len(shown)]]
    assert all(agrees(s[2], r["complete"]) for s, r in zip(shown, rest, strict=False))


def test_duplicated():
    others = sorted(float(r["duplicated"]) for r in BUSCO if r["dataset_id"] != "GCF_003070985.1")
    [top] = [float(r["duplicated"]) for r in BUSCO if r["dataset_id"] == "GCF_003070985.1"]
    assert top == 6.0 and says(TEXT, f"{others[0]}–{others[-1]}% in all other datasets") == []


def test_isoform_selection():
    rows = tsv(TABLES + "isoform_selection.tsv")
    for source, n, proteins, genes, _ in md_table(TEXT, "Source", "Datasets", "Protein models"):
        mine = [r for r in rows if r["source"] == source.lower()]
        assert int(n) == len(mine)
        for cell, column in ((proteins, "proteins"), (genes, "genes")):
            values = [int(r[column]) for r in mine]
            assert cell == f"{min(values):,}–{max(values):,}", (source, column)
    unmapped = [int(r["unmapped"]) for r in rows if r["source"] == "gaga"]
    assert says(TEXT, f"{min(unmapped)}–{max(unmapped)} per dataset") == []
    assert [
        int(r["unmapped"]) for r in rows if r["source"] == "refseq" and r["unmapped"] != "0"
    ] == [13]


def test_gaga_against_refseq():
    rows = {r["species"]: r for r in tsv(TABLES + "annotation_comparison.tsv")}
    shown = md_table(TEXT, "Species", "GAGA", "RefSeq", "Difference")
    assert len(shown) == len(rows) == 13
    for species, gaga, refseq, difference, _ in shown:
        r = rows[species.strip("*")]
        for cell, column in (
            (gaga, "gaga_complete"),
            (refseq, "refseq_complete"),
            (difference, "complete_difference"),
        ):
            assert agrees(cell, r[column]), (species, column)


def test_agreement_with_published_values():
    rows = tsv(TABLES + "published_agreement.tsv")
    shown = md_table(TEXT, "Published by", "BUSCO version")
    assert len(shown) == len(rows)
    for s in shown:
        [r] = [x for x in rows if (x["published_busco_version"] or "not recorded") == s[1]]
        low, high = s[4].split(" to ")
        for cell, column in (
            (s[2], "n"),
            (s[3], "mean_difference"),
            (low, "min_difference"),
            (high, "max_difference"),
            (s[5], "within_0_5"),
        ):
            assert agrees(cell, r[column]), (s[1], column)


def test_the_outcomes_of_later_steps():
    copies = {
        (r["dataset_id"], r["family"]): int(r["members"])
        for r in tsv("docs/reports/s03_homologs/tables/copy_number.tsv")
        if r["role"] in ("ant", "outgroup")
    }
    for dataset in ("GAGA-0537", "GAGA-0580"):  # Proceratium, Probolomyrmex
        assert (copies[(dataset, "ag5")], copies[(dataset, "pla1")]) == (2, 1), dataset
    for dataset in ("GAGA-0234", "NCBI-0003", "GAGA-0392"):  # Typhlomyrmex, Atta, Leptanilla
        assert copies[(dataset, "ag5")] and copies[(dataset, "pla1")], dataset
    dataset = "GCF_003070985.1"  # Temnothorax curvispinosus
    assert (copies[(dataset, "ag5")], copies[(dataset, "pla1")]) == (3, 2)
    [cluster] = [
        r
        for r in tsv("docs/reports/s09_loss_verification/tables/clusters.tsv")
        if r["dataset_id"] == dataset
    ]
    assert (cluster["family"], cluster["size"], cluster["sister_pairs"]) == ("ag5", "2", "0")
    assert (
        says(
            TEXT,
            "each has two Ag5 copies and one PLA1 copy, so neither lacks a family",
            "all three have copies of both families",
            "two of its three Ag5 copies form a tandem cluster but are not sister copies in "
            "the gene tree, and its two PLA1 copies are not clustered",
        )
        == []
    )
    verdicts = {
        (r["family"], r["label"]): (r["robust"], r["verified"])
        for r in tsv("docs/reports/s09_loss_verification/tables/branch_verdicts.tsv")
    }
    assert verdicts[("pla1", "Proceratiinae")] == ("1", "1")
    assert verdicts[("pla1", "MRCA of Atta cephalotes + Atta colombica")] == ("2", "0")
    assert (
        says(
            TEXT,
            "the one robust PLA1 loss on that branch (the genome check: supported by both genomes)",
            "the two robust PLA1 losses shared by Atta cephalotes and A. colombica are unresolved",
        )
        == []
    )
