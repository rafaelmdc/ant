"""The numbers of the Step 4 report, against its committed tables."""

from collections import Counter
from statistics import median

from tests.conftest import agrees, md_table, report, says, tsv

TEXT = report("s04_alignment")
TABLES = "docs/reports/s04_alignment/tables/"
FAMILIES = {"Ag5": "ag5", "PLA1": "pla1"}


def test_alignment_sizes():
    rows = {(r["family"], r["version"]): r for r in tsv(TABLES + "alignment_summary.tsv")}
    shown = md_table(TEXT, "Family", "Version", "Sequences")
    assert len(shown) == len(rows) == 6
    for family, version, sequences, columns, gaps, seconds in shown:
        r = rows[(FAMILIES[family], version.strip("`"))]
        assert agrees(sequences, r["sequences"]) and agrees(columns, r["columns"])
        assert agrees(gaps, r["gap_fraction"]), (family, version)
        assert r["seconds"] == "0" if "<" in seconds else agrees(seconds, r["seconds"])
        assert r["empty_sequences"] == "0"


def test_conserved_cysteines():
    rows, columns = tsv(TABLES + "cysteines.tsv"), tsv(TABLES + "cysteine_columns.tsv")
    for shown in md_table(TEXT, "Family", "Conserved columns"):
        family = FAMILIES[shown[0]]
        mine = [r for r in rows if r["family"] == family]
        lacking = Counter(int(r["conserved_columns"]) - int(r["cysteines"]) for r in mine)
        assert int(shown[1]) == sum(r["family"] == family for r in columns)
        assert shown[2] == f"{sum(lacking[k] for k in lacking if k)} of {len(mine)}"
        assert [int(x) for x in shown[3:]] == [lacking[k] for k in range(1, 6)], family
        assert not [k for k in lacking if k > 5]


def test_the_sequences_that_lack_a_cysteine():
    for name, family in FAMILIES.items():
        rows = tsv(f"docs/reports/s03_homologs/gene_sets/{family}/candidates.tsv")
        sets = {
            f"{r['dataset_id']}__{r['source']}__{r['protein']}": r
            for r in rows
            if r["status"] == "included"
        }
        mine = [r for r in tsv(TABLES + "cysteines.tsv") if r["family"] == family]
        lengths = [int(sets[r["name"]]["length"]) for r in mine]
        lacking = [
            sets[r["name"]] for r in mine if int(r["cysteines"]) < int(r["conserved_columns"])
        ]
        assert (
            says(
                TEXT,
                f"median {median(int(r['length']) for r in lacking):.0f} against "
                f"{median(lengths):.0f} aa",
            )
            == []
        ), name
        fragments = sum("fragment" in r["flags"] for r in lacking)
        assert fragments == (4 if family == "ag5" else 0), name
    assert (
        says(
            TEXT,
            "4 of them are the fragments flagged in the homologue search",
            "none is flagged in the homologue search",
        )
        == []
    )
