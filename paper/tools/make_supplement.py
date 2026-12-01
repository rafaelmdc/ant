"""Render the supplement's TSV snapshots as tables for Appendix B."""

import csv
import sys
from collections import Counter
from pathlib import Path

from make_floats import esc, italicise

DATA = Path(__file__).resolve().parents[1] / "supplement"

FAMILIES = {"ag5": "Ag5", "pla1": "PLA1"}
TERMS = {
    "refseq_comparison": "RefSeq comparison",
    "non_venom_defence": "non-venom defence",
    "formic_acid": "formic acid",
    "called": "strongly supported",
    "favoured": "most likely",
    "inner": "internal",
    "tip": "terminal",
    "gaga_only": "GAGA only",
    "refseq_only": "RefSeq only",
}


def read(name):
    with (DATA / name).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def cell(value):
    if not value:
        return "---"
    text = FAMILIES.get(value, TERMS.get(value, value))
    text = text.replace("|", " / ").replace("−", "-")
    return italicise(esc(text)).replace(r"\_", r"\_\allowbreak{}")


def table(number, title, columns, rows):
    """Write a numbered longtable with a header repeated on later pages."""
    rows = list(rows)
    spec = "".join(f"L{{{width}mm}}" for _, _, width in columns)
    header = " & ".join(r"\textbf{" + esc(heading) + "}" for _, heading, _ in columns)
    print(r"\renewcommand{\thetable}{" + number + "}")
    print(r"\begin{longtable}{@{}" + spec + "@{}}")
    print(r"\caption{" + esc(title) + r"}\label{tab:" + number.lower() + r"}\\")
    print(r"\toprule")
    print(header + r"\\")
    print(r"\midrule\endfirsthead")
    print(r"\multicolumn{" + str(len(columns)) + r"}{@{}l}{\tablename~\thetable\ (continued)}\\")
    print(r"\toprule")
    print(header + r"\\")
    print(r"\midrule\endhead")
    print(r"\bottomrule\endfoot")
    for i, row in enumerate(rows):
        row_end = r"\\*" if len(rows) <= 18 and i < len(rows) - 1 else r"\\"
        print(" & ".join(cell(str(row[key])) for key, _, _ in columns) + row_end)
    print(r"\end{longtable}")
    print()


def copy_numbers():
    datasets = {}
    for row in read("S3_gene_set_copy_numbers.tsv"):
        dataset = datasets.setdefault(row["dataset_id"], row.copy())
        dataset[row["family"]] = row["members"]
        dataset[row["family"] + "_fragments"] = row["fragments"]
    return datasets.values()


def named_proteins():
    patterns = {"ag5": ("venom allergen", "antigen 5"), "pla1": ("phospholipase a1",)}
    rows = read("S5_names_vs_homology.tsv")
    for family, terms in patterns.items():
        candidates = [row for row in rows if row["family"] == family]
        named = [
            row for row in candidates if any(term in row["product"].casefold() for term in terms)
        ]
        counts = Counter(row["status"] for row in named)
        yield {
            "family": family,
            "candidates": len(candidates),
            "named": len(named),
            "included": counts["included"],
            "outside": counts["excluded:outside_clade"],
            "no_signal": counts["excluded:not_secreted"],
            "isoform": counts["excluded:other_isoform"],
        }


def trait_codes():
    for row in read("S8_trait_codes.tsv"):
        for field in ("sting", "chemistry"):
            level = row[f"{field}_level"]
            states = [TERMS.get(state, state) for state in row[field].split("|")]
            row[field] = " / ".join(states)
            if level:
                row[field] += f" ({level})"
        yield row


def main():
    table(
        "S1",
        "BUSCO completeness for the 60 primary proteomes and 13 RefSeq comparison annotations. Percentages use the 5,991-gene hymenopteran lineage.",
        [
            ("dataset_id", "Dataset", 25),
            ("species", "Species", 44),
            ("role", "Sample role", 28),
            ("complete", "Complete (%)", 16),
            ("duplicated", "Duplicated (%)", 17),
            ("fragmented", "Fragmented (%)", 18),
            ("missing", "Missing (%)", 15),
        ],
        read("S1_busco.tsv"),
    )
    table(
        "S2",
        "Assembly identity and BUSCO completeness for ants annotated by both GAGA and RefSeq. The difference is RefSeq minus GAGA in percentage points.",
        [
            ("species", "Species", 40),
            ("refseq_accession", "RefSeq assembly", 33),
            ("pct_gaga_bp_identical", "Identical GAGA bases (%)", 24),
            ("shared_assembly", "Shared assembly", 20),
            ("gaga_complete", "GAGA (%)", 14),
            ("refseq_complete", "RefSeq (%)", 15),
            ("complete_difference", "Difference (pp)", 15),
        ],
        read("S2_gaga_vs_refseq_busco.tsv"),
    )
    table(
        "S3",
        "Family members per sampled dataset. The fragment columns are subsets of the member counts.",
        [
            ("dataset_id", "Dataset", 32),
            ("species", "Species", 54),
            ("role", "Sample role", 23),
            ("ag5", "Ag5", 12),
            ("ag5_fragments", "Ag5 fragments", 16),
            ("pla1", "PLA1", 12),
            ("pla1_fragments", "PLA1 fragments", 16),
        ],
        copy_numbers(),
    )
    table(
        "S4",
        "Locus-level comparison between GAGA and RefSeq on shared assemblies.",
        [
            ("dataset_id", "Dataset", 24),
            ("family", "Family", 14),
            ("gaga_genes", "GAGA genes", 48),
            ("refseq_genes", "RefSeq genes", 49),
            ("class", "Comparison", 30),
        ],
        read("S4_annotation_loci.tsv"),
    )
    table(
        "S5",
        "RefSeq product names and family membership, summarised from the 1,028 protein-level rows in S5_names_vs_homology.tsv. The last four columns classify the proteins whose name matches the family.",
        [
            ("family", "Family", 16),
            ("candidates", "RefSeq hits", 22),
            ("named", "Name matches family", 28),
            ("included", "In family", 20),
            ("outside", "Outside clade", 24),
            ("no_signal", "No signal peptide", 25),
            ("isoform", "Other isoform", 24),
        ],
        named_proteins(),
    )
    table(
        "S6",
        "Gene-family alignments before and after trimming. Gap fraction is the proportion of alignment cells occupied by gaps.",
        [
            ("family", "Family", 24),
            ("version", "Alignment", 40),
            ("sequences", "Sequences", 27),
            ("columns", "Columns", 27),
            ("empty_sequences", "Empty sequences", 25),
            ("gap_fraction", "Gap fraction", 25),
        ],
        read("S6_alignments.tsv"),
    )
    table(
        "S7",
        "Reconciliation event counts and sensitivity. The final four columns count branches with events sensitive to the indicated choice.",
        [
            ("family", "Family", 12),
            ("event", "Event", 19),
            ("robust", "Robust", 13),
            ("terminal", "Terminal", 14),
            ("internal", "Internal", 14),
            ("branches", "Branches", 16),
            ("method", "Method", 14),
            ("root", "Root", 12),
            ("species_tree", "Species tree", 17),
            ("optimum", "Rearrangement", 22),
        ],
        read("S7_reconciliation_events.tsv"),
    )
    table(
        "S8",
        "Sting and venom chemistry codes by species. Parentheses give the taxonomic level of the evidence. The two S8 TSVs give the source keys, evidence notes and full citations.",
        [
            ("dataset_id", "Dataset", 30),
            ("species", "Species", 48),
            ("sting", "Sting (evidence)", 43),
            ("chemistry", "Venom chemistry (evidence)", 48),
        ],
        trait_codes(),
    )
    table(
        "S9",
        "Trait changes and gene events on the corresponding branches. Each family is reported as duplications, robust losses and verified losses, in that order.",
        [
            ("character", "Trait", 18),
            ("branch", "Branch", 15),
            ("label", "Lineage", 38),
            ("from", "From", 16),
            ("to", "To", 21),
            ("tier", "Evidence", 22),
            ("ag5_events", "Ag5", 15),
            ("pla1_events", "PLA1", 15),
        ],
        (
            dict(
                row,
                tier="equivocal" if row["tier"] == "unresolved" else row["tier"],
                **{
                    f"{family}_events": " / ".join(
                        row[f"{family}_{event}"]
                        for event in ("duplications", "robust_losses", "verified_losses")
                    )
                    for family in FAMILIES
                },
            )
            for row in read("S9_trait_change_branches.tsv")
        ),
    )
    table(
        "S10",
        "Baseline counts of internal and terminal branches with at least one genome-verified loss.",
        [
            ("family", "Family", 30),
            ("branches", "Branch type", 40),
            ("total", "Branches", 37),
            ("with_verified_loss", "With a verified loss", 61),
        ],
        read("S10_loss_baseline.tsv"),
    )
    table(
        "S11a",
        "Annotated Ag5 and PLA1 copies in the 11 sampled formicines.",
        [
            ("dataset_id", "Dataset", 36),
            ("species", "Species", 64),
            ("ag5", "Ag5", 34),
            ("pla1", "PLA1", 34),
        ],
        read("S11a_formicine_copies.tsv"),
    )
    table(
        "S11b",
        "The five branches with genome-verified losses in both gene families.",
        [
            ("branch", "Branch", 20),
            ("label", "Lineage", 89),
            ("ag5_verified", "Ag5 losses", 29),
            ("pla1_verified", "PLA1 losses", 30),
        ],
        read("S11b_shared_losses.tsv"),
    )
    table(
        "S12",
        "Gene-set members retained without a predicted signal peptide because the N-terminus is incomplete. Start positions refer to the similarity alignment.",
        [
            ("family", "Family", 12),
            ("dataset_id", "Dataset", 26),
            ("species", "Species", 39),
            ("protein", "Protein", 36),
            ("length_aa", "Length (aa)", 14),
            ("query_start", "Query start", 16),
            ("subject_start", "Subject start", 17),
        ],
        read("S12_flagged_truncated_members.tsv"),
    )
    table(
        "S13",
        "Genome-search verdicts for the 18 cases of whole-family absence from an annotation. The TSV includes the individual candidate loci and their defects.",
        [
            ("dataset_id", "Dataset", 35),
            ("species", "Species", 56),
            ("family", "Family", 21),
            ("busco_complete", "BUSCO complete (%)", 28),
            ("class", "Genome verdict", 29),
        ],
        read("S13_family_absences.tsv"),
    )


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
