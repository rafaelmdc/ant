# Do the analyses behind a robust duplication duplicate the same copies? (post hoc)

**Status.** Post hoc: the mismatch was noticed in the review of the finished run, and the check was added afterwards (user decision, 23 November 2026). It runs no tool, and changes no rule and no count.

**Question.** The robust rule compares the number of duplications on a branch. Do the analyses that reach the robust count duplicate the same gene copies?

**Answer.**
- **PLA1:** yes. All 24 robust duplications have the same copies below them in every analysis, split the same way.
- **Ag5:** 38 of 48 (4 of 6 on internal branches, 34 of 42 on terminal branches); 35 of them are also split the same way.
- **The two deepest robust Ag5 duplications are not the same duplication in all analyses.** Copies on the two sides:

| Analysis | All ants except *Leptanilla* | Formicoids except Dorylinae |
| --- | --- | --- |
| Notung, midpoint root, either species tree | 15 and 28 | 12 and 48 |
| Notung, ant-clade root, either species tree | 28 and 80 | 12 and 53 |
| GeneRax, concatenated | 5 and 32; 37 and 69 | 6 and 15 |
| GeneRax, ASTRAL | 4 and 104; 33 and 71 | 6 and 15 |

- The other 8 are on the terminal branches of *Leptanilla* (3 of 12), *Nasonia* (2 of 5), *Vollenhovia* (1 of 2) and *Wasmannia* (2 of 4). There the copies that differ belong to one species, so the branch of the duplication is not in doubt.

**Method.** In the gene tree of each analysis (Notung rearranged, GeneRax), each node was mapped to the smallest species clade holding its copies' species, and is a duplication when a child maps to the same clade. The duplications on every branch were confirmed to number those of the run. For each branch with a robust duplication, those found in every analysis with the same copies below them were counted, and those whose two sides also agree. Losses were not compared: they have no copies to compare.

**Script.** `scripts/s08_reconciliation/identity.py`, on the report's [trees](../trees/) and tables. Run by `make duplication-identity-s08`.

**Data.** [summary.tsv](duplication_identity/summary.tsv); [branches.tsv](duplication_identity/branches.tsv), per branch with a robust duplication; [sides.tsv](duplication_identity/sides.tsv), the copies on each side per analysis.
