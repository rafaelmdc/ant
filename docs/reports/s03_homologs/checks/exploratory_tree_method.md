# Homologue search check: the exploratory tree method

**Question.** Which method can build each family's exploratory tree within the project's time, and does it give the same family as a full IQ-TREE search?

**Answer.** Ag5 keeps the full IQ-TREE search (12 h 16 min; defining split UFBoot 97). None of six faster variants reproduced it: five placed the out-anchor GAPR-1 inside the family, and the sixth left the defining split at SH-like 0.127. For PLA1 (1,035 sequences), IQ-TREE was projected at 12–21 h even on a trimmed alignment. PLA1 therefore uses FastTree on an alignment without its near-empty columns. Its checks are in [family_boundary.md](family_boundary.md). Decided by the user on 20 November 2026 ([PDR, rules for homologue search](../../../decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)).

**Script and data.** In [exploratory_tree_method/](exploratory_tree_method/): the first run's tree and alignment summaries, the second run's progress lines, and the Ag5 tree variants. Scripts: `tree_runtime.py`, `tree_variants.sh` and `compare_trees.py`.

## First full run

Run `s03_homologs/20261119T173357Z` (commit `187515b`, `git_dirty: false`) used the tree settings approved on 19 November: MAFFT `--auto` on all selected candidates plus anchors, then IQ-TREE 2.4.0 with LG/WAG/JTT + G, 1000 ultrafast bootstraps, 8 threads, and no trimming or iteration cap. It was stopped on 20 November at 09:54 UTC (exit 143), as the PLA1 tree started, by the user's decision. Everything before the trees is cached and is reused unchanged by the next run.

The Ag5 tree finished. Its IQ-TREE log is summarised in [first_run_tree.tsv](exploratory_tree_method/first_run_tree.tsv), and its untrimmed alignment in [first_run_columns.tsv](exploratory_tree_method/first_run_columns.tsv):

```
ant_py scripts/s03_homologs/tree_runtime.py logs ag5=<cache entry>/exploratory.log
ant_py scripts/s03_homologs/tree_runtime.py columns ag5=<cache entry>/tree_input.aln
```

The cache entry is `data/cache/s03_homologs/6f43c233…` (the Ag5 tree job of that run).

| | Ag5 |
| --- | --- |
| Sequences | 342 |
| Alignment columns | 2,262 |
| Columns with residues in ≥ 10% of sequences | 359 (16%) |
| Residues in those columns | 94.1% |
| Iterations | 975 |
| Wall time (8 threads) | 12.27 h |
| UFBoot "does not converge" notes | 5 |
| Best log-likelihood by iteration 300 | −64,300.42 |
| Best log-likelihood at the end | −64,291.97 (gain 8.45, 0.013%) |

The defining split of the Ag5 family had UFBoot 97 in that tree.

PLA1 had 1,035 sequences in its tree input (1,031 selected candidates and 4 anchors), three times as many as Ag5, in an alignment of 3,880 columns, with every sequence more than 50% gaps (IQ-TREE warning). On the same settings its tree was extrapolated to take days, and the 9 GB machine was already using its swap.

## Reading

- **The alignments are mostly empty columns.** Fragments and divergent copies each open long gaps, so five-sixths of the Ag5 columns hold residues from fewer than 10% of the sequences, yet they carry only 6% of the residues. IQ-TREE's time grows with the number of alignment patterns.
- **The extra iterations bought almost nothing.** UFBoot's convergence check (Hoang et al. 2018) failed every 100 iterations, so IQ-TREE kept going to iteration 975. After iteration 300, the best tree improved by 0.013% in log-likelihood.

## Second run: trimmed alignment, IQ-TREE capped at 300 iterations

Run `s03_homologs/20261120T100125Z` (commit `ef6f229`, `git_dirty: false`) added trimAl `-gt 0.1` and IQ-TREE `-nm 300`. It was stopped at 10:27 UTC during the Ag5 tree (exit 143), once the speed was measured; its IQ-TREE log was not kept, and the lines read from it are in [second_run_tree_progress.txt](exploratory_tree_method/second_run_tree_progress.txt).

- Trimming took Ag5 from 2,262 to 359 columns (all distinct patterns). ModelFinder took 41 s and again chose WAG+G4.
- Iterations 10 and 20 were reached at 6 min 33 s and 10 min 46 s, about 25 s per iteration against about 45 s untrimmed. Trimming made each iteration only about 1.8 times faster, because much of an iteration's work is tree rearrangement over 342 sequences and updating 1000 bootstrap trees.
- Projection: Ag5 about 2 h for 300 iterations. PLA1 has 1,035 sequences and 704 trimmed columns (a trial of the same MAFFT and trimAl commands on its tree input), so each iteration would be roughly 6–10 times slower: about 12–21 h, too long for the project's schedule.

## Decision

The first decision (20 November, morning) was FastTree for both families on a gap-trimmed alignment, validated on Ag5 against the first run's IQ-TREE family. It was revised the same day, after it failed that validation (next section).

The final decision (by the user, 20 November) is a tree method per family (`exploratory_method`):

- **Ag5: IQ-TREE**, the first run's tree. The command and cache key are unchanged, so the 12-hour tree is reused, not rebuilt (cache entry `6f43c233…`; a test pins the key).
- **PLA1: FastTree 2.2.0** (Price et al. 2010), LG + gamma, single-threaded and seeded (`exploratory_fasttree_args`). It runs on an alignment from which near-empty columns are removed: trimAl 1.5.1 `-gt 0.1`, `exploratory_trim_gap`; Capella-Gutiérrez et al. 2009. Only near-empty columns go, because aggressive automated filtering often worsens single-gene trees (Tan et al. 2015). The defining split needs SH-like support ≥ 0.95 (`min_sh_support`).
- **Limitation:** PLA1 has no full IQ-TREE reference. FastTree finds less likely trees than IQ-TREE (Zhou et al. 2018), and on Ag5 its error was at the family boundary, next to an out-anchor. The PLA1 cross-check and boundary measurements are in [family_boundary.md](family_boundary.md).

Alternatives considered:

- IQ-TREE for PLA1 too: 12–21 h projected with trimming, and longer untrimmed, with the machine fully loaded.
- Dropping GAPR-1 as an Ag5 out-anchor so that FastTree passes: rejected, because it changes the rule after seeing the result.

## Validation on Ag5

The third run (`logs/s03_homologs/20261120T103611Z/`, commit `6bca33f`, clean tree) built the Ag5 FastTree tree in seconds and then stopped at the family rule: GAPR-1 (Q9H4G4, an out-anchor) sits inside the in-anchors' group, so the step exits with an anchor error (exit 2). **FastTree failed the validation.**

To see whether a modest change would pass, `scripts/s03_homologs/tree_variants.sh` built six more Ag5 trees from the same alignments and scored each against the first run's IQ-TREE tree (cache entry `6f43c233…`; 151 members, defining UFBoot 97) with `scripts/s03_homologs/compare_trees.py`. Results are in [`exploratory_tree_method/ag5_variants/variants.tsv`](exploratory_tree_method/ag5_variants/variants.tsv).

| Variant | Alignment | Wall time | Result | Smallest test side holding the reference family |
| --- | --- | --- | --- | --- |
| FastTree `-lg -gamma` | trimmed (359 columns) | 10 s | anchor error, Q9H4G4 | 162 leaves, holds Q9H4G4 |
| FastTree `-lg -gamma` | untrimmed (2,262 columns) | 38 s | anchor error, Q9H4G4 | 162, holds Q9H4G4 |
| FastTree, slower search (`-spr 4 -mlacc 2 -slownni`) | trimmed | 20 s | 145 members, all within the 151 (Jaccard 0.96); defining SH-like 0.127, below 0.95 | 162, holds Q9H4G4 |
| FastTree, slower search | untrimmed | 89 s | anchor error, Q9H4G4 | 162, holds Q9H4G4 |
| IQ-TREE `--fast`, SH-aLRT 1000 | trimmed | 49 s | anchor error, Q9H4G4 | 199, holds Q9H4G4 |
| IQ-TREE standard search, SH-aLRT 1000, no UFBoot | trimmed | 1 h 23 min (8 threads) | anchor error, Q9H4G4 | 162, holds Q9H4G4 |

Reading:

- **No faster tree reproduces the reference.** In five the difference is the same: GAPR-1 branches just inside the in-anchors' group instead of just outside it. The sixth keeps GAPR-1 out, but loses six of the 151 members and leaves the defining split at SH-like 0.127.
- **The family's contents are stable.** In five of the six trees, the 151 reference members and the two in-anchors share a 162-leaf group with GAPR-1. The reference tree has the same 162-leaf group too, and its strongly supported 153-leaf family sits inside it.
- **The standard IQ-TREE search does not fix it on the trimmed alignment.** Its best tree (log-likelihood −52,928.666) keeps GAPR-1 inside. The only tree that puts GAPR-1 outside with a supported defining split is the full IQ-TREE search with UFBoot on the untrimmed alignment, which took 12 h 16 min.

## Fourth run: the final method

Run `logs/s03_homologs/20261120T144042Z/` (commit `8af87e3`, clean tree) took about 7 minutes and succeeded. Ag5's tree was a cache hit on `6f43c233…`, the first run's IQ-TREE tree, and only PLA1's FastTree tree was built.

| Family | Method | Selected for the tree | Family members | Defining support | Weakly supported |
| --- | --- | --- | --- | --- | --- |
| Ag5 | IQ-TREE, UFBoot | 338 | 151 | 97 (≥ 95) | no |
| PLA1 | FastTree, SH-like | 1,031 | 138 | 1.0 (≥ 0.95) | no |

No out-anchor fell inside either family.
