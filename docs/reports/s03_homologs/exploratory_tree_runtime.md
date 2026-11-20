# Step 3 exploratory tree: runtime, trimming and FastTree

Why the exploratory tree trims near-empty columns and uses FastTree instead of IQ-TREE (decided by the user, 20 November 2026; [PDR, Step 3 rules](../../../PDR.md#step-3-rules)), and the check that FastTree gives the same Ag5 family.

## First full run

Run `s03_homologs/20261119T173357Z` (commit `187515b`, `git_dirty: false`) used the tree settings approved on 19 November: MAFFT `--auto` on all selected candidates plus anchors, then IQ-TREE 2.4.0 with LG/WAG/JTT + G, 1000 ultrafast bootstraps, 8 threads, and no trimming or iteration cap. It was stopped on 20 November at 09:54 UTC (exit 143), as the PLA1 tree started, by the user's decision. Everything before the trees is cached and is reused unchanged by the next run.

The Ag5 tree finished. Its IQ-TREE log is summarised in [first_run_tree.tsv](first_run_tree.tsv), and its untrimmed alignment in [first_run_columns.tsv](first_run_columns.tsv):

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

Run `s03_homologs/20261120T100125Z` (commit `ef6f229`, `git_dirty: false`) added trimAl `-gt 0.1` and IQ-TREE `-nm 300`. It was stopped at 10:27 UTC during the Ag5 tree (exit 143), once the speed was measured; its IQ-TREE log was not kept, and the lines read from it are in [second_run_tree_progress.txt](second_run_tree_progress.txt).

- Trimming took Ag5 from 2,262 to 359 columns (all distinct patterns). ModelFinder took 41 s and again chose WAG+G4.
- Iterations 10 and 20 were reached at 6 min 33 s and 10 min 46 s, about 25 s per iteration against about 45 s untrimmed. Trimming made each iteration only about 1.8 times faster, because much of an iteration's work is tree rearrangement over 342 sequences and updating 1000 bootstrap trees.
- Projection: Ag5 about 2 h for 300 iterations. PLA1 has 1,035 sequences and 704 trimmed columns (a trial of the same MAFFT and trimAl commands on its tree input), so each iteration would be roughly 6–10 times slower: about 12–21 h, too long for the project's schedule.

## Decision

- Remove columns with residues in fewer than 10% of the sequences (trimAl 1.5.1 `-gt 0.1`, `exploratory_trim_gap`; Capella-Gutiérrez et al. 2009). Only near-empty columns go, because aggressive automated filtering often worsens single-gene trees (Tan et al. 2015).
- Build the tree with FastTree 2.2.0 (Price et al. 2010), LG + gamma, single-threaded and seeded (`exploratory_fasttree_args`), from the `ant-busco` lock. The defining split needs SH-like support ≥ 0.95 (`min_sh_support`). SH-like supports tend to be higher than bootstraps, so the threshold is strict.
- Validate on Ag5 against the IQ-TREE family of the first run; if FastTree passes, PLA1 uses it with no second check, a stated limitation. FastTree finds less likely trees than IQ-TREE (Zhou et al. 2018).

Alternatives considered: keeping IQ-TREE (days for PLA1, and the memory risk), IQ-TREE with trimming and a 300-iteration cap (measured above: about a day in all), and IQ-TREE for Ag5 with FastTree for PLA1 (two methods, and Ag5's tree could not be rebuilt in under 12 h).

## Validation on Ag5

To be filled from the third run: FastTree's Ag5 family against the IQ-TREE family of the first run (cache entry `6f43c233…`), by `scripts/s03_homologs/compare_trees.py`.
