# Step 3 exploratory tree: runtime and gap trimming

Why the exploratory tree gained gap trimming and an iteration cap (decided 20 November 2026; [PDR, Step 3 rules](../../../PDR.md#step-3-rules)).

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

## Decision

- Remove columns with residues in fewer than 10% of the sequences (trimAl 1.5.1 `-gt 0.1`, `exploratory_trim_gap`; Capella-Gutiérrez et al. 2009). Only near-empty columns go, because aggressive automated filtering often worsens single-gene trees (Tan et al. 2015).
- Stop IQ-TREE after at most 300 iterations (`-nm`, `exploratory_max_iterations`), which allows three UFBoot convergence checks. Supports are still reported at the cap.
- IQ-TREE, the models, UFBoot and the 95% support rule are unchanged. Both families' trees are rebuilt with these settings, because they are part of the tree's cache key.

Alternatives considered: keeping the settings (days for PLA1, and the memory risk), the cap alone (about a day in all), and FastTree 2 with SH-like support (under an hour, but a different support measure and threshold, and a less accurate topology).
