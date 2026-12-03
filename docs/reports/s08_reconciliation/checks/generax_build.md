# Which GeneRax build works, and what does it do with partitions and roots?

**Question.** Does the installed GeneRax 2.1.3 run, does it use a partitioned substitution model, and can it be given a root?

**Answer.**
- The build in `ant-phylo` (`hf316886_3`) crashes on every input, including a simulated family without gaps or errors. Other users report the same crash for GeneRax 2.1.3 ([GeneRax user group](https://groups.google.com/g/generaxusers/c/ylGauddL2nw)). An earlier build of the same version (`h103dbdd_1`) works, and is installed in its own environment, `ant-generax`. `ant-phylo` was not changed, since its lock file is part of the key of the cached trees of the homologue search and the gene trees.
- **Partitions are not honoured.** GeneRax reads a partition file without an error or a warning, and uses its first model for every site: a file with JC first scores exactly as JC alone, and one with GTR+G first exactly as GTR+G alone. The step therefore uses one model and refuses partition files.
- **The root cannot be given.** Started from a tree rooted on the duplication and from one rooted on a single copy, GeneRax returns the same events. It chooses the root by likelihood.
- **Losses in species without copies are counted.** With two copies removed from one species and one from its sister, GeneRax reports the two losses this implies.

**Script.** `scripts/s08_reconciliation/generax_build.sh` (simulated family: `generax_toy.py`; eight species, one duplication, 900 sites). Run by `make generax-build-s08`.

**Data.** [generax_build/results.tsv](generax_build/results.tsv): per environment and test, the exit status (134 and 139 are crashes), the event counts and the final log-likelihoods (sequence, reconciliation).

**Timing.** While planning, before the rules were written, both tools were timed on the real alignments with the species labels of the copies shuffled, and no events were read: GeneRax took 108 s (Ag5) and 97 s (PLA1), Notung's rearrangement 0.5 s each. Those runs were not kept.
