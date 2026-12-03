# s05_gene_trees: Gene trees (report step 6)

## Purpose

Builds the Ag5 and PLA1 gene trees by maximum likelihood, Bayesian inference and neighbour-joining, as the proposal's gene-tree step asks ([#15](https://github.com/rafaelmdc/ant/issues/15)). It also finds the nodes that depend on alignment trimming and the nodes all three methods recover, tests hypotheses with the AU test, and roots the trees for reconciliation.

## Inputs

- `results/s04_alignment/<family>/{untrimmed,gappyout,automated1}.aln` and `names.tsv` (the alignment step).
- `data/inventory/download_manifest.tsv`: each dataset's role (ant or outgroup) and subfamily.
- `config/au_hypotheses.tsv`: the hypotheses tested, one row per family and hypothesis. A clade is a rule over the download manifest, `role=` or `subfamily=`, with commas for several values, or a list of copies by protein ID: inline (`tips=`) or in a file of `config/au_clades/` (`clade_file=`; a `protein` column, with copy number and species for the reader). Every listed copy must be in the gene set. Each tip's row is that of its own annotation, dataset and source: the 13 comparison ants have a GAGA and a RefSeq row under one dataset ID.
- `config/params.toml`: `[s05_gene_trees]`, `global.seed`, `global.threads`.

## Method

All tools saw the safe taxon names of the alignment; tables and trees were written back with the gene-set names.

**Maximum likelihood.** IQ-TREE 2.4.0 (Minh et al. 2020) inferred a tree for each of the three alignments of each family. ModelFinder (Kalyaanamoorthy et al. 2017) chose the model by BIC among the matrices MrBayes can also use, LG, WAG, JTT, Dayhoff, VT, Blosum62, cpREV and rtREV (`iqtree_mset`), with equal rates, invariant sites, gamma or both (`iqtree_mrate`) and the matrices' own amino-acid frequencies (`iqtree_mfreq`). Support came from 1000 ultrafast bootstraps (`ufboot`; Hoang et al. 2018) and 1000 SH-aLRT replicates (`alrt`; Guindon et al. 2010). A node with UFBoot below 95 (`min_ufboot`) or SH-aLRT below 80 (`min_alrt`) was taken as unresolved.

**Neighbour-joining.** On the `gappyout` alignment, ML distances under ModelFinder's matrix (phangorn 2.12.1; Schliep 2011) gave an NJ tree (ape 5.8-1; Paradis & Schliep 2019) with 1000 bootstrap replicates (`nj_bootstrap`).

**Bayesian inference.** MrBayes 3.2.9 (Ronquist et al. 2012) ran on the `gappyout` alignment (`mrbayes_alignment`) with ModelFinder's model for it, fixed: the same matrix, and invariant sites and four gamma categories as chosen. Two runs of four chains each (`mrbayes_runs`, `mrbayes_chains`) started from the ML tree, each chain with 5 random perturbations (`mrbayes_nperts`). Trees were sampled every 500 generations (`mrbayes_samplefreq`), and the runs were compared every 5000 (`mrbayes_diagnfreq`), discarding the first 25% (`mrbayes_burninfrac`). A run stopped when the average standard deviation of split frequencies fell below 0.01 (`max_asdsf`), or at the generation cap of its family (`mrbayes_ngen`), set from a timed pilot for 3 hours (`mrbayes_budget_hours`). The run counted as converged when it ended with ASDSF below 0.01 and every parameter's ESS above 200 (`min_ess`). The consensus kept every split compatible with the majority, with its posterior probability. The eight chains ran in parallel (`mb-mpi`, `mrbayes_processes`), with the BEAGLE 3.1.2 library for the likelihood.

**Comparisons.** The three ML trees of a family were compared by Robinson–Foulds distance. A split of the `gappyout` ML tree was alignment-sensitive when the `untrimmed` or `automated1` ML tree lacked it. A split was robust when it was resolved in the `gappyout` ML tree and present in both the MrBayes consensus and the NJ tree.

**AU tests.** For each hypothesis, IQ-TREE found the best tree with the hypothesis's clade constrained to be monophyletic. The AU test (Shimodaira 2002; 10,000 RELL replicates, `au_replicates`) compared it with the unconstrained `gappyout` ML tree. The hypothesis was rejected at p < 0.05 (`au_alpha`). The hypotheses: all ant copies form one clade, and, for each subfamily with copies from at least 3 species in the family (`au_min_species`; `cli.py subfamilies`), its copies form one clade. Each family also has one venom hypothesis, chosen by the user from the trees (post hoc) and given as a list of copies (`clade_file=`): for Ag5, the 12 copies of the Sol i 3 lineage form one clade; for PLA1, the Ves v 1 model joins the 71 ant copies of the Sol i 1 lineage.

**Rooting.** The outgroup copies were the members from the four outgroup species. The `gappyout` ML tree was rooted on them when they formed one side of a split. It was also rooted at the midpoint of its longest path. If the two roots differed, both rooted trees were kept for reconciliation; if the outgroup copies did not form one side, the ML tree had the midpoint root only. When the ML tree split the outgroup copies and the AU test did not reject the constraint named by `rooting_constraint` (all ant copies form one clade), its constrained tree was rooted on them as well. For each outgroup species, the step recorded whether its copies form one side of a split, and the smallest side holding them and at least one other tip, with its support.

**Fig. A5 (pipeline Fig. 2) and Fig. A6 (pipeline Fig. S2)** (`figure.sh`, after the run). Each family's ML tree of `gappyout` is drawn with its first root (outgroup when the outgroup copies are one side, else midpoint), tips coloured by subfamily (the Figs. A1–A2 (pipeline Fig. S1) colours), robust nodes as dots (open when alignment-sensitive), and the copies that model the venom references starred. A reference's model is the member with the highest blastp bitscore against it in each annotation of the reference's own species (`venom.py`); for Sol i 3 and Sol i 1 these are the *S. invicta* models the homologue search checks.

## Decisions

- MrBayes on one alignment, with a fixed model, starting trees from the ML tree, and a time cap — chosen by the user on 20 November 2026 to keep MrBayes within a few hours per family (PDR, the rules for the alignment and gene trees); the ML trees remain the primary trees.
- ModelFinder limited to models MrBayes can run — so both methods use the same model.
- Rooting on all outgroup copies — *Apis* has neither family and *Nasonia* has no PLA1, so the proposal's *Apis*/*Nasonia* root is not available.
- `mb-mpi` with eight processes on four cores — one process per chain; MPI counts hardware threads as slots (`--use-hwthread-cpus`).

## Outputs

In `results/s05_gene_trees/<family>/`:

- `ml_<version>.treefile` and `ml_<version>.iqtree`: the ML tree and IQ-TREE report of each alignment; labels `SH-aLRT/UFBoot`.
- `nj.treefile`: the NJ tree, labelled with bootstrap percentages.
- `bayes.con.tre`: the MrBayes consensus, labelled with posterior probabilities.
- `mrbayes_diagnostics.tsv`: generations, stop reason, ASDSF, minimum ESS, maximum PSRF, converged.
- `rf.tsv`: Robinson–Foulds distances between the three ML trees.
- `sensitive_splits.tsv`: each split of the `gappyout` ML tree, and which versions lack it.
- `robust_nodes.tsv`: each split of the `gappyout` ML tree, with its supports in the three methods.
- `au.tsv`: AU test of each hypothesis.
- `rooting.tsv` and `rooted_<outgroup|midpoint|outgroup_constrained>.treefile`: the root decision and the rooted trees.
- `outgroup_placement.tsv`: per outgroup species, whether its copies form a clade, and their nearest relatives with support.

## Run

`make s05` (after `make s04`). The generation caps `mrbayes_ngen` must first be set from the pilot:

- `make pilot-s05` (`pilot/pilot.sh data/interim/s05_gene_trees_pilot [GENERATIONS [MINUTES]]`) times MAFFT, IQ-TREE and a short MrBayes run per family ([pilot report](../../docs/reports/s05_gene_trees/checks/mrbayes_pilot.md)).

- `make checks-s05` (the run in `results/`, by its `.done`) checks a finished run: every tree holds exactly the gene set, every listed root has its tree, the robust-node table matches its trees, and MrBayes stopped by its rule or cap. It also checks that the two MrBayes runs agree on every robust node (split-frequency SD between runs at most `max_split_sd`, from MrBayes's `.parts` and `.tstat`; `agreement.py`), and writes `checks/robust_agreement/<family>.tsv` (per robust node) and `<family>_by_support.tsv` (the SD of all sampled splits by posterior class). It exits 1 on any failure.

`make fig-2` (`figure.sh` into `docs/reports/s05_gene_trees/figures/fig_2`) draws Fig. A5 (Ag5) and Fig. A6 (PLA1) from the last run, with the tables they were drawn from.
