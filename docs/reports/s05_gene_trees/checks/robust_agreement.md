# Gene-tree check: do the two MrBayes runs agree on the robust nodes?

**Question** (21 November 2026): both MrBayes runs stopped at their 3-hour cap without reaching the convergence target. Final ASDSF was 0.040 for Ag5 and 0.056 for PLA1, against a target of 0.01. ASDSF averages over every split sampled at 10% or more in either run, weak ones included. Do the two runs still agree on the nodes this study interprets, the robust nodes ([PDR, rules for the alignment and gene trees](../../../decision-record.md#alignment-and-gene-tree-rules-report-step-6-pipeline-s04-s05))?

**Answer.** Mostly, but not fully: the two runs agree on 33 of 40 robust Ag5 nodes and 51 of 53 robust PLA1 nodes.
- **Agree:** the split-frequency standard deviation (SD) between runs is at most 0.01 (`max_split_sd`).
- **Disagree (7 Ag5, 2 PLA1):** each clade is recovered by both runs, with a posterior of at least 0.85 in each run for Ag5 and at least 0.95 for PLA1. The runs disagree on how strong the support is, not on whether the clade exists.

The check therefore fails, as it should. The user decided (21 November 2026) to keep the 0.01 bar and report these nodes, rather than relax the check after seeing the results. Their clades stand on the ML and NJ evidence. Their posterior probabilities are imprecise, and no conclusion rests on them.

The high ASDSF comes from the weak splits. Splits with a posterior of at least 0.95 have a mean SD of 0.003 (Ag5) and 0.002 (PLA1). Splits below 0.95 have a mean SD of 0.05–0.11.

**Script and data.** `scripts/s05_gene_trees/checks.py` with `agreement.py`, on run `s05_gene_trees/20261121T035155Z`. The MrBayes runs are those of `20261120T224648Z`, reused from the cache. The script reads MrBayes's split tables (`mb.nex.parts`, `mb.nex.tstat`, written by `sumt`). Data in [`robust_agreement/`](robust_agreement/):
- `<family>.tsv`: each robust node with its posterior, its SD between runs, and its minimum and maximum over the two runs;
- `<family>_by_support.tsv`: the SD of all sampled splits by posterior class.

## Method

For each robust node, the split was found in MrBayes's partition table on either side; MrBayes writes the side without the first taxon. The script took its posterior (the mean of the two runs' frequencies) and the SD of the two frequencies (|f₁ − f₂| / √2). It also took the minimum and maximum frequency over the two runs.

The bar of 0.01 means the two runs' frequencies differ by at most 0.014. It is the same as the ASDSF target, applied to one split instead of to the average.

## Results

| Family | Robust nodes | SD ≤ 0.01 | Posterior 1.0 in both runs | Posterior ≥ 0.95 in both runs | Largest SD | Lowest posterior |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 40 | 33 | 28 | 34 | 0.064 | 0.88 |
| PLA1 | 53 | 51 | 41 | 53 | 0.015 | 0.96 |

### The nodes above the bar

**Ag5.** The "Posterior" column is the mean of the two runs, with each run's value in brackets.

| Tips | Species | Annotations | Posterior (each run) | SD | UFBoot | SH-aLRT | NJ bootstrap |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: |
| 2 | *Pseudomyrmex gracilis*, *P. spinicola* | GAGA + RefSeq | 0.95 (0.91–1.00) | 0.064 | 100 | 98.7 | 98 |
| 2 | *Stigmatomma* sp. | GAGA | 0.94 (0.91–0.97) | 0.045 | 100 | 88.0 | 70 |
| 6 | *Stictoponera bicolor*, *Typhlomyrmex rogenhoferi* | GAGA | 0.88 (0.85–0.91) | 0.041 | 97 | 87.1 | 24 |
| 2 | *Leptanilla* sp. | GAGA | 0.89 (0.88–0.90) | 0.015 | 100 | 83.0 | 69 |
| 7 | *Leptanilla* sp. | GAGA | 0.95 (0.94–0.96) | 0.014 | 98 | 81.9 | 56 |
| 2 | *Harpegnathos saltator*, *Megaponera analis* | GAGA | 0.97 (0.96–0.98) | 0.010 | 99 | 93.1 | 64 |
| 4 | four *Temnothorax* species | GAGA + RefSeq | 0.97 (0.96–0.97) | 0.010 | 95 | 98.9 | 94 |

**PLA1.**

| Tips | Species | Annotations | Posterior (each run) | SD | UFBoot | SH-aLRT | NJ bootstrap |
| ---: | --- | --- | --- | ---: | ---: | ---: | ---: |
| 6 | *Lasius flavus*, *Nylanderia fulva*, *Oecophylla smaragdina*, *Prenolepis imparis* | GAGA + RefSeq | 0.96 (0.95–0.97) | 0.015 | 99 | 88.4 | 45 |
| 2 | *Megaponera analis* | GAGA | 0.99 (0.98–0.99) | 0.012 | 100 | 86.7 | 97 |

([ag5.tsv](robust_agreement/ag5.tsv), [pla1.tsv](robust_agreement/pla1.tsv); full tip names there.)

### Where the ASDSF comes from

| Family | Posterior class | Splits | Mean SD | Largest SD |
| --- | --- | ---: | ---: | ---: |
| Ag5 | ≥ 0.95 | 52 | 0.003 | 0.064 |
| Ag5 | 0.50–0.95 | 48 | 0.047 | 0.210 |
| Ag5 | 0.10–0.50 | 108 | 0.050 | 0.264 |
| PLA1 | ≥ 0.95 | 62 | 0.002 | 0.015 |
| PLA1 | 0.50–0.95 | 34 | 0.109 | 0.329 |
| PLA1 | 0.10–0.50 | 60 | 0.080 | 0.329 |

([ag5_by_support.tsv](robust_agreement/ag5_by_support.tsv), [pla1_by_support.tsv](robust_agreement/pla1_by_support.tsv).) The classes use the posterior averaged over the two runs, so a split frequent in only one run falls in a lower class.

## Interpretation

- **The runs agree where the support is strong.** The well-supported splits differ between runs by a few thousandths on average. The weak splits, which this study does not interpret, drift by 0.05–0.11 and raise the ASDSF. MrBayes's authors accept an ASDSF up to 0.05 when "less concerned with accurate estimates of the probability of poorly supported groups" (Ronquist, MrBayes course; see Sources). Ag5's 0.040 is within that range; PLA1's 0.056 is just above it.
- **The 9 nodes above the bar are recovered clades with imprecise posteriors.** Every one is recovered by both runs, resolved in the ML tree and present in the NJ tree. For three of them, the run range straddles 0.95, so whether they count as strongly supported by MrBayes depends on the run: *Pseudomyrmex* (0.91–1.00), the *Stigmatomma* pair (0.91–0.97) and the *Leptanilla* group of 7 (0.94–0.96). The *Stictoponera*–*Typhlomyrmex* group and the *Leptanilla* pair are below 0.95 in both runs, so they are moderately supported either way. The *Harpegnathos*–*Megaponera* pair, the *Temnothorax* group and both PLA1 nodes are at or above 0.95 in both runs.
- **Several are recent duplications.** Three are copies from one species (*Stigmatomma*, *Leptanilla* twice) or from two ectatommines (*Stictoponera*, *Typhlomyrmex*). The branching order of recent copies is hard to resolve on 120 `gappyout` columns.
- **What the report may not say.** It may not say that MrBayes converged. It may not treat a posterior below about 0.95 as evidence by itself, or compare two posteriors as if their difference meant something. Making the posteriors precise needs about 16 times the samples, since Monte Carlo error falls with the square root of the number of samples: about 40 hours per family on this machine.

## Sources

- Ronquist F et al. (2012). MrBayes 3.2: efficient Bayesian phylogenetic inference and model choice across a large model space. *Syst Biol* 61:539–542. [doi:10.1093/sysbio/sys029](https://doi.org/10.1093/sysbio/sys029)
- Ronquist F. Introduction to MrBayes (course slides): run until the ASDSF is below 0.01, or 0.05 if less concerned with the probabilities of poorly supported groups. [slides](https://www2.slideshare.net/FredrikRonquist/mrbayesintrobig4ws20161010)
- Whidden C, Matsen FA (2015). Quantifying MCMC exploration of phylogenetic tree space. *Syst Biol* 64:472–491. Quotes the MrBayes 3.2 manual: below 0.01 is a very good indication of convergence, and 0.01–0.05 may be adequate depending on the purpose. [arXiv:1405.2120](https://arxiv.org/abs/1405.2120)
