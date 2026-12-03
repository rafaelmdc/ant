# Guide to the repository

This repository holds everything behind the report *Losing the sting, keeping the toxin? Duplication and loss of the venom allergen genes antigen 5 and phospholipase A1 across ants* ([as submitted](https://github.com/rafaelmdc/ant/releases/tag/v1.0-submitted)). This guide follows the report: the table below takes the twelve steps of its Methods in order and points each one to the figures and tables it produced, to a detailed report of the step, and to the code and run records behind it. Every number and decision in the report can be traced from here.

## The twelve steps

Each step was run as one or more scripted pipeline steps (`s00` to `s11`, with `s10b`), whose names do not follow the report's numbering; the last column gives them. The detailed reports keep their pipeline folder names. "Fig." and "Table" refer to the report: main Figures 1–10 and Tables 1–5, appendix Figures A1–A18 and supplementary Tables S1–S13. Figure 1 of the report gives the same steps as a diagram.

| Step | What it did | In the report | Detailed report | Code and run |
| --- | --- | --- | --- | --- |
| **1 Sample** | Chose 56 ants from 12 subfamilies and four outgroups, took their genomes and annotations from GAGA or RefSeq, and checked every download against its published checksum. | Table 1 | [sample](reports/s00_preparation/README.md), [download](reports/s01_download/README.md) | [s00_preparation](../scripts/s00_preparation/), [s01_download](../scripts/s01_download/); runs `20261117T194345Z`, `20261117T212152Z` |
| **2 Annotation quality** | Measured gene-set completeness with BUSCO and compared the two annotations of the 13 ants annotated by both GAGA and RefSeq. | Fig. 4, Tables S1, S2, S4 | [BUSCO completeness](reports/s02_busco_qc/README.md), [assembly identity](reports/s01_download/README.md), [annotation comparison](reports/s03_homologs/README.md) | [s02_busco_qc](../scripts/s02_busco_qc/), with parts of [s01_download](../scripts/s01_download/) and [s03_homologs](../scripts/s03_homologs/); run `20261118T201132Z` |
| **3 Homologue search** | Searched every proteome with the venom allergens Sol i 3 and Sol i 1 and kept secreted candidates with the family domain. | Fig. 2, Tables 2, S5, S12 | [Ag5 and PLA1 gene sets](reports/s03_homologs/README.md) | [s03_homologs](../scripts/s03_homologs/); run `20261120T150035Z` |
| **4 Family delimitation** | Defined each family as the tree clade holding both venom allergens and neither human non-venom relative. | Fig. 4, Figs. A1–A2, Table S3 | [Ag5 and PLA1 gene sets](reports/s03_homologs/README.md) | [s03_homologs](../scripts/s03_homologs/); run `20261120T150035Z` |
| **5 Species trees** | Inferred the species tree from BUSCO genes, by concatenation and by a coalescent-based method (ASTRAL). | Fig. 5, Figs. A3–A4 | [BUSCO species tree](reports/s07_species_tree/README.md) | [s07_species_tree](../scripts/s07_species_tree/); run `20261122T172112Z` |
| **6 Gene trees** | Aligned each family and inferred maximum-likelihood, Bayesian and neighbour-joining gene trees, keeping the nodes all three recover. | Fig. 6, Figs. A5–A6, Table S6 | [alignments](reports/s04_alignment/README.md), [gene trees](reports/s05_gene_trees/README.md) | [s04_alignment](../scripts/s04_alignment/), [s05_gene_trees](../scripts/s05_gene_trees/); runs `20261120T191238Z`, `20261121T151041Z` |
| **7 Protein or nucleotides** | Tested codon saturation and chose between protein and nucleotide gene trees by their fit to the species tree. | Fig. 7 | [protein vs nucleotide signal](reports/s06_codon_signal/README.md) | [s06_codon_signal](../scripts/s06_codon_signal/); run `20261122T234812Z` |
| **8 Reconciliation** | Inferred duplications and losses with Notung and GeneRax on both species trees under every root, keeping the events all analyses agree on. | Fig. 8, Figs. A7–A10, Table S7 | [duplications and losses](reports/s08_reconciliation/README.md) | [s08_reconciliation](../scripts/s08_reconciliation/); run `20261123T193704Z` |
| **9 Genome checks** | Searched the genome assemblies for every inferred loss and repeated the analysis with the four missed copies found. | Figs. 3, 9, Figs. A11–A14, Table S13 | [losses checked in the genomes](reports/s09_loss_verification/README.md) | [s09_loss_verification](../scripts/s09_loss_verification/); runs `20261124T002121Z` and the repeat `s09_loss_verification_rerun/20261124T003520Z` |
| **10 Sting and venom** | Coded each species' sting and venom chemistry from the literature, with the evidence level and source of every code. | Table S8 | [sting and venom coding](reports/s10_trait_evolution/README.md) | [s10_trait_evolution](../scripts/s10_trait_evolution/); run `20261126T010413Z` |
| **11 Ancestral states** | Reconstructed the sting and venom chemistry on the species tree with Mk models and 500 stochastic maps. | Fig. 10, Figs. A15–A18 | [sting and venom chemistry on the tree](reports/s10b_ancestral_states/README.md) | [s10b_ancestral_states](../scripts/s10b_ancestral_states/); run `20261129T163044Z` |
| **12 Synthesis** | Compared Ag5 with PLA1 and tested every conclusion under every alternative method choice. | Tables 4, 5, S9, S10, S11a, S11b | [Ag5 against PLA1](reports/s11_synthesis/README.md) | [s11_synthesis](../scripts/s11_synthesis/); run `20261129T165456Z` |

The key resources (Table 3) are listed in [config/](../config/) and the environment files in [envs/](../envs/). Each run's record, `logs/<step>/<run>/provenance.json`, gives the code version, parameters, software environments and input checksums. Earlier or failed runs are recorded too and are named in each detailed report; two superseded species-tree runs of 22 November (`s07_species_tree/20261122T134945Z` and `20261122T171102Z`) are not committed because their records exceed the repository's file-size limit. The [index of detailed reports](reports/README.md) gives the method checks of each step and how every report is laid out.

The report's main Figures 1–10 are drawn by the scripts in [paper/figure-src/](../paper/figure-src/) ([guide to paper/](../paper/README.md)) (folders `methods-1` to `methods-3` are the report's Figures 1–3, and `figure-1` to `figure-7` its Figures 4–10), and the full supplementary tables S1–S13 are the TSV files in [paper/supplement/](../paper/supplement/README.md). The appendix figures A1–A18 are the step figures in `docs/reports/*/figures/`.

## Glossary

The detailed reports and tables use the report's terms; where a table column keeps an older pipeline name, it is given here.

- **Robust node.** A gene-tree node resolved in the maximum-likelihood tree of the gappyout alignment (SH-aLRT ≥ 80 and UFBoot ≥ 95) and present in both the Bayesian and the neighbour-joining tree (report, Fig. 6).
- **Robust event.** A duplication or loss placed on the same branch by both reconciliation methods, on both species trees, under every root; the count on a branch is the lowest over these analyses (report, Fig. 8).
- **Verified, unresolved and refuted loss.** The genome check of a loss in every species below its branch. A loss is *refuted* when an intact copy of the lost lineage is found, *unresolved* when a search is incomplete or undetermined, and otherwise *verified*, which the figure captions call *supported by the genome*. The tables use `verified` (for example `ag5_verified_losses`) and give the highest number of refuted losses over the analyses as `refuted_max` (report, Fig. 3).
- **Intact, broken and unresolved locus.** A locus found by the genome search and absent from the annotation: *intact* (no frameshift or stop, at least 80% of the query), *broken* (a frameshift or premature stop: a putative pseudogene) or *unresolved* (partial, or next to an assembly gap).
- **Strongly supported, most likely and equivocal.** The support for a reconstructed ancestral state: marginal probability at least 0.95, from 0.70 to below 0.95, and below 0.70. Earlier versions of the tables named these *called*, *favoured* and *unresolved*.
- **Holds and depends.** A conclusion *holds* when it is true under every analysis that bears on it; otherwise the method choice it *depends* on is named (report, Table 5).
- **GAGA and RefSeq; isoforms.** The two annotation sources (the Global Ant Genomics Alliance and the NCBI Reference Sequence Database). GAGA's full gene sets were used, not its representative-isoform files ([decision record](decision-record.md#data-and-annotation)).
- **Pipeline step names and older numbering.** `s00`–`s11` and `s10b` are the folders of the scripted steps; the table above gives the report step each one belongs to. Older records (the decision record, the changelog, the issues, and tables that mirror data files) use the proposal's numbering, where "Step N" is pipeline step `sNN` and "Step 10b" is `s10b` (so "Step 7" is the report's step 5, species trees). Their figure labels "Fig. 1–4" and "Fig. S1–S7" are pipeline labels, mapped to the report's numbers in the [index of detailed reports](reports/README.md), and pipeline Table 2 is the report's Tables 4 and 5.

## How the analysis is built

The analysis is a set of scripted steps run from the repository root with `make`. Each step reads its inputs, writes to its own folders and records the run, so any result can be rebuilt and traced.

1. **Install the software** with `make envs`: six conda environments (in [envs/](../envs/): `ant-py`, `ant-phylo`, `ant-generax`, `ant-busco`, `ant-r`, `ant-signalp`), pinned and tested on Linux with lock files, and the Notung reconciliation software ([setup guide](environments.md)). SignalP 6.0 needs a personal academic licence.
2. **Read the [design system](design_system.md):** how steps are written, run and recorded, where parameters live (one file, [config/params.toml](../config/params.toml), with every threshold, model and random seed) and how provenance works.
3. **Rebuild the sample** with `make s00`: the 56 ants are listed in the [decision record](decision-record.md#sampling) and in [data/inventory/proposed_taxa.tsv](../data/inventory/proposed_taxa.tsv); the [full GAGA inventory](../data/inventory/gaga_species_inventory.tsv) holds all 163 GAGA datasets. The [default reference queries](../data/references/queries/all_queries.faa) (Ag5 and PLA1 are the core families; hyaluronidase and dipeptidyl peptidase IV the deferred extension) and four optional [supporting references](../data/references/supporting/all_supporting_queries.faa) are described, with their validation, in [data/references/](../data/references/README.md); the gene families are set in [config/families.tsv](../config/families.tsv). The [s00 methods README](../scripts/s00_preparation/README.md) explains how these tables are rebuilt from committed snapshots.
4. **Run a step** with `make sNN` (for example `make s05` for the gene trees), check its run with `make checks-sNN`, and draw its figures with `make figures`; `make help` lists every target. Each step folder `scripts/sNN_<name>/` has a `run.sh` and a methods README with every parameter and decision behind it.
5. **Test** with `make check`: the pre-commit hooks and the test suite, one test folder per step.

Downloads go in `data/raw/`, intermediate files in `data/interim/<step>/` and step outputs in `results/<step>/`; all three are ignored by Git ([data guide](../data/README.md); [layout rules](design_system.md#2-repository-layout)). Branches and pull requests follow [CONTRIBUTING.md](../.github/CONTRIBUTING.md).

```text
README.md                 Front page
.github/                  CI, the pull-request template and CONTRIBUTING.md
Makefile                  make help | envs | check | sNN | checks-sNN | figures
config/                   params.toml (all parameters and seeds), taxon selection, gene families
envs/                     Conda environment specs, lock files, Notung fetcher
scripts/                  One folder per pipeline step; lib/ shared helpers; _template/ for a new step
tests/                    pytest suite (make check), one folder per step
data/                     inventory/ and references/ (tables built by s00), sources/ (third-party
                          snapshots with checksums), archive/ (earlier survey)
logs/                     Run records (provenance.json is tracked)
docs/                     This guide; reports/ (one detailed report per pipeline step);
                          decision-record.md (scope and every decision, with dates);
                          changelog.md; design_system.md; environments.md; assets/;
                          development/ (working documents and the Nextflow plan)
paper/                    The report's figure scripts, figure PDFs, captions and supplementary tables
tools/                    Fetched third-party tools (ignored by Git)
```

## Project history

The project was planned in the [proposal](proposals/Ag5_ants_proposal_v2.pdf) and its scope agreed on 16 November 2026; every later change of plan, with its reason and date, is in the [project decision record](decision-record.md), and notable changes are in the [changelog](changelog.md). The extension to hyaluronidase and dipeptidyl peptidase IV was deferred to future work ([#33](https://github.com/rafaelmdc/ant/issues/33)).

The work was tracked in the [project tracker (#1)](https://github.com/rafaelmdc/ant/issues/1), whose sub-issues follow the pipeline steps ([mapping in the decision record](decision-record.md#work-tracking)): downloads and checksums ([#13](https://github.com/rafaelmdc/ant/issues/13)); BUSCO ([#31](https://github.com/rafaelmdc/ant/issues/31)); the gene sets ([#14](https://github.com/rafaelmdc/ant/issues/14)); alignments and gene trees ([#15](https://github.com/rafaelmdc/ant/issues/15)); protein against nucleotide signal ([#24](https://github.com/rafaelmdc/ant/issues/24)); the species trees ([#16](https://github.com/rafaelmdc/ant/issues/16)–[#18](https://github.com/rafaelmdc/ant/issues/18)); reconciliation ([#26](https://github.com/rafaelmdc/ant/issues/26)); the genome checks ([#27](https://github.com/rafaelmdc/ant/issues/27)); sting and venom coding ([#29](https://github.com/rafaelmdc/ant/issues/29)); ancestral states and the synthesis ([#30](https://github.com/rafaelmdc/ant/issues/30)); and the figures, report and presentation ([#32](https://github.com/rafaelmdc/ant/issues/32)). The GAGA archive on ERDA became reachable during the project ([#19](https://github.com/rafaelmdc/ant/issues/19)). Step READMEs, run records and reviewed outputs were linked to the relevant issues as the work went.

Working documents are kept in [development/](development/README.md): the design specifications and implementation plans, the survey of the GAGA data, and the [plan for a later Nextflow workflow](development/nextflow-plan.md).
