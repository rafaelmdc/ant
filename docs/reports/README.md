# Index of detailed reports

The [guide to the repository](../README.md) maps the report's twelve Methods steps to these reports; start there. This index lists, for each pipeline step, its report, its supplementary material, its method checks and the run it uses.

One folder per step, each laid out the same way so that the manuscript can be written from them. The run each report uses is named by step and `run_id`; its provenance record in `logs/<step>/<run_id>/provenance.json` gives the commit, parameters, environments and input checksums ([design system](../design_system.md#6-provenance)).

| Pipeline step | Report | Supplementary material | Method checks | Run used |
| --- | --- | --- | --- | --- |
| 0: preparation | [sample datasets](s00_preparation/README.md) | tables in [data/inventory/](../../data/inventory/) | | `s00_preparation/20261117T194345Z` |
| 1: download | [download and consistency](s01_download/README.md) | [tables](s01_download/tables/) | | `s01_download/20261117T212152Z` |
| 2: BUSCO | [BUSCO completeness](s02_busco_qc/README.md) | [tables](s02_busco_qc/tables/) | | `s02_busco_qc/20261118T201132Z` |
| 3: homologs | [Ag5 and PLA1 gene sets](s03_homologs/README.md) | [Figs. A1–A2 (pipeline Fig. S1)](s03_homologs/figures/fig_s1/), [tables](s03_homologs/tables/), [gene sets](s03_homologs/gene_sets/) | [exploratory tree method](s03_homologs/checks/exploratory_tree_method.md), [complete-domain bar](s03_homologs/checks/domain_coverage.md), [family boundary](s03_homologs/checks/family_boundary.md), [run checks](s03_homologs/checks/run_checks.tsv) | `s03_homologs/20261120T150035Z` |
| 4: alignment | [Ag5 and PLA1 alignments](s04_alignment/README.md) | [alignments](s04_alignment/alignments/), [tables](s04_alignment/tables/) | [run checks](s04_alignment/checks/run_checks.tsv) | `s04_alignment/20261120T191238Z` |
| 5: gene trees | [Ag5 and PLA1 gene trees](s05_gene_trees/README.md) | [Fig. A5 (pipeline Fig. 2) and Fig. A6 (pipeline Fig. S2)](s05_gene_trees/figures/fig_2/), [trees](s05_gene_trees/trees/), [tables](s05_gene_trees/tables/) | [MrBayes pilot](s05_gene_trees/checks/mrbayes_pilot.md), [MrBayes run agreement](s05_gene_trees/checks/robust_agreement.md), [run checks](s05_gene_trees/checks/run_checks.tsv) | `s05_gene_trees/20261121T151041Z` |
| 6: codon signal | [protein vs nucleotide signal](s06_codon_signal/README.md) | [pipeline Fig. 4 (redrawn as Fig. 7)](s06_codon_signal/figures/fig_4/), [trees](s06_codon_signal/trees/), [tables](s06_codon_signal/tables/) | [CDS match](s06_codon_signal/checks/cds_match.md), [run checks](s06_codon_signal/checks/run_checks.tsv) | `s06_codon_signal/20261122T234812Z` |
| 7: species tree | [BUSCO species tree](s07_species_tree/README.md) | [Figs. A3–A4 (pipeline Fig. 1)](s07_species_tree/figures/fig_1/), [trees](s07_species_tree/trees/), [tables](s07_species_tree/tables/) | [run times](s07_species_tree/checks/pilot.md), [tree differences](s07_species_tree/checks/tree_differences.md), [run checks](s07_species_tree/checks/run_checks.tsv) | `s07_species_tree/20261122T172112Z` |
| 8: reconciliation | [duplications and losses (before the genome check)](s08_reconciliation/README.md) | [Figs. A7–A10 (pipeline Fig. S3)](s08_reconciliation/figures/fig_s3/), [trees](s08_reconciliation/trees/), [tables](s08_reconciliation/tables/) | [GeneRax build](s08_reconciliation/checks/generax_build.md), [duplication identity](s08_reconciliation/checks/duplication_identity.md) (post hoc), [run checks](s08_reconciliation/checks/run_checks.tsv) | `s08_reconciliation/20261123T193704Z` |
| 9: loss verification | [losses checked in the genomes](s09_loss_verification/README.md) | [Figs. A11–A14 (pipeline Fig. S4)](s09_loss_verification/figures/fig_s4/), [tables](s09_loss_verification/tables/) | [splice boundaries](s09_loss_verification/checks/splice_stops.md), [hidden models](s09_loss_verification/checks/hidden_models.md) (post hoc), [run checks](s09_loss_verification/checks/run_checks.tsv), [rerun checks](s09_loss_verification/checks/rerun_checks.tsv) | `s09_loss_verification/20261124T002121Z`, `s09_loss_verification_rerun/20261124T003520Z` |
| 10: trait evolution, tip states | [sting and venom coding (reviewed)](s10_trait_evolution/README.md) | [tables](s10_trait_evolution/tables/) | | `s10_trait_evolution/20261126T010413Z` |
| 10b: ancestral states | [sting and venom chemistry on the tree](s10b_ancestral_states/README.md) | [pipeline Fig. 3 (redrawn as Fig. 10)](s10b_ancestral_states/figures/fig_3/), [pipeline Fig. S5 (drawn with the gene events as Figs. A17–A18)](s10b_ancestral_states/figures/fig_s5/), [Figs. A15–A16 (pipeline Fig. S6)](s10b_ancestral_states/figures/fig_s6/), [Figs. A17–A18 (pipeline Fig. S7)](s10b_ancestral_states/figures/fig_s7/), [tables](s10b_ancestral_states/tables/) | [run checks](s10b_ancestral_states/checks/run_checks.tsv) | `s10b_ancestral_states/20261129T163044Z` |
| 11: synthesis | [Ag5 against PLA1, and Tables 4–5](s11_synthesis/README.md) | [tables](s11_synthesis/tables/) | | `s11_synthesis/20261129T165456Z` |

## How each report is organised

Each step report (`<step>/README.md`) has the same sections, so each part of the manuscript draws on the same place in every step:

| Report section | Use in the manuscript |
| --- | --- |
| `## Summary` | Key numbers, for the Results and the Abstract. |
| `## Methods` | Materials and methods: tools with versions and citations, parameters, rules. The step's [scripts README](../../scripts/) gives the same method with every parameter key and the decisions behind it. |
| `## Results` | Results text, tables and figures. |
| `## Interpretation` | Points for the Discussion, with their caveats. |
| `## Files` | Where each table, figure and data file is. |
| `## Sources` | References cited by the step. |

Decisions that changed the plan, with their reasons, are in the [project decision record](../decision-record.md). A method check's opening gives its question and answer, which is enough for a supplementary note or a reply to a reviewer.

## Layout of a step folder

```text
docs/reports/<step>/
  README.md       the step's report
  tables/         result tables cited by the report (copied from results/<step>/)
  figures/        one folder per figure, with the tables it was drawn from
  checks/         <check>.md, one per method check, with its data in <check>/;
                  run_checks.tsv, the checks on the run itself
  <deliverable>/  curated outputs that later steps or readers need (s03: gene_sets/,
                  s04: alignments/,
                  s05 to s08: trees/)
```

`tests/layout/test_report_layout.py` enforces this layout. Bulk outputs stay in the ignored `results/` directory, and downloaded or intermediate data never belongs here.

Planning documents and data findings are in [gaga_inventory.md](../development/gaga_inventory.md) and the [project decision record](../decision-record.md).
