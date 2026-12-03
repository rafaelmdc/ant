# Gene trees (report step 6): Ag5 and PLA1 alignments

Pipeline step `s04_alignment` · In the report: Table S6 · [Guide and glossary](../../README.md#glossary)

Produced by run `s04_alignment/20261120T191238Z` (commit `f725b2a`, clean working tree, status success), from the gene sets of the homologue search (`s03_homologs/20261120T150035Z`). Its provenance record is [logs/s04_alignment/20261120T191238Z/provenance.json](../../../logs/s04_alignment/20261120T191238Z/provenance.json). The earlier run `20261120T190850Z` used a cysteine check that also counted sparse columns (see Methods). Method and decisions: [PDR, rules for the alignment and gene trees](../../decision-record.md#alignment-and-gene-tree-rules-report-step-6-pipeline-s04-s05) and the [s04 README](../../../scripts/s04_alignment/README.md).

## Summary

- **Alignments.** MAFFT L-INS-i aligned the 128 Ag5 and 108 PLA1 sequences in 25 and 35 seconds. The untrimmed alignments are long and mostly gaps: 1,125 columns (80% gaps) for Ag5 and 1,344 (74%) for PLA1.
- **Trimming is severe.** trimAl `-gappyout` keeps 120 Ag5 and 258 PLA1 columns; `-automated1` keeps 78 and 179. No sequence is left without residues.
- **Checks.** All 17 [checks](checks/run_checks.tsv) on the run pass: every alignment holds every gene-set sequence once, rows are of equal length, and the untrimmed alignment without gaps is the gene set unchanged (`scripts/s04_alignment/checks.py`).
- **Conserved cysteines.** Ag5 has 8 conserved cysteine columns and PLA1 11. 30 of 128 Ag5 sequences and 46 of 108 PLA1 sequences lack at least one of them.

## Methods

The gene sets of the homologue search (one protein per gene, 60 sample datasets) were renamed to safe taxon names (`t0001`…), which every tool used; the alignments were also written back with the gene-set names. Each family was aligned with MAFFT 7.525 L-INS-i (`--localpair --maxiterate 1000`; Katoh & Standley 2013) on one thread. Two trimmed versions were made with trimAl 1.5.1 (Capella-Gutiérrez et al. 2009), `-gappyout` and `-automated1`, as the proposal asks.

A column of the untrimmed alignment was taken as a conserved cysteine when at least half the sequences had a residue there and at least 90% of those residues were cysteines. The first run, `20261120T190850Z`, had no occupancy bar: in alignments that are mostly gaps, it counted 34 columns per family, including columns where a few divergent sequences share a cysteine, and every sequence lacked one. The bar was added before the run reported here; the alignments of both runs are the same commands on the same input.

## Results

### Alignment sizes

| Family | Version | Sequences | Columns | Gap fraction | Seconds |
| --- | --- | ---: | ---: | ---: | ---: |
| Ag5 | untrimmed | 128 | 1,125 | 0.80 | 25 |
| Ag5 | `gappyout` | 128 | 120 | 0.02 | < 1 |
| Ag5 | `automated1` | 128 | 78 | 0.06 | 1 |
| PLA1 | untrimmed | 108 | 1,344 | 0.74 | 35 |
| PLA1 | `gappyout` | 108 | 258 | 0.01 | 1 |
| PLA1 | `automated1` | 108 | 179 | 0.04 | < 1 |

([alignment_summary.tsv](tables/alignment_summary.tsv))

### Conserved cysteines

| Family | Conserved columns | Sequences lacking ≥ 1 | Lacking 1 | 2 | 3 | 4 | 5 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 8 | 30 of 128 | 4 | 7 | 7 | 11 | 1 |
| PLA1 | 11 | 46 of 108 | 21 | 20 | 3 | 2 | 0 |

([cysteine_columns.tsv](tables/cysteine_columns.tsv), [cysteines.tsv](tables/cysteines.tsv))

- **Ag5:** the sequences lacking a conserved cysteine are shorter than the family as a whole (median 186 against 228 aa), and 4 of them are the fragments flagged in the homologue search.
- **PLA1:** the sequences lacking one are of normal length (median 337 against 340 aa) and none is flagged in the homologue search.

## Interpretation

- **The ant Ag5 proteins share the venom Ag5 cysteines.** The family has eight conserved cysteine columns, and both venom Ag5 references, Sol i 3 and Ves v 5, have exactly eight cysteines ([anchors](../../../data/references/anchors/ag5.faa)). Most Ag5 sequences that lack some of them are short, so these are more likely incomplete gene models than proteins without the disulfides; the genomes could tell, but the genome check did not examine this.
- **PLA1's missing cysteines need a closer look before any reading.** They occur in full-length proteins, so they are either divergent copies or cysteines that the alignment places one column off. Neither changes the gene set; the gene-tree step's trees show where these sequences sit.
- **Trimming removes most columns.** The untrimmed alignments are long because fragments and divergent copies open gaps that most sequences do not fill. `gappyout` and `automated1` keep little more than the conserved core of each domain. The gene-tree step compares the trees of all three versions; nodes that change with trimming are flagged there as alignment-sensitive.
- **MrBayes runs on `gappyout`** (agreed with the user, 20 November), which for Ag5 is 120 columns for 128 sequences. Whether another version suits MrBayes better was not tested; see the [MrBayes pilot of the gene-tree step](../s05_gene_trees/checks/mrbayes_pilot.md).

## Files

- [alignments/](alignments/): the six alignments with the gene-set names, `<family>/<version>.aln` (FASTA).
- [checks/run_checks.tsv](checks/run_checks.tsv): the checks on the run.
- [tables/](tables/): [alignment_summary.tsv](tables/alignment_summary.tsv), [cysteine_columns.tsv](tables/cysteine_columns.tsv) (1-based columns of the untrimmed alignment) and [cysteines.tsv](tables/cysteines.tsv) (per sequence: conserved columns, cysteines present, columns lacking one).

## Sources

- Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
- Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements in performance and usability. *Mol Biol Evol* 30:772–780. [doi:10.1093/molbev/mst010](https://doi.org/10.1093/molbev/mst010)
