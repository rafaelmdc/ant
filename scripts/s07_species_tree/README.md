# s07_species_tree

## Purpose

Proposal Step 7: the species tree of the 56 ants and 4 outgroups from BUSCO single-copy genes, built by concatenation and by ASTRAL, with concordance factors, and compared with the published GAGA tree. The analysis is the smallest one that still answers issues #16–#18 on the only machine available, a 4-core laptop. The rules and the measurements behind each choice are in the [PDR, Step 7 rules](../../PDR.md#step-7-rules).

## Inputs

- `results/s02_busco_qc/busco_summary.tsv` and `results/s02_busco_qc/busco/<source>_<key>/single_copy_busco_sequences/`: the BUSCO runs of Step 2 (`hymenoptera_odb10`). Only the 60 sample datasets (`role` `ant` or `outgroup`) are used.
- `config/taxa_selection.tsv`: species and subfamily of each dataset.
- `config/params.toml`, `[s07_species_tree]`.

## Method

`orthologs.py` took the BUSCO genes that are single-copy in every one of the 60 taxa (`min_taxon_occupancy = 1.0`). It wrote one FASTA per gene with the dataset ID as the sequence name, which is also the tip label throughout.

Each gene was then processed on its own, 4 at a time (`threads = 4`, the laptop's physical cores):
1. It was aligned with MAFFT 7.525 L-INS-i (`--localpair --maxiterate 1000`) and trimmed with trimAl 1.5.1 `-gappyout`, as in Step 4.
2. A gene with fewer than 50 columns or fewer than 4 sequences after trimming was excluded and listed (`genes.py check`).
3. Each remaining gene got an IQ-TREE 2.4.0 tree with one fixed model, LG+G4, and the fast search (`-fast`), one thread, seed 20261117. There was no model selection and no support values, because ASTRAL uses only the topologies.

Each gene job is cached, so an interrupted run resumes where it stopped.

## Decisions

- Genes in all 60 taxa only. This leaves no missing data. The 1,202 such genes are more than the proposal's "several hundred", and the 4,574 genes in 90–99% of taxa would add about 9 h.
- One fixed model and the fast search for the gene trees. ModelFinder and the full search cost 50–100× more per gene. ASTRAL tolerates gene-tree error, and many fast trees beat few careful ones in the same time.
- 4 jobs at once, not 8. The laptop's 8 hardware threads share 4 cores, and IQ-TREE on 8 threads was 10× slower than on 4.

## Outputs

In `results/s07_species_tree/`:

- `selected.txt`, `occupancy.tsv` (gene × taxon presence), `taxa.tsv` (dataset, species, subfamily, role, genes);
- `used.txt` and `excluded.tsv` (`gene`, `reason`);
- `genetrees.nwk`: one gene tree per used gene, in `selected.txt` order;
- `alignments/<gene>.faa`: the trimmed alignments.

## Run

`make s07`. It takes about 3 h on the 4-core laptop. If it is interrupted, run `make s07` again: finished genes come from the cache.
