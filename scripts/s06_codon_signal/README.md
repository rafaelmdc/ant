# s06_codon_signal: Protein or nucleotides (report step 7)

## Purpose

The proposal's protein-or-nucleotide test: whether amino acids or nucleotides suit the Ag5 and PLA1 gene trees at the depth of this sample. The step back-translates each family's protein alignment onto its coding sequences, measures saturation by codon position, builds nucleotide trees, and compares each data type's tree with the species trees. The rules are in the [PDR, rules for the protein-or-nucleotide test](../../docs/decision-record.md#protein-or-nucleotide-rules-report-step-7-pipeline-s06).

## Inputs

- `results/s03_homologs/<family>/<family>.faa`: the gene sets of the homologue search (one chosen isoform per gene).
- `results/s04_alignment/<family>/untrimmed.aln`, `gappyout.aln` and `names.tsv`: the alignments, in safe names, and the name table.
- `results/s05_gene_trees/<family>/ml_gappyout.treefile`: the protein gene trees.
- `results/s07_species_tree/rooted/` and `taxa.tsv`: the two rooted species trees and their taxa (the species-tree step).
- The coding sequences in `data/raw/` (the download): for GAGA bundles, `<id>_final_annotation_repfilt_addreannot.cds.fasta.gz` (the full gene set, never the `_noparpse_representative` file); for RefSeq assemblies, `*_cds_from_genomic.fna.gz`. The provenance record declares them through `data/checksums/raw.sha256` and `data/inventory/download_manifest.tsv`.
- `config/params.toml`: `[s06_codon_signal]`, and `s03_homologs.families`.

## Method

For each family, `codons.py prepare` took each protein's coding sequence from its own annotation: by the first header word in a GAGA CDS file, by `protein_id` in a RefSeq `cds_from_genomic` file. It removed the stop codon and compared the translation (standard code) with the protein. A protein whose CDS was not three times its length (a model NCBI corrected for a frameshift) was left out of the nucleotide analysis. Where a codon encoded another residue (a model NCBI corrected for a substitution or a stop), that residue was written as X in the alignment given to PAL2NAL. PAL2NAL stops at a residue its codon does not encode, and accepts X over any codon. Each copy's outcome is in `cds_match.tsv`.

PAL2NAL 14.1 (`pal2nal_options`: FASTA output, standard code) back-translated the untrimmed MAFFT alignment of the alignment step onto these coding sequences. `codons.py gappyout` then:
- replaced with gaps the codons that do not encode the residue of the protein alignment;
- kept the codons of the columns trimAl 1.5.1 `-gappyout` keeps in the untrimmed protein alignment (`-colnumbering`), so the codon alignment matches the `gappyout` alignment of the gene-tree step's main protein tree column for column;
- wrote the alignment of codon positions 1 and 2, and the partition files (one charset per codon position).

`codons.py check` translated the codon alignment back and stopped the run if any codon encoded a residue other than the protein alignment's.

Saturation was measured with ape 5.8-1 (`saturation.R`). For every pair of sequences it computed the uncorrected p-distance and the TN93 distance (`saturation_model`), with pairwise deletion, separately for codon positions 1+2 and for position 3. A TN93 distance is undefined (NA) when the pair is too divergent for the model.

IQ-TREE 2.4.0 built two nucleotide trees per family: one on all codon positions, partitioned by position, and one on positions 1 and 2, partitioned likewise. ModelFinder chose a model for each partition without merging partitions (`model = "MFP"`, `-p`, branch lengths proportional across partitions). Support is 1,000 ultrafast bootstraps (`ufboot`) and 1,000 SH-aLRT replicates (`alrt`), seed 20261117. The four trees ran at once, one thread each (`parallel = 4`). The protein tree is the gene-tree step's maximum-likelihood tree on the `gappyout` alignment, not rerun.

`compare.py` reconciled each family's three trees (protein, all nucleotides, positions 1+2) with both the species trees. The protein tree was first pruned to the copies of the nucleotide trees.
- Each gene-tree node was mapped to the smallest species clade holding the species of its copies (LCA mapping). A node is a duplication when one of its children maps to the same clade, and losses are counted on the species-tree branches its lineages skip.
- Every branch of the unrooted gene tree was tried as the root. The root implying the fewest duplications was kept, then the one with fewest losses, then the one whose smaller side sorts first.
- A node is supported when each of its child branches leads to a single copy (or is half of a terminal branch the root was placed on) or has SH-aLRT ≥ 80 and UFBoot ≥ 95 (the gene-tree step's `min_alrt`, `min_ufboot`). It is deep when its species clade spans more than one group (an ant subfamily; each outgroup species is its own group), and shallow otherwise.
- Several roots can tie on duplications and losses, and still count supported nodes differently, because a node's child branches change with the root. `comparison.tsv` gives the number of tied roots and the lowest and highest share over them; `make checks-s06` reports whether the decision stands at every tied root.
- For each tree, `comparison.tsv` gives the duplications and losses, and the supported nodes and duplications, all, deep and shallow. `share` is the share of supported nodes that are duplications.

`decision.tsv` applies the rule of the PDR: amino acids, unless a nucleotide tree has a lower share than the protein tree under both species trees.

## Decisions

- Back-translate the `gappyout` alignment — the decision of the user (22 November 2026): the protein and nucleotide trees then share their columns, and the protein tree is the gene-tree step's main tree.
- Nucleotide trees as the gene-tree step's protein trees (ModelFinder, 1,000 UFBoot, 1,000 SH-aLRT) — the decision of the user (22 November 2026): support values are then comparable; the four trees take minutes.
- Agreement with the species tree as LCA duplications at supported nodes, deep and shallow, under the minimum-duplication root — the decision of the user (22 November 2026): Ag5 and PLA1 are multi-copy, so a Robinson–Foulds distance to the species tree is undefined; a gene tree that conflicts with the species tree needs extra duplications.
- The share of supported nodes that are duplications decides, not their number — the nucleotide trees have three times the sites and resolve more nodes.
- Gap a codon that encodes another residue; leave out a copy whose CDS is frameshifted against its protein — the decision of the user (22 November 2026). Only *Polistes canadensis* `XP_014608407.1` (PLA1) is frameshifted.
- X over a mismatched residue for PAL2NAL — PAL2NAL 14.1 rejects such a pair even with `-nomismatch`, and reports it on standard output with exit status 0. The codons are gapped afterwards, and `check` verifies the result.
- CDS files are read one at a time, keeping only the gene-set records — holding every dataset's CDS file exhausted the laptop's memory.

## Outputs

In `results/s06_codon_signal/<family>/`:
- `cds_match.tsv`: each copy, its CDS status (`exact`, `mismatch`, `frameshift`), the number of mismatched codons, and whether it was kept.
- `codon_gappyout.fna`, `nt12_gappyout.fna`: the codon alignment and its positions 1+2.
- `ml_nt.treefile`, `ml_nt.iqtree`, `ml_nt12.treefile`, `ml_nt12.iqtree`: the nucleotide trees and their reports.
- `saturation.tsv`: each pair of sequences, codon positions (`12` or `3`), p-distance and TN93 distance.

In `results/s06_codon_signal/`:
- `comparison.tsv`: per family, data type (`aa`, `nt`, `nt12`) and species tree (`concat`, `astral`), the chosen root, duplications, losses and the supported, deep and shallow counts.
- `decision.tsv`: the data type each family uses downstream, and why.

`data/interim/s06_codon_signal/<family>/` holds the safe-named files the tools saw.

## Run

`make s06` (rerun with `FORCE=1 make s06`). `make checks-s06` checks the last run into `docs/reports/s06_codon_signal/checks/run_checks.tsv` (`checks.py`): the codon alignments against the `gappyout` alignments of the alignment step, the trees' copies, and the comparison's completeness. `make summary-s06` writes the report's tables of saturation by pair class and of distances between the protein and nucleotide trees (`summary.py`). `make fig-4` draws pipeline Fig. 4 (redrawn as Fig. 7) (`figure.sh`, `figure.R`): saturation by codon position, and each data type's gene tree against the concatenated species tree.
