# s07_species_tree: Species trees (report step 5)

## Purpose

The proposal's species-tree step: the species tree of the 56 ants and 4 outgroups from BUSCO single-copy genes, built by concatenation and by ASTRAL, with concordance factors, and compared with the published GAGA tree. The analysis is the smallest one that still answers issues #16–#18 on the only machine available, a 4-core laptop. The rules and the measurements behind each choice are in the [PDR, rules for the species trees](../../docs/decision-record.md#species-tree-rules-report-step-5-pipeline-s07).

## Inputs

- `results/s02_busco_qc/busco_summary.tsv` and `results/s02_busco_qc/busco/<source>_<key>/single_copy_busco_sequences/`: the BUSCO runs of the BUSCO check (`hymenoptera_odb10`). The provenance record declares the BUSCO check's checksum manifest, `results/s02_busco_qc/busco.sha256`, in place of the ~420,000 files of `busco/`. Only the 60 sample datasets (`role` `ant` or `outgroup`) are used.
- `config/taxa_selection.tsv`: species and subfamily of each dataset.
- `data/sources/gaga/reference_tree.tre`: the published dated GAGA tree (Vizueta et al. 2025), whose tips are our dataset IDs. 50 of our 56 ants are on it.
- `config/params.toml`, `[s07_species_tree]`.

## Method

`orthologs.py` took the BUSCO genes that are single-copy in every one of the 60 taxa (`min_taxon_occupancy = 1.0`). It wrote one FASTA per gene with the dataset ID as the sequence name, which is also the tip label throughout.

Each gene was then processed on its own, 4 at a time (`threads = 4`, the laptop's physical cores):
1. It was aligned with MAFFT 7.525 L-INS-i (`--localpair --maxiterate 1000`) and trimmed with trimAl 1.5.1 `-gappyout`, as in the alignment step.
2. A gene with fewer than 50 columns or fewer than 4 sequences after trimming was excluded and listed (`genes.py check`).
3. Each remaining gene got an IQ-TREE 2.4.0 tree with one fixed model, LG+G4, and the fast search (`-fast`), one thread, seed 20261117. There was no model selection and no support values, because ASTRAL uses only the topologies.

Each gene job is cached, so an interrupted run resumes where it stopped.

Two species trees were built from these genes.
- **Concatenated tree.** `genes.py` drew a seeded sample of 200 of the used genes (`concat_genes`) and concatenated their alignments. IQ-TREE estimated one ML tree on this supermatrix with one LG+F+G4 model, unpartitioned, using the fast search and 4 threads. Support is SH-aLRT with 1,000 replicates.
- **ASTRAL tree.** ASTRAL-III 5.7.8 summarised all gene trees, with its local posterior probabilities as support. Its branch lengths are in coalescent units, and its terminal branches have none.

On each species tree, IQ-TREE then computed concordance factors with the topology fixed (`-te`):
- gCF from all gene trees;
- sCF by parsimony, from 100 quartets per branch on the supermatrix.

That run keeps the input branch lengths, so `cf_astral.cf.tree` keeps ASTRAL's coalescent-unit lengths, and Fig. A4 (pipeline Fig. 1b) draws the ASTRAL tree as a cladogram, every branch one unit long. `figure.R` places each node label beside its node, clear of the branches, the legends and the other labels.

`compare.py` rooted both trees on the 4 outgroups. Each pair of trees (concatenated, ASTRAL, GAGA) was pruned to the taxa it shares and compared by Robinson–Foulds distance on the unrooted trees, using the gene-tree step's `rf`. It also listed:
- the splits found in only one species tree, with their support, gCF and sCF, and the shares of genes and sites for each of the two alternative resolutions (gDF1/gDF2, sDF1/sDF2; gDFP is the share of gene trees with neither). Under incomplete lineage sorting the two alternatives are about equally frequent;
- whether the 3 pseudomyrmecines form a clade, and the subfamilies of their sister clade.

The decision follows issue #18. If the concatenated and ASTRAL topologies are the same, reconciliation uses that tree; otherwise reconciliation runs on both.

## Decisions

- Genes in all 60 taxa only. This leaves no missing data. The 1,202 such genes are more than the proposal's "several hundred", and the 4,574 genes in 90–99% of taxa would add about 9 h.
- One fixed model and the fast search for the gene trees. ModelFinder and the full search cost 50–100× more per gene. ASTRAL tolerates gene-tree error, and many fast trees beat few careful ones in the same time.
- 4 jobs at once, not 8. The laptop's 8 hardware threads share 4 cores, and IQ-TREE on 8 threads was 10× slower than on 4.
- 200 genes for the concatenation, the fast search and SH-aLRT. UFBoot needs the full search, about 16 h at 200 genes. All 1,202 genes would need about 18 GB of memory, and 200 need about 3 GB. On 25 genes the fast search found the same tree as the full search.
- No partitions and no model selection for the concatenation. Merging partitions took 2.5 h at 25 genes.
- Parsimony sCF rather than the likelihood sCFL: it takes seconds, not hours.
- Rooting on the outgroups only, with no midpoint root, because ASTRAL's terminal branches have no lengths.

## Outputs

In `results/s07_species_tree/`:

- `selected.txt`, `occupancy.tsv` (gene × taxon presence), `taxa.tsv` (dataset, species, subfamily, role, genes);
- `used.txt` and `excluded.tsv` (`gene`, `reason`);
- `genetrees.nwk`: one gene tree per used gene, in `selected.txt` order;
- `alignments/<gene>.faa`: the trimmed alignments.
- `concat_genes.txt`, `concat.treefile` (SH-aLRT labels), `concat.iqtree`;
- `astral.tre` (local PP labels, coalescent-unit lengths) and `astral.log`;
- `cf_concat.cf.*` and `cf_astral.cf.*`: the concordance trees (`.cf.tree`), the per-branch table (`.cf.stat`: gCF, sCF and the input support as `Label`) and the branch IDs (`.cf.branch`);
- `rooted/concat.tre` and `rooted/astral.tre`: rooted on the outgroups;
- `comparison.tsv` (`a`, `b`, `shared_taxa`, `rf`, `rf_normalised`), `conflicts.tsv` (`tree`, `split`, `support`, `gCF`, `gDF1`, `gDF2`, `gDFP`, `sCF`, `sDF1`, `sDF2`), `decision.tsv`, `pseudomyrmecinae.tsv` and `rooting.tsv`.

## Run

`make s07`. It took 3 h 17 min on the 4-core laptop (run 20261122T134945Z), almost all of it in the gene stage; with the gene cache full, a rerun takes minutes. If it is interrupted, run `make s07` again: finished genes come from the cache. `make checks-s07` checks the last run into `docs/reports/s07_species_tree/checks/run_checks.tsv`. `make differences-s07` lists, for each pair of trees, the clades found in one tree only, with species names and, for our trees, their support, gCF and sCF (`differences.py`, into `docs/reports/s07_species_tree/checks/tree_differences/`). `make fig-1` draws Figs. A3–A4 (pipeline Fig. 1).
