| Step | Resource | Version | Used for | Reference |
|---|---|---|---|---|
| Data | GAGA genome annotations | – | proteomes, CDS and assemblies of 50 ants | Vizueta et al. 2025 |
| Data | NCBI RefSeq | – | 6 ants, 4 outgroups; 13 comparison annotations | O'Leary et al. 2016 |
| Data | UniProt (reviewed) | – | the eight reference proteins (Table 1) | UniProt Consortium |
| Completeness | BUSCO, hymenoptera_odb10 | 6.1.0 | annotation completeness; single-copy genes | Tegenfeldt et al. 2025; Manni et al. 2021 |
| Homologues | BLAST+ (BLASTp, tblastn) | 2.17.0 | similarity and genome searches | Camacho et al. 2009 |
| Homologues | HMMER, Pfam | 3.4, Pfam 39.0 | family domains (PF00188, PF00151) | Eddy 2011; Mistry et al. 2021 |
| Homologues | SignalP | 6.0 | signal peptides | Teufel et al. 2022 |
| Alignment | MAFFT | 7.525 | protein alignments | Katoh & Standley 2013 |
| Alignment | trimAl | 1.5.1 | alignment trimming | Capella-Gutiérrez et al. 2009 |
| Trees | IQ-TREE (ModelFinder, UFBoot, SH-aLRT) | 2.4.0 | ML gene, family and species trees; AU tests; concordance factors | Minh et al. 2020; Kalyaanamoorthy et al. 2017; Hoang et al. 2018 |
| Trees | FastTree | 2.2.0 | PLA1 family-delimitation tree | Price et al. 2010 |
| Trees | ASTRAL-III | 5.7.8 | coalescent species tree | Zhang et al. 2018 |
| Trees | MrBayes | 3.2.9 | Bayesian gene trees | Ronquist et al. 2012 |
| Trees | phangorn, ape (R) | 2.12.1, 5.8-1 | neighbour-joining trees; distances; parsimony | Schliep 2011; Paradis & Schliep 2019 |
| Codons | PAL2NAL | 14.1 | codon alignments | Suyama et al. 2006 |
| Reconciliation | Notung | 2.9.1.5 | parsimony reconciliation | Chen et al. 2000; Stolzer et al. 2012 |
| Reconciliation | GeneRax | 2.1.3 | likelihood reconciliation (UndatedDL) | Morel et al. 2020 |
| Genome checks | miniprot | 0.18 | protein-to-genome gene models | Li 2023 |
| Traits | phytools (R) | 2.5-2 | Mk models, stochastic character maps | Revell 2024 |
| Environment | R; Python, Biopython | 4.5.3; 3.13, 1.88 | analysis scripts | R Core Team; Cock et al. 2009 |
