# GAGA data inventory and proposed sample

Checked on 5 November 2026 for issue #2 and its sub-issues #6–#8.

The metadata inventory is complete: **163 study datasets**, each matched by identifier to the published reference tree and the orthology species list. The proposed sample contains **38 ants across all 12 available subfamilies**, with **six pilot ants from six subfamilies**, plus *Drosophila melanogaster* as a separate proposed outgroup.

The original study annotation downloads are **not yet verified**. ERDA's share link and published archive landing page timed out. The source metadata and proposed sample can be reviewed now, but retrieving the original study protein/CDS/GFF files remains an open task under #6. Issue #2 should remain open until that task is resolved or the group explicitly chooses a documented alternative.

## Where to find the data

| Resource | Location | What was verified |
| --- | --- | --- |
| Genome-quality spreadsheet | [Authors' spreadsheet](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/01_Genome_assembly/GAGA_genome_stats.xlsx) | Retrieved; 163 rows with assembly statistics, gene counts and protein BUSCO results. |
| Names and subfamilies | [Authors' name list](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/04_Gene_re-annotation/Chemosensory_gene_families/GAGA_species_list.txt) | Retrieved; broader than the 163-row study table. Join by dataset ID rather than taking every row. |
| Reference phylogeny | [Dated ant tree](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/06_Analyses/Orthology/GAGA_dated_phylogeny_newick.tre) | Retrieved; all 163 tip IDs match the quality table. This tree contains ants, not Drosophila. |
| Orthology metadata and methods | [Orthology directory](https://github.com/schraderL/GAGA/tree/2b6280c41a6600b69bbbbb87991b963811f9510e/06_Analyses/Orthology) | Retrieved the 163-ID species list and methods README. Scripts are available, but the actual deposited orthogroup sequence files have not been located or downloaded. |
| Original study assemblies and annotations | [ERDA share link](https://sid.erda.dk/sharelink/fU0yBp3NH5), [published archive](https://erda.ku.dk/archives/f31d56990b121c4a320b789d33e2810c/published-archive.html), [data DOI](https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc) | The DOI registry confirms the archive title and landing URL. The archive itself timed out; individual protein/CDS/GFF paths are unverified. |
| Deposited NCBI assemblies | [PRJNA1172379](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1172379), [PRJNA1159026](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1159026) | Retrieved complete current Datasets metadata responses: 146 and 1 records respectively. Current database counts are not the study's sample count. No genome payloads downloaded. |
| RefSeq alternatives | [Download manifest](../data/inventory/download_manifest.tsv) | Eleven selected ants have alternative annotated RefSeq datasets from the earlier verified listing survey. These can differ from the study assemblies and models. |
| Drosophila | [GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) | NCBI metadata and listings for protein, CDS, GFF and genome files verified. Annotation: NCBI-hosted FlyBase Release 6.54. This is a pinned available release, not a claim that it is the latest FlyBase release. |

Small metadata snapshots, source URLs, versions and SHA-256 checksums are stored in [data/sources/gaga](../data/sources/gaga). The authors' repository is pinned at commit `2b6280c41a6600b69bbbbb87991b963811f9510e`. Source attribution and the upstream repository's GPL-3.0 license are available in the [original repository](https://github.com/schraderL/GAGA).

## How the inventory was assembled

The authors' genome-quality spreadsheet defines the 163-row universe. Its IDs were checked against the dated Newick tree and the orthology species list; both sets match exactly. The broader name list contains additional entries, including non-ant taxa, so it was joined by ID rather than used to define the sample.

The spreadsheet labels 144 rows GAGA, 17 NCBI and two OUT. The two OUT entries are *Formica* ants, despite their labels; they are not non-ant outgroups for our project. These prefixes are study identifiers, not taxonomic assignments. Two *Myrmecia croslandi* karyotypes are separate datasets, so dataset count should not be assumed to mean distinct named-species count.

Current NCBI project metadata was matched primarily by isolate ID. The output retains the matching method and current accession candidates. Matching an isolate or species does not establish that the current NCBI file is byte-identical to the study's final assembly. GAGA quality values always describe the authors' study dataset, not newer RefSeq alternatives.

BUSCO values are the authors' reported **protein** completeness values, using 5,991 Hymenoptera markers in this spreadsheet. They are distinct from the genome BUSCO and isoform-level BUSCO columns, both of which also exist in the source. No completeness scores were recalculated. Display flags below 95%/90% protein completeness or 500 kb scaffold N50 are review aids, not additional hard sampling rules.

## Sampling decisions

The three agreed criteria remain: broad evolutionary coverage, usable annotated genomes and relevance to contrasting sting/venom strategies. We retained all 12 available subfamilies, favoured genus breadth and added coverage in the major comparison groups. No Ag5/PLA1/hyaluronidase/DPP-IV hit was required for selection; these searches have not been run.

The four living subfamilies absent from this GAGA sample are Agroecomyrmecinae, Aneuretinae, Apomyrminae and Martialinae, using the 16-subfamily classification in the project planning. The proposed sample is representative of the available GAGA lineages, not all ant diversity.

The editable choices are in [proposed_taxa_selection.tsv](../data/proposed_taxa_selection.tsv). Their generated review table, with quality values and reasons for inclusion, is [proposed_taxa.tsv](../data/inventory/proposed_taxa.tsv). The proposal is ready for group review, not a claim of final biological character scoring.

## Quality exceptions and identity checks

| Dataset | Why retain it | Limitation |
| --- | --- | --- |
| GAGA-0392, *Leptanilla* sp. | Only available Leptanillinae representative. | Protein BUSCO 93.5%; scaffold N50 128,633 bp; provisional species identity. |
| GAGA-0537, *Proceratium cf. bruelheidei* | Proceratiinae representation. | Protein BUSCO 83.3%; scaffold N50 18,029 bp. All four available Proceratiinae have protein completeness below 84%. |
| GAGA-0580, *Probolomyrmex* sp. | Second Proceratiinae genus and the most contiguous available assembly in that subfamily. | Protein BUSCO 80.7%, despite scaffold N50 858,943 bp; provisional species identity. Contiguity does not imply completeness. |
| GAGA-0234, *Typhlomyrmex rogenhoferi* | Second available Ectatomminae genus. | Protein BUSCO 91.8%; scaffold N50 79,277 bp. |
| NCBI-0012, *Pogonomyrmex barbatus* | Adds harvester-ant biological context. | Study annotation protein BUSCO 94.5%; a newer RefSeq alternative exists, whose quality must be assessed separately if used. |

Keep these in exploratory sampling, but treat missing hits as unresolved. If they yield incomplete alignments, analyse reliable subsets and report the effect of excluding them. A species can contribute to some family trees even when it lacks a usable sequence for another family.

Select GAGA-0522 for *Myrmecia croslandi* (2n=4); do not also count GAGA-0521 (2n=2) as another named species. Preserve GAGA-0024's *Lasius flavus s1* label: the source distinguishes s1/s2, and it should not be assumed to be the exact population examined in published venom work. Preserve other `sp.` and `cf.` labels until identity is clarified.

## Biological evidence and unresolved trait scoring

Published evidence motivates several inclusions:

- *Dinoponera quadriceps*: [venom proteomics](https://pmc.ncbi.nlm.nih.gov/articles/PMC6722740/) reports candidates corresponding to all four target families.
- *Myrmica rubra*: [proteotranscriptomic venom study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9147725/) reports CAP-superfamily proteins.
- *Lasius flavus*: [venom-gland study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9961005/) provides context for venom-associated gene expression in a formicine. The GAGA sample/population identity still needs checking.
- *Solenopsis invicta*: the project retains it as the characterised Sol i 3 reference species, as recorded in the original proposal. Reference accession validation belongs to #9.

These observations do not validate every genomic relative as a venom protein. A species-level sting and chemistry matrix has not yet been compiled. Broad planning comparisons must not be used as a scored character matrix: Dorylinae vary, and myrmicine membership alone does not establish a functional sting. *Acromyrmex* is deliberately included as a fungus-growing lineage for which delivery traits require care.

## Remaining retrieval work

1. Recheck ERDA access and record the exact original protein/CDS/GFF filenames and versions. Blank manifest fields are intentional; no paths were invented.
2. If the archive remains inaccessible, document an alternative per taxon before the pilot. Existing RefSeq alternatives cover only part of the selected sample; mixing annotations requires explicit provenance and isoform handling.
3. Resolve sample/accession details for records that do not match the two NCBI projects by isolate. Do not silently equate a newer assembly or a species-name match with the study sample.
4. Review the proposed sample with classmates, including low-completeness representatives and provisional species names.

Rebuild and validate the tables with `python scripts/build_gaga_inventory.py`. This uses only the committed snapshots and Python's standard library; it does not download the selected genomes or run sequence searches.
