# GAGA data inventory and proposed sample

> **Scope update, 16 November 2026:** the project now follows proposal v2 with 56 ants (GAGA annotations where available), hymenopteran outgroups (*Drosophila* dropped), and Ag5 and PLA1 as the core families. See the [decision record](../decision-record.md). The 38-ant sample, six-ant pilot and *Drosophila* records below are kept as the 5 November working record.

Checked on 5 November 2026 for issue #2 and its sub-issues #6–#8.

The metadata inventory is complete: **163 study datasets**, each matched by identifier to the published reference tree and the orthology species list. The proposed sample contains **38 ants across all 12 available subfamilies**, with **six pilot ants from six subfamilies**, plus *Drosophila melanogaster* as a separate proposed outgroup.

The inventory and proposed-sample scope of #2 and #6–#8 is complete, with unavailable resources recorded as required by their completion criteria. The original study annotations are **available from ERDA**. The share link and published archive page timed out on 5 November but returned HTTP 200 on 16 November 2026 ([#19](https://github.com/rafaelmdc/ant/issues/19)). All 38 proposed ants have a per-species bundle; see [Original study annotations on ERDA](#original-study-annotations-on-erda). Closing the inventory does not mean the selected genomes or annotations have been downloaded.

Endpoint checks verified **all 85 URLs** on 16 November, up from 83 of 85 on 5 November. They cover at least one genome endpoint for **all 38 proposed ants**, protein/CDS/GFF/genome endpoints for **13 alternative RefSeq ant datasets plus Drosophila**, and the two ERDA archive pages. Results, timestamps and URL provenance are in [url_checks.tsv](../../data/inventory/url_checks.tsv). A successful HEAD request establishes endpoint availability, not file integrity, sample identity or gene-model equivalence.

During verification, an earlier filename-suffix match was found to select CDS URLs for some genome fields: `_cds_from_genomic.fna.gz` also ends in `_genomic.fna.gz`. The historical candidate manifests and new alternative records were corrected, the builder now rejects transcript/CDS URLs in genome fields, and the 83 successful checks above were repeated against the corrected URLs. All successful endpoints reported `application/x-gzip`.

## Where to find the data

| Resource | Location | What was verified |
| --- | --- | --- |
| Genome-quality spreadsheet | [Authors' spreadsheet](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/01_Genome_assembly/GAGA_genome_stats.xlsx) | Retrieved; 163 rows with assembly statistics, gene counts and protein BUSCO results. |
| Names and subfamilies | [Authors' name list](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/04_Gene_re-annotation/Chemosensory_gene_families/GAGA_species_list.txt) | Retrieved; broader than the 163-row study table. Join by dataset ID rather than taking every row. |
| Reference phylogeny | [Dated ant tree](https://github.com/schraderL/GAGA/blob/2b6280c41a6600b69bbbbb87991b963811f9510e/06_Analyses/Orthology/GAGA_dated_phylogeny_newick.tre) | Retrieved; all 163 tip IDs match the quality table. This tree contains ants, not Drosophila. |
| Orthology metadata and methods | [Orthology directory](https://github.com/schraderL/GAGA/tree/2b6280c41a6600b69bbbbb87991b963811f9510e/06_Analyses/Orthology) | Retrieved the 163-ID species list and methods README. Scripts are available, but the actual deposited orthogroup sequence files have not been located or downloaded. |
| Original study assemblies and annotations | [ERDA share link](https://sid.erda.dk/sharelink/fU0yBp3NH5), [published archive](https://erda.ku.dk/archives/f31d56990b121c4a320b789d33e2810c/published-archive.html), [data DOI](https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc) | Reachable on 16 November 2026, after timing out on 5 November. A per-species bundle exists for all 38 proposed ants (HEAD checks), and one bundle's contents were listed. No bundle has been downloaded. See [below](#original-study-annotations-on-erda). |
| Deposited NCBI assemblies | [PRJNA1172379](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1172379), [PRJNA1159026](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1159026) | Retrieved complete current Datasets metadata responses: 146 and 1 records respectively. Current database counts are not the study's sample count. No genome payloads downloaded. |
| RefSeq alternatives | [Download manifest](../../data/inventory/download_manifest.tsv) | Thirteen selected ants have alternative annotated RefSeq datasets with verified listings and HEAD checks, including newly checked Ooceraea biroi and Acromyrmex echinatior. These can differ from the study assemblies and models. |
| Drosophila | [GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) | NCBI metadata and listings for protein, CDS, GFF and genome files verified. Annotation: NCBI-hosted FlyBase Release 6.54. This is a pinned available release, not a claim that it is the latest FlyBase release. |

Small metadata snapshots, source URLs, versions and SHA-256 checksums are stored in [data/sources/gaga](../../data/sources/gaga). The authors' repository is pinned at commit `2b6280c41a6600b69bbbbb87991b963811f9510e`. Source attribution and the upstream repository's GPL-3.0 license are available in the [original repository](https://github.com/schraderL/GAGA).

## How the inventory was assembled

The authors' genome-quality spreadsheet defines the 163-row universe. Its IDs were checked against the dated Newick tree and the orthology species list; both sets match exactly. The broader name list contains additional entries, including non-ant taxa, so it was joined by ID rather than used to define the sample.

The spreadsheet labels 144 rows GAGA, 17 NCBI and two OUT. The two OUT entries are *Formica* ants, despite their labels; they are not non-ant outgroups for our project. These prefixes are study identifiers, not taxonomic assignments. Two *Myrmecia croslandi* karyotypes are separate datasets, so dataset count should not be assumed to mean distinct named-species count.

Current NCBI project metadata was matched primarily by isolate ID. The output retains the matching method and current accession candidates. Matching an isolate or species does not establish that the current NCBI file is byte-identical to the study's final assembly. GAGA quality values always describe the authors' study dataset, not newer RefSeq alternatives.

BUSCO values are the authors' reported **protein** completeness values, using 5,991 Hymenoptera markers in this spreadsheet. They are distinct from the genome BUSCO and isoform-level BUSCO columns, both of which also exist in the source. No completeness scores were recalculated. Display flags below 95%/90% protein completeness or 500 kb scaffold N50 are review aids, not additional hard sampling rules.

## Sampling decisions

The three agreed criteria remain: broad evolutionary coverage, usable annotated genomes and relevance to contrasting sting/venom strategies. We retained all 12 available subfamilies, favoured genus breadth and added coverage in the major comparison groups. No Ag5/PLA1/hyaluronidase/DPP-IV hit was required for selection; these searches have not been run.

The four living subfamilies absent from this GAGA sample are Agroecomyrmecinae, Aneuretinae, Apomyrminae and Martialinae, using the 16-subfamily classification in the project planning. The proposed sample is representative of the available GAGA lineages, not all ant diversity.

The editable choices are in [taxa_selection.tsv](../../config/taxa_selection.tsv). Their generated review table, with quality values and reasons for inclusion, is [proposed_taxa.tsv](../../data/inventory/proposed_taxa.tsv). The proposal is ready for group review, not a claim of final biological character scoring.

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

These observations do not validate every genomic relative as a venom protein. A species-level sting and chemistry matrix has not yet been compiled. (**Update, 21 November 2026:** a draft is in [config/sting_traits.tsv](../../config/sting_traits.tsv); see the [Step 10 report](../reports/s10_trait_evolution/README.md).) Broad planning comparisons must not be used as a scored character matrix: Dorylinae vary, and myrmicine membership alone does not establish a functional sting. *Acromyrmex* is deliberately included as a fungus-growing lineage for which delivery traits require care.

## Original study annotations on ERDA

Checked on 16 November 2026. The share link lists the study's supplementary data (Vizueta et al. 2025). Folder `01_Genome_and_annotations/` contains one compressed bundle per dataset, plus a combined `01_Genome_and_annotations_allfiles.tar.gz`. Individual bundles download from:

```text
https://sid.erda.dk/share_redirect/fU0yBp3NH5/01_Genome_and_annotations/<GAGA-ID>_<Species_name>.tar.gz
```

Take exact filenames from the share listing. Some follow the species label literally, for example `GAGA-0392_Leptanilla_sp..tar.gz` and `GAGA-0522_Myrmecia_croslandi_2n4.tar.gz`.

- **All 38 proposed ants have a bundle**, and each returned HTTP 200 to a HEAD request. Sizes range from about 91 to 223 MB, about 5.2 GB in total. This includes the 13 ants with RefSeq alternatives and the six pilot ants.
- Streaming and listing the GAGA-0517 *Myrmecia pilosula* bundle, without saving it, showed eight files:
  - the full gene set: `*_final_annotation_repfilt_addreannot.pep.fasta.gz`, `.cds.fasta.gz` and `_v3fixed.gff3.gz`;
  - one representative isoform per gene, with partial and pseudogene copies of some families removed: `*_noparpse_representative.pep.fasta.gz`, `.cds.fasta.gz` and `_v3fixed.gff3.gz`;
  - the soft-masked genome assembly and the repeat GFF.
- The archive README describes the same layout for every species, and how each representative isoform was chosen. Other folders hold functional annotations, orthogroups (including a set with eight Apoidea outgroups), species trees, BUSCO alignments and the dated phylogeny.

The other bundles' contents have not been listed. **Update, 17 November 2026:** the bundles of all 50 GAGA-annotated ants in the agreed sample, including the 12 added from the proposal, are in the [download manifest](../../data/inventory/download_manifest.tsv), with sizes from the ERDA listing (90–223 MB, 6.86 GB in total); all answered HTTP 200. See the [sample datasets report](../reports/s00_preparation/README.md).

## Remaining retrieval work

**Update, 24 November 2026:** item 1 is done ([Step 1](../reports/s01_download/README.md), 17 November), and item 2's rule was applied in [Step 3](../reports/s03_homologs/README.md). The list is kept as written.

1. Download the bundles for the 50 GAGA-annotated ants (Step 1, [#13](https://github.com/rafaelmdc/ant/issues/13)). Bundle paths are in the manifest; record internal filenames and SHA-256 checksums, and check that annotation and genome identifiers match.
2. Use the **full** gene set, not the representative-isoform files (decided 16 November 2026; see the [decision record](../decision-record.md#data-and-annotation)). The representative set drops partial copies and pseudogenes of some families, which can hide exactly the absences Step 9 is meant to classify. In *Solenopsis invicta* (NCBI-0002) it also picked the wrong isoform for both core genes: a truncated 198-aa Ag5 model (`Sinv_g12585_i1`) and a 577-aa PLA1 model (`Sinv_g04017_i1`). The full set contains `Sinv_g12585_i2`, 234 aa and 98.3% identical to Sol i 3, and `Sinv_g04017_i3`, 346 aa and identical to Sol i 1 (EMBOSS `needle`). The NCBI-0002 annotation comes from GAGA's own pipeline (GeMoMa, StringTie and AUGUSTUS), not from RefSeq.
3. Resolve sample/accession details for records that do not match the two NCBI projects by isolate. Do not silently equate a newer assembly or a species-name match with the study sample.
4. Review the proposed sample with classmates, including low-completeness representatives and provisional species names.

Rebuild and validate the tables with `make s00` (see the [s00 README](../../scripts/s00_preparation/README.md)). This uses only the committed snapshots and Python's standard library; it does not download the selected genomes or run sequence searches.

Run `make check-urls` to refresh the endpoint checks. ERDA connection attempts failed throughout 5 November and succeeded on 16 November. The older `https://db.cngb.org/antbase/` and `/antbase/project` links served a general CNGBdb application shell and are no longer needed as an alternative route.
