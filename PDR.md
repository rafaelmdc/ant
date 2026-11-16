# Project decision record: Venom-gene evolution across ants

Date: 5 November 2026  
Status: Working scope agreed in discussion; pending classmate and professor review.

This record captures the decisions agreed in discussion. The [updated proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf) is available for group review; it outlines a narrower RefSeq-only alternative with different families/outgroups. Those differences need to be reconciled before changing the working plan recorded here. This record does not mean that the species list or analyses have already been completed.

## Project question

How do the evolutionary histories of four venom-associated gene families compare with a multilocus ant phylogeny and the published reference phylogeny, and what do those comparisons suggest about gene retention, duplication and possible loss across ants with different venom strategies?

The agreed target families are **Antigen 5 (Ag5), phospholipase A1 (PLA1), hyaluronidase and dipeptidyl peptidase IV (DPP-IV)**. These are gene-family investigations: related genomic copies may have functions outside venom.

We are interested in whether venom-associated genes persist when venom delivery changes. Gene presence, expression and biological activity are different observations, so the project must distinguish them.

## Agreed scope

- Target **30–40 ant species**, plus outgroups counted separately.
- Aim for broad coverage of the **12 ant subfamilies represented in GAGA**, subject to usable data. All ants belong to the family Formicidae; these groups are subfamilies.
- Build a **multilocus estimate of species relationships** using independent, reliable single-copy nuclear orthologues.
- Build **four separate gene-family trees** for Ag5, PLA1, hyaluronidase and DPP-IV, retaining distinct gene copies within each species.
- Compare the two trees and the published reference phylogeny to investigate retention, candidate duplications and possible losses.
- Use existing published venom or expression evidence to help interpret results where available.
- Use independent single-copy markers for the species tree, separately from the four venom-associated families. Both analyses are part of the agreed scope.

A gene tree is a phylogenetic tree, but its history can differ from the species history. Multiple Ag5 copies do not replace the independent genes needed for the species-tree analysis.

## Three species-selection criteria

| Criterion | Application |
| --- | --- |
| Broad evolutionary coverage | Select 30–40 ants across the available GAGA subfamilies. Prefer different genera where practical and avoid concentrating the sample in a few groups. |
| Usable sequence data | Require a reasonably complete genome with usable gene/protein annotations. Record the exact assembly and annotation versions. |
| Relevance to the biological question | Include contrasting sting and venom strategies, with both stinging and stingless lineages. Retain *Solenopsis invicta* as a known Ag5 allergen reference. |

These are the initial selection criteria. Detailed assembly, annotation and alignment checks belong in the analysis workflow; a formal scoring system is unnecessary.

Do not require a pre-existing Ag5 annotation for inclusion. A species without an initial Ag5 hit may be informative, and should remain labelled **not detected** until investigated.

## Data sources and outgroups

The **Global Ant Genomics Alliance (GAGA)** is a research collaboration whose 2025 study analysed 163 ant genomes spanning 12 subfamilies. Its public data and published phylogeny are the preferred starting point. GAGA is a data source and collaboration, not a tree-building program.

Prefer GAGA annotations for consistency, supplementing them with RefSeq when useful. Confirm the exact files and overlap with the reference tree before fixing the species list.

**Drosophila is the proposed outgroup**, replacing the earlier wasp and bee outgroup plan. Drosophila melanogaster GCF_000001215.4 has been selected as the pilot input candidate and its annotation-file listings checked; homologue/rooting suitability remains untested. For the species analysis, recover the same orthologous markers in Drosophila. For the Ag5 tree, identify an appropriately related CAP-family homologue and assess alignment quality and rooting separately. Drosophila is evolutionarily distant from ants, so its suitability must be evaluated rather than assumed from its position outside Formicidae. A Drosophila homologue is not automatically a venom Ag5 orthologue.

The archived [candidate table](data/archive/initial_candidates/candidate_taxa.tsv) and [JSON download manifest](data/archive/initial_candidates/candidate_taxa.json) contain an earlier shortlist of **14 ants and two historical outgroup candidates (wasp and bee)**. This shortlist has been superseded by the 38-ant proposal and Drosophila outgroup. The files remain as source metadata for alternative RefSeq downloads. File availability does not confirm Ag5 presence or sequence quality.

## Core work and optional extensions

Reference validation update, 5 November 2026: [reference retrieval and validation](data/references/README.md) produced **four default protein queries, one per family**, plus four optional supporting references kept separately. Default queries are Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169 and Ves v 3 B1A4F7. Additional examples do not increase the number of target gene families or change the selected taxa/outgroup. The partial Dinoponera PLA1 model and the hyaluronidase model with a length/domain conflict are excluded from the query sets and documented for pilot curation. No BLAST, alignment or new domain prediction was performed in this stage.

The core project consists of selecting taxa, recovering and checking sequences, aligning independent species-tree markers and each venom-associated family separately, inferring supported trees, and comparing their histories. Candidate losses require a direct genome search before being interpreted as biological absence.

Proposed workflow, repeated separately for each of the four families:

1. Download the selected annotated genomes, proteins and coding sequences, including the chosen Drosophila data.
2. Obtain protein references supported by published venom evidence for each family, including Sol i 3 for Ag5. Additional references can improve recovery of divergent copies.
3. Search annotated proteins with BLASTp. Use tBLASTn against genome assemblies to investigate missing or incomplete candidates; reconstruct coding sequences across exons rather than treating individual BLAST fragments as full genes.
4. Check candidate coverage, the expected domains for the target family and gene models. Distinguish PLA1 from other phospholipase families and DPP-IV from related peptidases. Remove redundant transcript isoforms while preserving distinct gene copies. A BLAST hit is a candidate homologue, not proof of venom function.
5. Align the homologous protein sequences, inspect the alignment and exclude unreliable regions where justified.
6. Infer each gene-family tree with branch support, assess the proposed Drosophila root separately for each family, and compare with the ant reference phylogeny and the multilocus estimate. Do not assume that a suitable Drosophila homologue is recoverable for every family.

For the multilocus analysis, recover independent single-copy orthologues, align each gene separately and combine them using a suitable multilocus inference method. Do not concatenate different paralogues or the four venom families as though they were equivalent species-tree markers. The number and identities of independent species-tree markers remain to be selected after a recovery pilot.

Published ant-venom evidence supports investigating all four families. A proteomics study of *Dinoponera quadriceps* reported Ag5-related allergen, PLA1, hyaluronidase-like and DPP-IV proteins. Its reported reference accessions are starting points to verify, not final validated seed choices: Ag5-related XP_014469499.1, PLA1 XP_014477282.1, hyaluronidase-like XP_014477391.1 and DPP-IV XP_014479089.1. This strengthens the case for retaining *D. quadriceps* in the sample. The cross-species recovery and orthology of these targets have not yet been tested.

Expected outputs:

- A species and data-source table with reasons for inclusion.
- A multilocus tree compared with the published ant reference tree.
- Four gene-family trees with support values and published venom references identified.
- A table of copies, apparent absences and available published venom evidence for each family.
- Reproducible commands or scripts and a report explaining findings and uncertainty.

**Proteomics is deferred for a later decision.** New RNA-seq quantification, selection tests, formal ancestral-state analyses and extensive reconciliation comparisons are also optional extensions, rather than core commitments. A formal gene–species tree reconciliation may be added if time and tree quality permit. Exact marker numbers, software and inference methods remain to be chosen.

## Interpretation limits

- A retained gene is not proof that its protein is present or active in venom.
- An initial missing hit is not proof of gene loss; annotation gaps and assembly gaps must be considered.
- A disagreement between trees does not by itself demonstrate functional change or duplication/loss. Weak phylogenetic signal and other explanations must be assessed.
- Multiple species sharing a trait do not necessarily represent independent evolutionary transitions.
- Existing expression evidence can support a venom association. Claims of activation, deactivation or altered biological activity need the corresponding expression or functional evidence.

The project remains informative if Ag5 is retained in stingless lineages. Explaining what those copies do may require work beyond this project's scope.

## Computing and feasibility

The group has access to 16-core PCs. The working assessment is that 30–40 ants is a reasonable target for the proposed tree analyses. RAM, storage, orthologue recovery and manual curation also affect feasibility; no runtime or memory benchmark has yet been performed. Limit downstream analyses before reducing useful evolutionary coverage.

## Implementation phases

The first test run will be **ad hoc**. Run individual steps, inspect results and record exact commands, dataset versions, tool versions, parameters and decisions under [analysis/test_run](analysis/test_run/README.md). The repository scaffold does not launch searches or fix analysis parameters.

After the pilot establishes working steps and file formats, implement a **modular Nextflow workflow** following the [migration plan](workflow/README.md). Nextflow implementation is deferred; no workflow code, profiles or analysis environment are being claimed as tested. Reuse successful pilot commands and preserve manual curation provenance.

## Items for review and next steps

Inventory update, 5 November 2026: the [full metadata inventory](data/inventory/gaga_species_inventory.tsv) contains 163 study datasets, matched to the reference-tree and orthology IDs. A [38-ant sample](data/inventory/proposed_taxa.tsv) spanning all 12 available subfamilies and a [six-ant pilot](data/inventory/pilot_taxa.tsv) are proposed for group review. *Drosophila melanogaster* GCF_000001215.4, with the NCBI-hosted FlyBase Release 6.54 annotation, is the proposed pilot outgroup. See [inventory findings](docs/gaga_inventory.md) for quality exceptions and provenance. Original study annotation paths remain unverified because ERDA access timed out; the proposal does not constitute completed sequence recovery or final trait scoring.

Inventory completion: #2's metadata and proposed-sample scope is complete. [Endpoint checks](data/inventory/url_checks.tsv) confirm a genome route for all 38 proposed ants and annotated RefSeq alternatives for 13 ants plus Drosophila. Original annotation acquisition is tracked separately in [#19](https://github.com/rafaelmdc/ant/issues/19), under the pilot retrieval task; it must be resolved before assuming the pilot's protein inputs are ready.

Archive update, 16 November 2026: ERDA is reachable again, and all 38 proposed ants have a per-species bundle with protein, CDS, GFF3 and genome files. The acquisition route for #19 is confirmed; download, checksums and identifier checks belong to the pilot retrieval task #13. See [inventory findings](docs/gaga_inventory.md#original-study-annotations-on-erda). The scope changes agreed on 16 November are in the [changelog](CHANGELOG.md); this record has not yet been revised to match them.

1. Confirm with the professor that the proposed species-tree and gene-family comparison meets the course requirements.
2. Review the proposed 38-ant sample with classmates and finalise it using the three criteria above.
3. Resolve annotation acquisition, verify dataset versions as downloaded and compile species-specific sting/venom information.
4. Choose the single-copy marker panel and tree methods after a small sequence-recovery pilot.
5. Use the validated reference sequences in the ad hoc pilot; assess Drosophila homologue/rooting suitability for each analysis.
6. Finalise the workflow, responsibilities and timetable with classmates.

## Sources

- [Updated project proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf), pending reconciliation with this decision record.
- [Vizueta et al. (2025), Adaptive radiation and social evolution of the ants](https://pubmed.ncbi.nlm.nih.gov/40527318/).
- [GAGA code repository and link to deposited data](https://github.com/schraderL/GAGA).
- [NCBI annotated eukaryotic genomes](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/all/).
- [AntWeb Formicidae classification](https://www.antweb.org/description.do?family=formicidae&museumCode=AFRC&rank=family).
- [NCBI BLAST program selection](https://blast.ncbi.nlm.nih.gov/doc/blast-quick-start-guide/chooseblastprogram.html).
- [Bottom-Up Proteomic Analysis of Polypeptide Venom Components of the Giant Ant Dinoponera quadriceps (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6722740/).
- [Peptide toxins that target vertebrate voltage-gated sodium channels underly the painful stings of harvester ants (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10821600/).
