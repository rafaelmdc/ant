# Ant venom-gene phylogenetics

Course project investigating the evolution of four venom-associated gene families across 30–40 ant species:

- Antigen 5 (Ag5)
- Phospholipase A1 (PLA1)
- Hyaluronidase
- Dipeptidyl peptidase IV (DPP-IV)

We plan to infer a separate tree for each family and compare their histories with a multilocus ant species tree and a published reference phylogeny. Drosophila is the proposed outgroup, subject to validating suitable homologues for each analysis.

## Project documents

- [Validated reference proteins](data/references/README.md): four default queries, four optional supporting references, provenance and validation findings. Reference retrieval is complete; no BLAST searches have been run.
- [GAGA inventory findings](docs/gaga_inventory.md): data sources, the 38-ant proposal and unresolved retrieval questions.
- [Full GAGA inventory: 163 datasets](data/inventory/gaga_species_inventory.tsv), [proposed sample: 38 ants](data/inventory/proposed_taxa.tsv), and [six-ant pilot](data/inventory/pilot_taxa.tsv). See the [table guide](data/inventory/README.md) for the difference between these files.
- [Project decision record](PDR.md): agreed scope, sampling criteria, workflow, limitations and outstanding decisions.
- [Original Ag5 proposal](Ag5_ants_proposal_v2.pdf): the starting proposal, before expansion to four gene families.
- [Provisional species table](data/candidate_taxa.tsv): earlier data-availability survey of 14 ants and two historical outgroup candidates. This is not the final sample.
- [Download manifest](data/candidate_taxa.json): assembly versions and download links from that survey.

## Current status

The metadata inventory is complete for all 163 study datasets, with a proposed 38-ant sample across 12 subfamilies. Endpoint checks confirm a genome route for every proposed ant and annotated RefSeq alternatives for 13 ants plus Drosophila. Original GAGA annotation retrieval remains tracked in [issue #19](https://github.com/rafaelmdc/ant/issues/19) because ERDA times out. Sequence recovery and phylogenetic analyses have not yet been run.

The immediate work is to resolve the original annotation download paths, review the proposed sample and pilot sequence recovery using the validated references before scaling up. Proteomics is deferred for a later decision.

Use GitHub Issues and sub-issues to organise these tasks and record decisions. Link analysis outputs and methods back to the relevant issues.
