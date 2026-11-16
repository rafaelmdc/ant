# Ant venom-gene phylogenetics

Course project investigating the evolution of four venom-associated gene families across 30–40 ant species:

- Antigen 5 (Ag5)
- Phospholipase A1 (PLA1)
- Hyaluronidase
- Dipeptidyl peptidase IV (DPP-IV)

We plan to infer a separate tree for each family and compare their histories with a multilocus ant species tree and a published reference phylogeny. Drosophila is the proposed outgroup, subject to validating suitable homologues for each analysis.

The first test run will be **ad hoc**: run and inspect individual steps, recording commands and decisions. Once the steps and file formats are established, we will implement a **modular Nextflow workflow**. No Nextflow pipeline or BLAST analysis has been run yet.

## Start here

1. Read the [project decision record](PDR.md).
2. Review the [38-ant proposal](data/inventory/proposed_taxa.tsv) and [six-ant pilot](data/inventory/pilot_taxa.tsv). The [full inventory](data/inventory/gaga_species_inventory.tsv) contains all 163 study datasets.
3. Use the [four default reference queries](data/references/queries/all_queries.faa), one per family. Four [supporting references](data/references/supporting/all_supporting_queries.faa) are optional; see the [validation findings](data/references/README.md).
4. Follow the [ad hoc test-run guide](analysis/test_run/README.md) and record each run with its notes template.

## Repository layout

```text
PDR.md                    Project scope and decisions
config/                   Taxon selection and reference-file mapping
data/
  inventory/              Full inventory, proposed sample and download manifest
  references/             Reference FASTAs, curation decisions and validation
  sources/                Small source snapshots with provenance/checksums
  archive/                Earlier survey, retained for provenance
analysis/test_run/        Ad hoc pilot guide, run notes and future pilot scripts
scripts/
  inventory/              Inventory preparation and URL-check helpers
  references/             Reference preparation and validation helper
environments/             Environment/version documentation
reports/                  Small, reviewed artifacts from completed analyses
docs/                     Findings and proposal documents
workflow/                 Plan for the later modular Nextflow implementation
```

Large downloads go in `data/raw/`, intermediate files in `data/interim/` or `work/`, and run outputs in `results/test_run/<run_id>/`. These generated locations are ignored by Git. Keep reviewed notes and small curation decisions in the repository. See the [data guide](data/README.md).

## Preparation helpers

From the repository root, rebuild the existing metadata and reference products:

```sh
python scripts/inventory/build_gaga_inventory.py
python scripts/references/prepare_reference_sequences.py
```

Both use committed snapshots and Python's standard library. They do not run the biological analyses. The optional network check and helper details are in [scripts/README.md](scripts/README.md).

## Current status

Inventory and reference preparation are complete. The proposed sample has 38 ants across 12 subfamilies; the default query set has four proteins. The original GAGA annotation archive (ERDA) became reachable again on 16 November 2026 ([#19](https://github.com/rafaelmdc/ant/issues/19)). All 38 proposed ants, including the six pilot ants, have a per-species bundle with protein, CDS, GFF3 and genome files. None has been downloaded yet; recording paths and checksums belongs to pilot retrieval ([#13](https://github.com/rafaelmdc/ant/issues/13)). Species-tree markers, search parameters and analysis environments remain to be chosen; proteomics is deferred.

Track work in the [test-run issue tree](https://github.com/rafaelmdc/ant/issues/1). Link run notes, methods and reviewed outputs to the relevant issues.

Further context: [GAGA inventory findings](docs/gaga_inventory.md), [updated proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf), and the [later Nextflow plan](workflow/README.md). The v2 proposal describes a narrower RefSeq-only alternative; see the [proposal review note](docs/proposals/README.md) before changing the working sample or gene-family scope.
