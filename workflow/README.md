# Later phase: modular Nextflow

Implementation is deferred until the [ad hoc test run](../analysis/test_run/README.md) establishes working commands, data formats and curation decisions. This directory currently contains the migration plan only; there is no runnable Nextflow entry point or configuration.

The intended layout, when implemented, is:

```text
workflow/
  main.nf                 Workflow entry point
  nextflow.config         Shared execution settings
  modules/local/          Individual validated tool steps
  subworkflows/local/     Related steps composed into family/marker analyses
  conf/                   Tested execution/environment profiles
```

Use explicit file inputs and outputs for each module. Keep the gene-family analyses (core: Ag5 and PLA1; extension: hyaluronidase and DPP-IV) distinct from the independent species-tree marker analysis. Derive module boundaries from the pilot's successful steps rather than assuming them now. Manual curation decisions must remain visible and traceable, even if some surrounding steps become automated.

Before implementation, capture the pilot's tool versions, parameters, file contracts, failed cases and resource observations. During migration, compare outputs with a documented pilot run. The existing `config/` tables and source/reference preparation helpers can be reused where appropriate, but no Nextflow input schema or command-line interface has been fixed yet.
