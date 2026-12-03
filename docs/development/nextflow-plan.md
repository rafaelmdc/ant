# Later phase: modular Nextflow

Implementation is deferred until the step scripts in `scripts/sNN_*/` (see the [design system](../design_system.md)) have established working commands, data formats and curation decisions. Nextflow modules will wrap those `run.sh` steps rather than reimplement them. This note is the migration plan only; there is no runnable Nextflow entry point or configuration.

The intended layout, when implemented, is a top-level `workflow/` directory:

```text
workflow/
  main.nf                 Workflow entry point
  nextflow.config         Shared execution settings
  modules/local/          Individual validated tool steps
  subworkflows/local/     Related steps composed into family/marker analyses
  conf/                   Tested execution/environment profiles
```

Use explicit file inputs and outputs for each module. Keep the gene-family analyses (core: Ag5 and PLA1; extension: hyaluronidase and DPP-IV) distinct from the independent species-tree marker analysis. Derive module boundaries from the step folders rather than assuming them now. Manual curation decisions must remain visible and traceable, even if some surrounding steps become automated.

Tool versions, parameters and file contracts are already recorded in `envs/`, `config/params.toml`, the step READMEs and provenance records. During migration, compare Nextflow outputs with a recorded `make sNN` run. The existing `config/` tables and source/reference preparation helpers can be reused where appropriate, but no Nextflow input schema or command-line interface has been fixed yet.
