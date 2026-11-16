# Ad hoc test run

This is the working area for [test-run #1](https://github.com/rafaelmdc/ant/issues/1). Run the first pilot step by step and inspect its outputs. Capture working commands before turning them into reusable scripts or Nextflow modules.

No pilot search, alignment or tree has been run yet. The current work here is a scaffold, not an executable pipeline.

## Inputs

- [Six pilot ants](../../data/inventory/pilot_taxa.tsv), chosen from six subfamilies.
- Drosophila melanogaster GCF_000001215.4, listed separately in the [download manifest](../../data/inventory/download_manifest.tsv).
- [Four default protein queries](../../data/references/queries/all_queries.faa), with family-to-file mapping in [config/families.tsv](../../config/families.tsv).
- [Reference validation findings](../../data/references/README.md), including excluded Dinoponera models.

All six pilot ants have original GAGA protein/CDS/GFF3/genome bundles on ERDA ([#19](https://github.com/rafaelmdc/ant/issues/19); [paths](../../docs/gaga_inventory.md#original-study-annotations-on-erda)). Download them, record checksums and check that annotation and genome identifiers match before treating the six-ant input set as ready. Search thresholds, software versions and species-tree markers remain to be chosen.

## Run record

Start a new record from the repository root:

```sh
cp analysis/test_run/RUN_TEMPLATE.md analysis/test_run/run_001.md
```

Use the same run ID for notes and generated files. Record the exact commands, working directory, tools/versions, input dataset versions, parameters, outputs and interpretation. Keep commands in the notes or an accompanying `.sh`/`.py` file in this directory. Mark unexecuted commands as planned; do not mix them with recorded results.

Large inputs belong in `data/raw/`; working files in `data/interim/test_run/run_001/` or `work/test_run/run_001/`; outputs in `results/test_run/run_001/`; logs in `logs/test_run/run_001/`. These locations are ignored by Git. Create them when a step actually needs them.

## Work sequence

1. Confirm and retrieve versioned datasets; check compatibility of proteins, CDS and genome annotations.
2. Record tool versions and choose explicit search parameters. Search the four families separately; use the four default queries first, with supporting references only when justified and recorded.
3. Inspect and curate candidates. Preserve distinct gene copies and record uncertain or missing hits.
4. Build and inspect one preliminary alignment per family; assess Drosophila homologues rather than assuming they are suitable roots.
5. Record what worked, unresolved problems, runtime/resource observations and the input/output files of each successful step. Document any justified exploratory tree analysis separately.

Independent species-tree marker selection is a separate task in [#5](https://github.com/rafaelmdc/ant/issues/5). Do not combine the four venom families into a species-tree alignment.

## Handoff to Nextflow

After the pilot establishes working commands and file formats, identify the reusable steps and move to the [modular workflow phase](../../workflow/README.md). Keep the pilot notes as evidence for parameter choices, curation rules and module inputs/outputs.
