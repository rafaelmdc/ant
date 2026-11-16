# Ad hoc test run

This is the working area for the ad hoc first run of the plan; the work is tracked in the [project tracker #1](https://github.com/rafaelmdc/ant/issues/1). Run each step and inspect its outputs. Capture working commands before turning them into reusable scripts or Nextflow modules.

No download, search, alignment or tree has been run yet. The current work here is a scaffold, not an executable pipeline.

## Inputs

- The 56-ant sample and four RefSeq outgroups in the [decision record](../../PDR.md#sampling). Test each step on a small subset before the full run. The earlier [six-ant pilot](../../data/inventory/pilot_taxa.tsv) is one option; adding one RefSeq ant and one outgroup also tests the second annotation source.
- [Default protein queries](../../data/references/queries/all_queries.faa), with family-to-file mapping and core/extension scope in [config/families.tsv](../../config/families.tsv).
- [Reference validation findings](../../data/references/README.md), including excluded Dinoponera models.

All 50 GAGA-annotated ants have protein/CDS/GFF3/genome bundles on ERDA ([#19](https://github.com/rafaelmdc/ant/issues/19); [paths](../../docs/gaga_inventory.md#original-study-annotations-on-erda)). Use the full gene sets, not the representative-isoform files. Download the bundles, record checksums and check that annotation and genome identifiers match. Methods follow proposal Steps 1–11; record the exact parameters used.

## Run record

Start a new record from the repository root:

```sh
cp analysis/test_run/RUN_TEMPLATE.md analysis/test_run/run_001.md
```

Use the same run ID for notes and generated files. Record the exact commands, working directory, tools/versions, input dataset versions, parameters, outputs and interpretation. Keep commands in the notes or an accompanying `.sh`/`.py` file in this directory. Mark unexecuted commands as planned; do not mix them with recorded results.

Large inputs belong in `data/raw/`; working files in `data/interim/test_run/run_001/` or `work/test_run/run_001/`; outputs in `results/test_run/run_001/`; logs in `logs/test_run/run_001/`. These locations are ignored by Git. Create them when a step actually needs them.

## Work sequence

The steps below are the start of the plan; the [decision record](../../PDR.md#work-tracking) maps every step to its issue.

1. Step 1 ([#13](https://github.com/rafaelmdc/ant/issues/13)): retrieve versioned datasets and check that proteins, CDS and genome annotations are compatible. Step 2 ([#31](https://github.com/rafaelmdc/ant/issues/31)): BUSCO completeness.
2. Step 3 ([#14](https://github.com/rafaelmdc/ant/issues/14)): record tool versions and choose explicit search parameters. Search Ag5 and PLA1 (core) separately; hyaluronidase and DPP-IV follow as the extension. Use the default queries first, with supporting references only when justified and recorded. Keep one isoform per gene, chosen by complete domain and match to the reference, and record the choice.
3. Inspect and curate candidates. Preserve distinct gene copies and record uncertain or missing hits.
4. Steps 4–5 ([#15](https://github.com/rafaelmdc/ant/issues/15)): build and inspect one preliminary alignment per family; root on the hymenopteran outgroups and check against midpoint rooting (proposal Step 5).
5. Record what worked, unresolved problems, runtime/resource observations and the input/output files of each successful step. Document any justified exploratory tree analysis separately.

The species tree uses BUSCO single-copy orthologues (proposal Step 7; [#5](https://github.com/rafaelmdc/ant/issues/5)). Do not combine the venom families into a species-tree alignment.

## Handoff to Nextflow

After the pilot establishes working commands and file formats, identify the reusable steps and move to the [modular workflow phase](../../workflow/README.md). Keep the pilot notes as evidence for parameter choices, curation rules and module inputs/outputs.
