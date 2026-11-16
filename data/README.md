# Data layout

## Tracked inputs and review products

| Location | Contents |
| --- | --- |
| [inventory/](inventory/README.md) | All 163 study datasets, the 38-ant proposal, six-ant pilot, download manifest and endpoint checks. |
| [references/](references/README.md) | Four default protein queries, optional supporting references, excluded candidates and validation/provenance tables. |
| [sources/gaga/](sources/gaga/sources.json) | Small snapshots used to build the inventory, with source URLs, versions and hashes. |
| [sources/references/](sources/references/sources.json) | NCBI/UniProt reference records, with source URLs, versions and hashes. |
| [archive/initial_candidates/](archive/initial_candidates/README.md) | The earlier 14-ant/two-outgroup survey. It is retained as an input to alternative-download metadata, not the selected sample. |

The editable ant sample is [config/taxa_selection.tsv](../config/taxa_selection.tsv). Generated inventory tables should be rebuilt through the helper rather than independently edited.

## Local data created during runs

These directories are created when needed and are ignored by Git:

- `data/raw/<source>/<dataset_id>/<version>/`: downloaded genomes, proteomes, CDS and annotations. Keep original names and matching versions; record download URLs and checksums in run notes.
- `data/interim/test_run/<run_id>/`: extracted or curated working sequences and other intermediate data.
- `work/test_run/<run_id>/`: disposable indexes and scratch files.
- `results/test_run/<run_id>/`: search tables, candidate summaries, alignments, trees and reports from an actual run.
- `logs/test_run/<run_id>/`: command output and execution logs.

Retain small, reviewed decisions and run summaries under [analysis/test_run/](../analysis/test_run/README.md). Put small alignments, trees, figures or candidate summaries selected for review under [reports/test_run/<run_id>/](../reports/README.md) and link them from the notes. Avoid committing a whole downloaded dataset or scratch directory.

The original GAGA annotations are available as per-species bundles on ERDA (reachable since 16 November 2026, [#19](https://github.com/rafaelmdc/ant/issues/19)); see [docs/gaga_inventory.md](../docs/gaga_inventory.md#original-study-annotations-on-erda). None has been downloaded yet. A listed or available file is not evidence that it has been retrieved or checked.
