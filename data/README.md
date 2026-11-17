# Data layout

## Tracked inputs and review products

| Location | Contents |
| --- | --- |
| [inventory/](inventory/README.md) | All 163 study datasets, Rafael's 38-ant proposal and six-ant pilot (the agreed 56-ant sample is in [PDR.md](../PDR.md#sampling)), download manifest and endpoint checks. |
| [references/](references/README.md) | Four default protein queries, optional supporting references, excluded candidates and validation/provenance tables. |
| [sources/gaga/](sources/gaga/sources.json) | Small snapshots used to build the inventory, with source URLs, versions and hashes. |
| [sources/references/](sources/references/sources.json) | NCBI/UniProt reference records, with source URLs, versions and hashes. |
| [archive/initial_candidates/](archive/initial_candidates/README.md) | The earlier 14-ant/two-outgroup survey. It is retained as an input to alternative-download metadata, not the selected sample. |

The editable ant sample is [config/taxa_selection.tsv](../config/taxa_selection.tsv). Generated inventory tables are rebuilt with `make s00`, never edited by hand.

## Local data created during runs

These locations are created by the step scripts (see the [design system](../docs/design_system.md#2-repository-layout)):

- `raw/<source>/<dataset>/`: downloaded genomes, proteomes, CDS and annotations, written only by `s01_download` and made read-only. Ignored by Git.
- `checksums/raw.sha256`: SHA-256 manifest of `raw/`, committed. Later steps verify it before reading raw data.
- `interim/<step>/`: large intermediate files. Ignored by Git.

Step outputs go in `results/<step>/` at the repository root (ignored), and provenance records in `logs/<step>/<run_id>/provenance.json` (committed). Reviewed results are copied to [docs/reports/](../docs/reports/README.md). Never commit a downloaded dataset or a scratch directory.

The original GAGA annotations are available as per-species bundles on ERDA (reachable since 16 November 2026, [#19](https://github.com/rafaelmdc/ant/issues/19)); see [docs/gaga_inventory.md](../docs/gaga_inventory.md#original-study-annotations-on-erda). None has been downloaded yet. A listed or available file is not evidence that it has been retrieved or checked.
