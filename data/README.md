# Data layout

## Tracked inputs and review products

| Location | Contents |
| --- | --- |
| [inventory/](inventory/README.md) | All 163 study datasets, the agreed 56-ant sample, the download manifest (73 datasets, the BUSCO gene set and the Pfam library), the GAGA vs RefSeq assembly comparison and endpoint checks. |
| [references/](references/README.md) | Four default protein queries, optional supporting references, excluded candidates and validation/provenance tables. |
| [sources/gaga/](sources/gaga/sources.json) | Small snapshots used to build the inventory, with source URLs, versions and hashes. |
| [sources/sample/](sources/sample/sources.json) | ERDA bundle listing and NCBI assembly reports for the agreed sample, with URLs, retrieval times and hashes. |
| [sources/references/](sources/references/sources.json) | NCBI/UniProt reference records, with source URLs, versions and hashes. |
| [archive/initial_candidates/](archive/initial_candidates/README.md) | The earlier 14-ant/two-outgroup survey. Kept as a historical record; no script reads it. |

The editable sample (56 ants, 4 outgroups) is [config/taxa_selection.tsv](../config/taxa_selection.tsv). Generated inventory tables are rebuilt with `make s00`, never edited by hand.

## Local data created during runs

These locations are created by the step scripts (see the [design system](../docs/design_system.md#2-repository-layout)):

- `raw/<source>/<dataset>/`: downloaded genomes, proteomes, CDS and annotations, written only by `s01_download` and made read-only. Ignored by Git.
  - `raw/gaga/<dataset_id>/`: the ERDA bundle, unchanged, and its contents unpacked next to it.
  - `raw/busco/<lineage>.<release>/`: the BUSCO gene set used by `s02`, tarball and unpacked contents.
  - `raw/pfam/<release>/`: the Pfam models and clan table used by `s03`, as published.
  - `raw/refseq/<accession>/`: protein, CDS, GFF3 and genome files with NCBI's names, plus NCBI's `md5checksums.txt` (and `annotation_hashes.txt` where NCBI has one).
- `cache/<step>/<key>/`: results of long jobs (for example BUSCO runs), keyed by their exact inputs and reused across runs (design system §3). Ignored by Git.
- `checksums/raw.sha256`: SHA-256 manifest of `raw/`, committed. Later steps verify it before reading raw data.
- `interim/<step>/`: large intermediate files. Ignored by Git.

Step outputs go in `results/<step>/` at the repository root (ignored), and provenance records in `logs/<step>/<run_id>/provenance.json` (committed). Reviewed results are copied to [docs/reports/](../docs/reports/README.md). Never commit a downloaded dataset or a scratch directory.

The original GAGA annotations are available as per-species bundles on ERDA (reachable since 16 November 2026, [#19](https://github.com/rafaelmdc/ant/issues/19)); see [docs/development/gaga_inventory.md](../docs/development/gaga_inventory.md#original-study-annotations-on-erda). All 73 datasets of the sample were downloaded and verified by `s01_download` on 17 November 2026 ([report](../docs/reports/s01_download/README.md)).
