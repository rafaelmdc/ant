# s00_preparation

## Purpose
Prepares the species inventory, the agreed sample with a source for every dataset, and the validated protein queries that later steps start from. It precedes proposal Step 1 and uses only committed metadata snapshots, no sequence data.

## Inputs
- `data/sources/gaga/`, `data/sources/sample/` and `data/sources/references/`: metadata and sequence-record snapshots, each with its SHA-256 recorded in `sources.json`.
- `config/families.tsv`: the families, their query files and the Step 3 in- and out-anchors.
- `config/taxa_selection.tsv`: the agreed 56 ants and 4 outgroups, each with its annotation source, any pinned RefSeq accession and the reason for inclusion.
- `data/references/reference_decisions.tsv`: accept/exclude decisions for each reference record.

## Method
`build_gaga_inventory.py` verified the snapshot checksums, joined the GAGA genome-quality table (163 datasets) to the dated reference tree, the orthology species list and NCBI BioProject metadata, and applied the taxon selection. It wrote the full inventory, the 56 selected ants with their study metrics and subfamily counts.

`fetch_sample_sources.py` (network, run by hand) saved the ERDA listing of GAGA's per-species bundles and NCBI Datasets v2 reports for every pinned RefSeq accession and for each RefSeq-annotated ant's current reference assembly; last run 17 November 2026. `build_sample_manifest.py` verified those snapshots and the sample (56 ants in 12 subfamilies, 4 outgroups), matched each GAGA ant to one bundle by dataset ID, built NCBI FTP URLs for each RefSeq assembly, checked RefSeq species names and that each pinned ant accession was NCBI's reference, and compared GAGA and RefSeq assembly size and scaffold N50 for the 13 ants with both. It also listed the BUSCO gene set for `s02` (`s02_busco_qc.lineage`), with the release and MD5 from BUSCO's file index (snapshot `busco_file_versions.tsv`, fetched with `fetch_sample_sources.py --busco-only` on 17 November 2026).

`prepare_reference_sequences.py` verified the reference snapshots, checked accession, length, amino-acid alphabet and existing domain annotations for 16 NCBI/UniProt records, and wrote one default query per family, optional supporting queries, the Step 3 anchor sets listed in `config/families.tsv`, audit FASTAs, a reference catalogue and QC tables. Five of the records, the Step 3 anchors Ves v 5 and four human proteins, were saved by `fetch_reference_sources.py` (network, run by hand) on 19 November 2026.

All scripts use only the Python standard library and ran in `ant-py`. `check_inventory_urls.py` (network, run by hand) sent HEAD requests, without downloading, to every manifest endpoint and NCBI genome candidate, and recorded availability in `data/inventory/url_checks.tsv`; last run 17 November 2026, 177/177 available.

## Decisions
- RefSeq accessions are pinned in the selection table, not looked up at download time — NCBI's reference for a species changes without notice. Each was NCBI's reference on 17 November 2026.
- The 13 ants with both sources also get their RefSeq annotation, marked `refseq_comparison` — used only to measure the effect of annotation method; GAGA's annotation is the one analysed.
- Same scaffold N50 is the test for "same assembly" — a summary statistic that GAGA's scaffold filtering leaves unchanged; sequence identity is checked after download.
- The six-ant pilot and *Drosophila* outgroup were retired with the 16 November scope; `pilot_taxa.tsv` was removed.
- Four default queries, one per family: Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169 and Ves v 3 B1A4F7. Supporting references are kept separate.
- Step 3 anchors: Ves v 5 Q05110 joins Sol i 3 as an Ag5 in-anchor, and Ves v 1 P49369 joins Sol i 1 for PLA1. Human GLIPR1 P48060 and GAPR-1 Q9H4G4 (CAP), and pancreatic lipase P16233 and lipoprotein lipase P06858, are the out-anchors. They are vertebrate proteins outside the venom families, chosen from the literature cited in the [PDR](../../PDR.md#step-3-rules).
- The partial *Dinoponera* PLA1 model and the conflicting *Dinoponera* hyaluronidase model are excluded from all query sets and kept for audit.
- Findings: [sample datasets report](../../docs/reports/s00_preparation/sample_datasets.md), [docs/gaga_inventory.md](../../docs/gaga_inventory.md) and [data/references/README.md](../../data/references/README.md).

## Outputs
- `data/inventory/`: `gaga_species_inventory.tsv`, `proposed_taxa.tsv`, `subfamily_summary.tsv`, `download_manifest.tsv`, `gaga_refseq_comparison.tsv`; plus `url_checks.tsv` from the URL check.
- `data/references/`: `queries/`, `supporting/`, `anchors/`, `audit/`, `reference_catalog.tsv`, `existing_domain_annotations.tsv`, `sequence_qc.tsv`.

These tables are committed. A rebuild must be byte-identical (`tests/test_s00_reproducible.py`).

## Run
`make s00` (rerun with `FORCE=1 make s00`). The network commands, run in a subshell so `common.sh`'s strict mode does not affect your terminal:

```sh
bash -c 'source scripts/lib/common.sh && in_env ant-py python scripts/s00_preparation/fetch_reference_sources.py ACCESSION...'   # reference snapshots; then FORCE=1 make s00
bash -c 'source scripts/lib/common.sh && in_env ant-py python scripts/s00_preparation/fetch_sample_sources.py'   # then FORCE=1 make s00
bash -c 'source scripts/lib/common.sh && in_env ant-py python scripts/s00_preparation/check_inventory_urls.py'   # after make s00
```
