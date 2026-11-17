# s00_preparation

## Purpose
Prepares the species inventory, the proposed GAGA sample and the validated protein queries that later steps start from. It precedes proposal Step 1 and uses only committed metadata snapshots, no sequence data.

## Inputs
- `data/sources/gaga/` and `data/sources/references/`: metadata and sequence-record snapshots, each with its SHA-256 recorded in `sources.json`.
- `config/taxa_selection.tsv`: the selected GAGA datasets and the reason for each.
- `data/references/reference_decisions.tsv`: accept/exclude decisions for each reference record.
- `data/archive/initial_candidates/candidate_taxa.json`: alternative RefSeq download records.

## Method
`build_gaga_inventory.py` verified the snapshot checksums, joined the GAGA genome-quality table (163 datasets) to the dated reference tree, the orthology species list and NCBI BioProject metadata, and applied the taxon selection. It wrote the full inventory, the proposed sample, subfamily counts and a download manifest.

`prepare_reference_sequences.py` verified the reference snapshots, checked accession, length, amino-acid alphabet and existing domain annotations for 11 NCBI/UniProt records, and wrote one default query per family, optional supporting queries, audit FASTAs, a reference catalogue and QC tables.

Both scripts use only the Python standard library and ran in `ant-py`. `check_inventory_urls.py` sent HEAD requests (no downloads) to every listed endpoint and recorded availability in `data/inventory/url_checks.tsv`; last run 16 November 2026, 85/85 available.

## Decisions
- The inventory table still holds Rafael's 38-ant GAGA sample. The agreed 56-ant sample is listed in `PDR.md`, and Step 1 (#13) moves the selection to it.
- Four default queries, one per family: Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169 and Ves v 3 B1A4F7. Supporting references are kept separate.
- The partial *Dinoponera* PLA1 model and the conflicting *Dinoponera* hyaluronidase model are excluded from all query sets and kept for audit.
- Detailed findings are in [docs/gaga_inventory.md](../../docs/gaga_inventory.md) and [data/references/README.md](../../data/references/README.md).

## Outputs
- `data/inventory/`: `gaga_species_inventory.tsv`, `proposed_taxa.tsv`, `pilot_taxa.tsv`, `subfamily_summary.tsv`, `download_manifest.tsv`; plus `url_checks.tsv` from the URL check.
- `data/references/`: `queries/`, `supporting/`, `audit/`, `reference_catalog.tsv`, `existing_domain_annotations.tsv`, `sequence_qc.tsv`.

These tables are committed. A rebuild must be byte-identical (`tests/test_s00_reproducible.py`).

## Run
`make s00` (rerun with `FORCE=1 make s00`). URL check, which needs the network: `bash -c 'source scripts/lib/common.sh && in_env ant-py python scripts/s00_preparation/check_inventory_urls.py'` (in a subshell, so `common.sh`'s strict mode does not affect your terminal).
