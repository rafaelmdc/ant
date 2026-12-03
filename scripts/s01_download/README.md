# s01_download: Sample (report step 1)

## Purpose
Downloads the genome, proteins, CDS and gene annotation of every dataset in the sample, unchanged and verified, and checks that each annotation matches its genome. Implements the proposal's download ([#13](https://github.com/rafaelmdc/ant/issues/13)).

## Inputs
- `data/inventory/download_manifest.tsv` (from `s00_preparation`): 73 genome datasets with their URLs, ERDA bundle sizes and the RefSeq annotation release recorded on 17 November 2026, the BUSCO gene set used by `s02` (`hymenoptera_odb10`, release 2024-01-08, with its published MD5), and the Pfam library used by `s03` (release 39.0: profile models and clan table, with their published MD5s).
- `data/sources/sample/`: the snapshots the manifest was built from.

## Method
`download.py` processed each dataset in the manifest, `s01_download.parallel` at a time. Each file was fetched into `data/interim/s01_download/partial/`, with `s01_download.retries` attempts and `s01_download.timeout_s` seconds per request. GAGA bundles from the ERDA archive (Vizueta et al. 2025) were checked against the size in the ERDA listing, read to the end (gzip CRC), checked for unsafe member paths, unpacked next to the unchanged bundle, and each compressed member was read to the end. RefSeq files were taken from the NCBI FTP server. Each was checked against NCBI's `md5checksums.txt`, and the GFF's `#!annotation-source` line had to name the annotation release recorded in the manifest. The BUSCO gene set's tarball was checked against the MD5 in BUSCO's file index, then checked and unpacked like a GAGA bundle. The two Pfam files (profile models and clan table) were checked against the MD5s in the release's checksum list and read to the end (gzip CRC), and kept gzipped as published; the folder must hold exactly those two files. A dataset that passed was moved into `data/raw/<source>/<id>/` by a rename and made read-only. A dataset already present was checked against `data/checksums/raw.sha256` and never overwritten; one present but not yet listed there was re-verified from the source information, with every unpacked GAGA file compared byte for byte with its bundle member. A dataset that failed kept its previous entries in `raw.sha256`, so altered data stays failed on later runs. Afterwards the script wrote `raw.sha256` (SHA-256 of every raw file) and a per-dataset report. Since 18 November 2026 (#40) each file is read once: files are hashed (MD5 and SHA-256) while they download, and a bundle is checked, unpacked and hashed in a single streaming pass that also reads every compressed member to the end.

`consistency.py` then checked every downloaded dataset: each GFF sequence ID had to be in the genome FASTA, and each protein had to have a CDS (GAGA: the same FASTA ID; RefSeq: `protein_id` in the CDS header). For the 13 ants with both a GAGA and a RefSeq dataset, it compared the two genomes sequence by sequence, using the MD5 of the upper-cased sequence so soft-masking was ignored, and reported the share of the GAGA genome length in identical sequences. A dataset failing a check stopped the step unless it was listed in `s01_download.accepted_id_mismatches`. Each genome is read once, in 4 MB blocks; the same pass gives its IDs and, for a compared genome, the sequence digests. Both scripts used the Python 3.13 standard library in `ant-py`, with `global.threads` worker processes for the checks.

## Decisions
- Files fetched from the manifest URLs, not with NCBI's `datasets` tool — keeps NCBI's original filenames and lets each file be checked against NCBI's own MD5s; one download route for both sources.
- GAGA bundles verified by size, a full archive read and the gzip CRC of each member — ERDA publishes no checksums.
- Bundles kept unchanged and unpacked next to themselves — the original stays available for re-checking; about 19 GB on disk in total (16.3 GB for the 73 genome datasets, the rest for the BUSCO gene set and Pfam).
- A RefSeq annotation other than the one in the manifest stops that dataset (`annotation_changed`) — NCBI can re-annotate under the same accession, and a change must be a recorded decision.
- Sequence files parsed in Python rather than with `seqkit` — the checks and their tests run in one environment; slower.
- The BUSCO gene set downloaded here, not by BUSCO itself in `s02` — all outside data enters through `s01`, pinned in `raw.sha256`; BUSCO then runs offline.
- Pfam downloaded here, not by `s03`, for the same reason. It is kept gzipped: `s03` presses it into its own cache, so `data/raw/` holds the files exactly as published.
- Each file read once, and genomes scanned in large blocks rather than line by line (#40) — the checks are unchanged; a new GAGA download is about 2× faster to verify and the consistency checks about 1.4–2.5×. Sequence digests drop all whitespace in sequence lines, which only differs from line-end stripping for malformed FASTA.
- No dataset IDs are in `accepted_id_mismatches` yet.

## Outputs
- `data/raw/gaga/<dataset_id>/`: ERDA bundle and its unpacked contents (read-only; not in Git).
- `data/raw/refseq/<accession>/`: NCBI files and `md5checksums.txt` (read-only; not in Git).
- `data/raw/busco/hymenoptera_odb10.2024-01-08/`: BUSCO gene-set tarball and its unpacked contents (read-only; not in Git).
- `data/raw/pfam/Pfam-A.39.0/`: `Pfam-A.hmm.gz` and `Pfam-A.clans.tsv.gz` (read-only; not in Git).
- `data/checksums/raw.sha256`: SHA-256 of every raw file (committed).
- `results/s01_download/download_report.tsv`: status, files, bytes and annotation line per dataset.
- `results/s01_download/consistency.tsv`: ID check counts and examples per dataset.
- `results/s01_download/genome_comparison.tsv`: GAGA vs RefSeq genome identity for the 13 ants.

## Run
`make s01`. It needs the network and about 19 GB of disk; it can be interrupted (Ctrl-C lets the downloads in progress finish first), and a rerun fetches only what is missing. A failed dataset is listed at the end of the run; rerun `make s01` once the cause is fixed.

- **`annotation_changed`:** rerun `make fetch-ncbi-datasets` and `FORCE=1 make s00` (see the s00 README), review the new annotation in the manifest diff, record the decision in PDR.md and CHANGELOG.md, then `make s01`.
- **A corrupted or wrong raw dataset (`failed:altered`):** `chmod -R u+w data/raw/<source>/<id>`, remove the directory, record why in docs/changelog.md, then `make s01`.
