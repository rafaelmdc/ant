# Sample (report step 1): download, integrity and consistency of the 73 datasets

Pipeline step `s01_download` · In the report: Table 1 · [Guide and glossary](../../README.md#glossary)

Produced by three runs: `s01_download/20261117T203331Z` downloaded 71 datasets and stopped two on an annotation-header style (below); `20261117T210924Z` downloaded those two and ran the checks; `20261117T212152Z`, after the code review's fixes, re-verified all 73 against `raw.sha256` and reran the checks with the same results. [consistency.tsv](tables/consistency.tsv) and [genome_comparison.tsv](tables/genome_comparison.tsv) are from `20261117T212152Z`; [download_report.tsv](tables/download_report.tsv) (status and annotation line per dataset) is from `20261119T134533Z`, which added Pfam (see Additions); checksums: [raw.sha256](../../../data/checksums/raw.sha256). Method and decisions: [s01 README](../../../scripts/s01_download/README.md).

## Summary

- **Downloads.** All 73 datasets (50 GAGA, 23 RefSeq; 588 files, 16.3 GB) were downloaded on 17 November 2026 and verified against the published sizes, CRCs or MD5 checksums. Every file is pinned by SHA-256.
- **Consistency.** All 73 pass: every GFF sequence ID is in its genome and every protein has a CDS.
- **Shared assemblies.** In 10 of the 13 ants with both annotations, 93.6–100% of the GAGA genome is in sequences identical to RefSeq ones. *Solenopsis invicta*, *Linepithema humile* and *Pogonomyrmex barbatus* have a different RefSeq assembly.
- **Reference data.** The BUSCO gene set `hymenoptera_odb10` (2024-01-08) and Pfam 39.0 were downloaded and pinned the same way.

## Methods

The 73 datasets of the [download manifest](../../../data/inventory/download_manifest.tsv) were downloaded on 17 November 2026: 50 GAGA bundles from the ERDA archive and 23 RefSeq assemblies from the NCBI FTP server. GAGA bundles were verified by the size in the ERDA listing, a full archive read, safe member paths and the gzip CRC of each member, then unpacked next to the unchanged bundle. RefSeq files were verified against NCBI's `md5checksums.txt`, and the GFF `#!annotation-source` line had to name the annotation release recorded in the manifest. Verified datasets were moved into `data/raw/` and made read-only, and every file's SHA-256 was recorded.

For every dataset, each GFF sequence ID was required to be in the genome FASTA, and each protein to have a CDS. For the 13 ants with both a GAGA and a RefSeq dataset, the two genomes were compared sequence by sequence (MD5 of the upper-cased sequence, so soft-masking was ignored). All code ran in `ant-py` (Python 3.13, standard library only).

## Results

### Downloads

All 73 datasets passed verification: 588 files, 16.3 GB on disk (GAGA 13.7 GB including the unpacked bundles, RefSeq 2.5 GB). The first run took 34 minutes. Two RefSeq datasets, *Cataglyphis hispanica* and *Vespula vulgaris*, were first stopped as `annotation_changed`. Their GFF names the release "NCBI RefSeq *species* Annotation Release 100", where NCBI's assembly report says "NCBI *species* Annotation Release 100": the same release, written differently. The check was extended to this style, keeping the release number exact, and the second run downloaded them. No dataset had a different annotation from the one recorded on 17 November.

### Consistency

All 73 datasets passed: every GFF sequence ID is in its genome, and every protein has a CDS. GAGA datasets have 16,799–53,952 protein models (isoforms included) on 133–49,885 genome sequences; RefSeq datasets have 19,297–34,173 proteins on 15–77,788 sequences. No mismatch needed to be accepted.

### GAGA vs RefSeq genomes (13 ants)

| Species | GAGA sequences | RefSeq sequences | GAGA bp in identical sequences |
| --- | ---: | ---: | ---: |
| *Dinoponera quadriceps* | 11,136 | 14,123 | 100.0% |
| *Odontomachus brunneus* | 953 | 960 | 100.0% |
| *Ooceraea biroi* | 136 | 140 | 100.0% |
| *Camponotus floridanus* | 657 | 657 | 100.0% |
| *Formica exsecta* | 6,013 | 14,521 | 100.0% |
| *Wasmannia auropunctata* | 31,297 | 77,788 | 100.0% |
| *Acromyrmex echinatior* | 148 | 148 | 100.0% |
| *Harpegnathos saltator* | 856 | 850 | 99.9% |
| *Nylanderia fulva* | 1,947 | 1,943 | 98.7% |
| *Monomorium pharaonis* | 726 | 725 | 93.6% |
| *Solenopsis invicta* | 1,690 | 219 | 0.0% |
| *Linepithema humile* | 2,973 | 15 | 0.0% |
| *Pogonomyrmex barbatus* | 4,615 | 106 | 0.0% |

### Additions: the BUSCO gene set and Pfam

Two reference datasets were added to the manifest after the genome downloads. Each was downloaded by `s01` and pinned in `raw.sha256`, so later steps run offline on a fixed copy.

- **BUSCO gene set** (`s01_download/20261117T234856Z`, for the BUSCO check). `hymenoptera_odb10`, release 2024-01-08. The tarball matched the MD5 in BUSCO's file index, passed the archive checks used for GAGA bundles, and was unpacked beside it: 11,993 files with the tarball, 2.24 GB.
- **Pfam 39.0** (`s01_download/20261119T134533Z`, for the homologue search).
  - Files: `Pfam-A.hmm.gz` (the profile models, 658,389,433 bytes) and `Pfam-A.clans.tsv.gz` (each family's clan, 809,944 bytes).
  - Checks: both matched the MD5s in the release's `md5_checksums` and were read to the end (gzip CRC). They are kept gzipped, as published.
  - The same run re-verified the other 74 datasets against `raw.sha256` and reran the consistency checks: all 73 genome datasets pass, and the consistency and genome-comparison tables are byte-identical to the ones above.
  - Its record names commit `6ab1a49`, which a later rebase of the branch replaced with `1ab00f9`: the scripts are identical, only PDR.md and CHANGELOG.md differ. `s01_download/20261119T140446Z` re-verified all 75 datasets at commit `5694f58`, on the branch, with the same results.

[download_report.tsv](tables/download_report.tsv) is now from `20261119T134533Z` and lists all 75 datasets.

## Interpretation

- **Ten ants share the RefSeq assembly.** In these, 93.6–100% of the GAGA genome is in sequences identical to RefSeq sequences. This settles *F. exsecta* and *W. auropunctata*, which the s00 N50 comparison left open: every GAGA sequence is in RefSeq, and RefSeq has more, shorter sequences, consistent with GAGA removing short scaffolds. In *M. pharaonis* two sequences (6.4% of the genome) differ and in *N. fulva* nine (1.3%); a few edited sequences, not different assemblies.
- **Three ants have a different RefSeq assembly.** *S. invicta*, *L. humile* and *P. barbatus* share no identical sequence, confirming the s00 result. RefSeq's assemblies are far more contiguous (15–219 sequences against 1,690–4,615).
- **For the homologue search onwards.** In the eight ants where at least 99.9% of the GAGA genome is identical to RefSeq, a GAGA vs RefSeq difference in Ag5 or PLA1 copy number reflects the annotation method. In *M. pharaonis* and *N. fulva* it does too, unless the gene lies in one of the differing sequences (6.4% and 1.3% of the genome); check gene positions against `genome_comparison` before attributing a difference. In the other three ants it combines assembly and annotation.
- **Integrity.** Every raw file is now pinned by SHA-256 in `raw.sha256`; later steps verify it before reading (design system §7).

## Files

- [tables/consistency.tsv](tables/consistency.tsv): the consistency checks per dataset.
- [tables/genome_comparison.tsv](tables/genome_comparison.tsv): GAGA against RefSeq genomes, sequence by sequence, for the 13 ants.
- [tables/download_report.tsv](tables/download_report.tsv): download status and annotation line per dataset.
- Checksums: [raw.sha256](../../../data/checksums/raw.sha256).
