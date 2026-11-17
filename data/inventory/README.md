# GAGA inventory and proposed sample

> **Scope update, 16 November 2026:** the project now follows proposal v2 with 56 ants (GAGA annotations where available), hymenopteran outgroups (*Drosophila* dropped), and Ag5 and PLA1 as the core families. See the [decision record](../../PDR.md). The 38-ant sample, six-ant pilot and *Drosophila* records below are kept as the 5 November working record.

These files describe different scopes. TSV row counts below exclude the header.

| File | Rows | Meaning |
| --- | ---: | --- |
| [gaga_species_inventory.tsv](gaga_species_inventory.tsv) | 163 | Full inventory of the datasets in the authors' genome-quality spreadsheet, matched to all 163 reference-tree tips. |
| [proposed_taxa.tsv](proposed_taxa.tsv) | 38 | Proposed ant sample for group review, covering all 12 available subfamilies. |
| [pilot_taxa.tsv](pilot_taxa.tsv) | 6 | Six proposed pilot ants from six different subfamilies. Drosophila is separate. |
| [subfamily_summary.tsv](subfamily_summary.tsv) | 12 | Available and proposed dataset counts by subfamily. |
| [download_manifest.tsv](download_manifest.tsv) | 52 | Resource choices, including the 38 study datasets, 13 RefSeq alternatives and one Drosophila outgroup. These are not 52 distinct species. |
| [url_checks.tsv](url_checks.tsv) | 85 | HEAD-request results: all 85 endpoints available on 16 November 2026, including the two ERDA archive pages that timed out on 5 November. At least one genome endpoint is available for each proposed ant. |

The source snapshots are in [../sources/gaga](../sources/gaga), with URLs, versions and SHA-256 hashes in [sources.json](../sources/gaga/sources.json). The authors' GitHub commit is pinned to `2b6280c41a6600b69bbbbb87991b963811f9510e`.

Rebuild the tables offline from the repository root:

```sh
make s00   # runs scripts/s00_preparation/build_gaga_inventory.py
```

The script verifies source checksums, reference-tree/metadata agreement, sample size and pilot/subfamily coverage. The editable sampling decisions are in [../../config/taxa_selection.tsv](../../config/taxa_selection.tsv).

Recheck endpoint availability without downloading datasets with `python scripts/s00_preparation/check_inventory_urls.py` (in `ant-py`). Availability does not establish sequence identity or equivalence between alternative gene models.

Important limitations:

- The full table is an inventory of study datasets, not downloaded genomes or completed gene searches. Dataset IDs are retained because some names are provisional and two datasets represent different karyotypes of the same named species, Myrmecia croslandi.
- The study's protein/CDS/GFF files are on the ERDA archive as one bundle per dataset; all 38 proposed ants have one (checked 16 November 2026, see [docs/gaga_inventory.md](../../docs/gaga_inventory.md#original-study-annotations-on-erda)). The manifest's original-annotation fields remain blank until the bundles are downloaded and checksummed during pilot retrieval.
- RefSeq alternatives have verified NCBI listings but can use different assemblies or gene models. The study's quality measurements do not describe those alternatives.
- Species-specific sting/venom character scoring remains pending. Selection reasons are not a scored trait matrix.
- Drosophila melanogaster `GCF_000001215.4`, with the NCBI-hosted FlyBase Release 6.54 annotation, is proposed for the pilot. Its gene-family homologues and rooting suitability have not been checked.

Checked: 5 November 2026; endpoints rechecked 16 November 2026. No genome/protein payloads were downloaded for this inventory.

Inventory issue [#2](https://github.com/rafaelmdc/ant/issues/2) is complete against its metadata and proposed-sample scope. The original annotation route ([#19](https://github.com/rafaelmdc/ant/issues/19)) is confirmed; downloading and checksumming the files belongs to Step 1, [#13](https://github.com/rafaelmdc/ant/issues/13).
