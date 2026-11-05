# GAGA inventory and proposed sample

These files describe different scopes. TSV row counts below exclude the header.

| File | Rows | Meaning |
| --- | ---: | --- |
| [gaga_species_inventory.tsv](gaga_species_inventory.tsv) | 163 | Full inventory of the datasets in the authors' genome-quality spreadsheet, matched to all 163 reference-tree tips. |
| [proposed_taxa.tsv](proposed_taxa.tsv) | 38 | Proposed ant sample for group review, covering all 12 available subfamilies. |
| [pilot_taxa.tsv](pilot_taxa.tsv) | 6 | Six proposed pilot ants from six different subfamilies. Drosophila is separate. |
| [subfamily_summary.tsv](subfamily_summary.tsv) | 12 | Available and proposed dataset counts by subfamily. |
| [download_manifest.tsv](download_manifest.tsv) | 50 | Resource choices, including the 38 study datasets, 11 RefSeq alternatives and one Drosophila outgroup. These are not 50 distinct species. |

The source snapshots are in [../sources/gaga](../sources/gaga), with URLs, versions and SHA-256 hashes in [sources.json](../sources/gaga/sources.json). The authors' GitHub commit is pinned to `2b6280c41a6600b69bbbbb87991b963811f9510e`.

Rebuild the tables offline from the repository root:

```sh
python scripts/build_gaga_inventory.py
```

The script verifies source checksums, reference-tree/metadata agreement, sample size and pilot/subfamily coverage. The editable sampling decisions are in [../proposed_taxa_selection.tsv](../proposed_taxa_selection.tsv).

Important limitations:

- The full table is an inventory of study datasets, not downloaded genomes or completed gene searches. Dataset IDs are retained because some names are provisional and two datasets represent different karyotypes of the same named species, Myrmecia croslandi.
- The study's protein/CDS/GFF deposition is reported at the ERDA archive, but its landing/share pages timed out during this check. Direct sequence file paths remain unverified and are deliberately blank in the manifest.
- RefSeq alternatives have verified NCBI listings but can use different assemblies or gene models. The study's quality measurements do not describe those alternatives.
- Species-specific sting/venom character scoring remains pending. Selection reasons are not a scored trait matrix.
- Drosophila melanogaster `GCF_000001215.4`, with the NCBI-hosted FlyBase Release 6.54 annotation, is proposed for the pilot. Its gene-family homologues and rooting suitability have not been checked.

Checked: 5 November 2026. No genome/protein payloads were downloaded for this inventory.
