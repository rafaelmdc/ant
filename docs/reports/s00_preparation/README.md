# Sample (report step 1): the sampled species and their data sources

Pipeline step `s00_preparation` · In the report: Table 1 · [Guide and glossary](../../README.md#glossary)

Produced by `s00_preparation/20261117T194345Z` from snapshots retrieved on 17 November 2026. Tables: [download_manifest.tsv](../../../data/inventory/download_manifest.tsv), [gaga_refseq_comparison.tsv](../../../data/inventory/gaga_refseq_comparison.tsv), [url_checks.tsv](../../../data/inventory/url_checks.tsv). No sequence data was downloaded for this record.

## Summary

- **Sample.** 56 ants in 12 subfamilies and 4 outgroups, as 73 datasets: 50 GAGA bundles, 6 RefSeq ants, 4 RefSeq outgroups, and 13 RefSeq annotations of GAGA ants kept for comparison only.
- **Sources.** All 177 download endpoints answered on 17 November 2026. The GAGA bundles total 6.86 GB and the RefSeq files 2.52 GB.
- **RefSeq-annotated ants.** Each of the six is pinned to the assembly NCBI listed as its RefSeq reference on 17 November 2026.
- **GAGA against RefSeq assemblies (13 ants).** By scaffold N50, eight share one assembly, two were unresolved and three have a different, more contiguous RefSeq assembly. The download later showed that the two unresolved ones share the assembly too.

## Methods

The agreed sample (56 ants, 4 outgroups; [PDR.md](../../decision-record.md#sampling)) was recorded in `config/taxa_selection.tsv`, with the annotation source of each species and a pinned RefSeq accession where RefSeq data is used. `fetch_sample_sources.py` saved three metadata snapshots to `data/sources/sample/`, each with its SHA-256 in `sources.json`:

- the listing of the GAGA archive folder `01_Genome_and_annotations/` on ERDA (Vizueta et al. 2025; [data DOI](https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc)): file name, size and modification date of each bundle;
- NCBI Datasets v2 assembly reports for the 23 pinned RefSeq accessions;
- NCBI's current RefSeq reference assembly for each of the six RefSeq-annotated ants, queried by species name (`reference_only=true`, `assembly_source=refseq`).

`build_sample_manifest.py` verified the snapshot checksums and the sample (56 ants in 12 subfamilies, 4 outgroups, unique IDs) and assigned each dataset its source: one ERDA bundle per GAGA ant, matched by dataset ID, and protein, CDS, GFF3 and genome URLs in the NCBI FTP layout for each RefSeq assembly. For RefSeq datasets it checked that the NCBI organism name matched the selected species and that each pinned ant accession was NCBI's reference assembly on the retrieval date. `check_inventory_urls.py` then sent an HTTP HEAD request to every endpoint, without downloading.

For the 13 ants with both a GAGA dataset and a RefSeq annotation, GAGA's final filtered assembly (genome size and scaffold N50 from the authors' quality table) was compared with the RefSeq assembly (NCBI assembly statistics). An identical scaffold N50 was taken as evidence of the same underlying assembly; size differences under 1% with an identical N50 are consistent with GAGA's filtering of scaffolds. All scripts ran in `ant-py` (Python 3.13, standard library only).

## Results

**Datasets.** The manifest lists 73 datasets: 50 GAGA bundles, 6 RefSeq ants, 4 RefSeq outgroups, and 13 RefSeq annotations for ants that use GAGA annotations, kept for comparison only. All 177 endpoints answered HTTP 200 on 17 November 2026. The GAGA bundles are 90–223 MB each, 6.86 GB in total; the RefSeq files total 2.52 GB. *Since then the BUSCO gene set and the Pfam library were added ([s01 report](../s01_download/README.md#additions-the-busco-gene-set-and-pfam)): the tables now list 75 datasets and 180 endpoints, all of which answered on 19 November 2026.*

**RefSeq-annotated ants.** The proposal names these six species without accessions. Each pinned accession is the assembly NCBI listed as the species' RefSeq reference on 17 November 2026.

| Species | Accession | Assembly level | Annotation | Annotation date |
| --- | --- | --- | --- | --- |
| *Temnothorax curvispinosus* | GCF_003070985.1 | Scaffold | Annotation Release 100 | 2018-05-02 |
| *Camponotus vicinus* | GCF_025532165.1 | Scaffold | RS_2026_05 | 2026-05-08 |
| *Cataglyphis hispanica* | GCF_021464435.1 | Chromosome | Annotation Release 100 | 2022-09-08 |
| *Polyergus mexicanus* | GCF_030449975.1 | Scaffold | RS_2024_12 | 2024-12-11 |
| *Prenolepis imparis* | GCF_030444845.1 | Scaffold | RS_2026_05 | 2026-05-01 |
| *Pseudomyrmex gracilis* | GCF_002006095.1 | Scaffold | Annotation Release 100 | 2017-03-02 |

Three of these accessions (*C. hispanica*, *P. imparis*, *P. gracilis*) match those in the 5 November candidate survey (`data/archive/initial_candidates/`). The outgroup accessions are the proposal's: *Vespula vulgaris* GCF_905475345.1, *Polistes canadensis* GCF_001313835.1, *Apis mellifera* GCF_003254395.2 and *Nasonia vitripennis* GCF_009193385.2.

**GAGA vs RefSeq assemblies (13 ants).**

| Species | RefSeq assembly (released) | Size difference | Scaffold N50, GAGA → RefSeq | Assessment |
| --- | --- | ---: | --- | --- |
| *Acromyrmex echinatior* | ASM2471352v2 (2025) | 0.0% | 15.1 Mb → 15.1 Mb | same N50 |
| *Monomorium pharaonis* | ASM1337386v2 (2020) | 0.0% | 29.7 Mb → 29.7 Mb | same N50 |
| *Nylanderia fulva* | ASM4854215v1 (2025) | −0.4% | 2.58 Mb → 2.58 Mb | same N50 |
| *Ooceraea biroi* | Obir_v5.4 (2018) | 0.0% | 16.9 Mb → 16.9 Mb | same N50 |
| *Camponotus floridanus* | Cflo_v7.5 (2018) | 0.0% | 1.59 Mb → 1.59 Mb | same N50 |
| *Dinoponera quadriceps* | ASM131382v1 (2015) | +0.5% | 1.36 Mb → 1.36 Mb | same N50 |
| *Harpegnathos saltator* | Hsal_v8.6 (2018) | −0.1% | 1.08 Mb → 1.08 Mb | same N50 |
| *Odontomachus brunneus* | Obru_v1 (2020) | 0.0% | 1.76 Mb → 1.76 Mb | same N50 |
| *Formica exsecta* | ASM365146v1 (2018) | +1.1% | 1.01 Mb → 1.00 Mb | different N50 |
| *Wasmannia auropunctata* | wasmannia.A_1.0 (2015) | +5.9% | 1.42 Mb → 1.18 Mb | different N50 |
| *Solenopsis invicta* | UNIL_Sinv_3.0 (2021) | −8.7% | 13.1 Mb → 26.2 Mb | different N50 |
| *Linepithema humile* | Lhum_UNIL_v1.0 (2024) | +11.4% | 1.40 Mb → 31.4 Mb | different N50 |
| *Pogonomyrmex barbatus* | ASM5579846v1 (2026) | +1.5% | 0.82 Mb → 10.6 Mb | different N50 |

## Interpretation

- **Same assembly, different gene models (8 ants).** The identical N50 shows GAGA re-annotated the same assembly that RefSeq annotates. Their gene sets still differ: GAGA predicted genes with its own pipeline (GeMoMa, StringTie and AUGUSTUS), RefSeq with NCBI's. For these ants, a GAGA vs RefSeq difference in Ag5 or PLA1 copy number measures the annotation method alone.
- **Similar assembly, unresolved (2 ants).** For *F. exsecta* and *W. auropunctata* the RefSeq assembly predates GAGA, but the statistics differ, so GAGA may have filtered or re-scaffolded it. This can only be settled by comparing sequences after download (the download). *Settled on 17 November 2026: every GAGA sequence of both is identical to a RefSeq sequence ([s01 report](../s01_download/README.md)).*
- **Different, more contiguous RefSeq assembly (3 ants).** *S. invicta*, *L. humile* and *P. barbatus* have RefSeq assemblies with 2–22× longer scaffold N50. Copy-number differences in these ants combine the assembly and the annotation.
- **Accessions pin the assembly, not the annotation.** NCBI re-annotates assemblies under the same accession (for example *C. vicinus* and *P. imparis* in May 2026), and its species reference can change (*P. barbatus* received a new assembly in March 2026). The manifest therefore records the annotation name and date, and the downloaded files' checksums are the lasting record (design system §7).
- **Names.** ERDA lists NCBI-0017 as *Paratrachymyrmex cornetzi*; the GAGA quality table and this record use *Trachymyrmex cornetzi*. GAGA lists *Mycetomoellerius zeteki* as *Trachymyrmex zeteki*.

## Files

The tables of this step are generated into `data/inventory/` by `s00` and committed there:

- [download_manifest.tsv](../../../data/inventory/download_manifest.tsv): every dataset with its source, URLs and annotation.
- [gaga_refseq_comparison.tsv](../../../data/inventory/gaga_refseq_comparison.tsv): GAGA against RefSeq assembly statistics for the 13 ants.
- [url_checks.tsv](../../../data/inventory/url_checks.tsv): the HTTP check of every endpoint.
