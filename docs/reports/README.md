# Reviewed analysis results

Small, reviewed outputs that the report uses: candidate summaries, curated alignments, trees, figures and tables, each with a short interpretation.

| Step | Report | Run used |
| --- | --- | --- |
| 0: preparation | [sample datasets](s00_preparation/sample_datasets.md) | |
| 1: download | [download and consistency](s01_download/download_and_consistency.md) | `s01_download/20261117T212152Z` |
| 2: BUSCO | [BUSCO completeness](s02_busco_qc/busco_completeness.md) | `s02_busco_qc/20261118T201132Z` |
| 3: homologs | [Ag5 and PLA1 gene sets](s03_homologs/homologs.md), with Fig. S1; method checks: [exploratory trees](s03_homologs/exploratory_tree_runtime.md), [domain coverage](s03_homologs/domain_coverage.md), [family boundary](s03_homologs/family_boundary.md) | `s03_homologs/20261120T150035Z` |

Put each artifact in `docs/reports/<step>/` and name the run that produced it by step and `run_id` (for example `s05_gene_trees/20261201T101500Z`). Its provenance record in `logs/<step>/<run_id>/provenance.json` gives the commit, parameters, environments and input checksums. Bulk outputs stay in the ignored `results/` directory, and downloaded or intermediate data never belongs here. See the [design system](../design_system.md#6-provenance).

Planning documents and data findings are in [gaga_inventory.md](../gaga_inventory.md) and the [project decision record](../../PDR.md).
