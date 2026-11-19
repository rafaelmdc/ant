# Project configuration

Paths in these tables are relative to the repository root.

| File | Purpose | Current use |
| --- | --- | --- |
| [taxa_selection.tsv](taxa_selection.tsv) | The agreed sample: 56 ants and 4 outgroups. Columns: `dataset_id` (GAGA ID, or the RefSeq accession for RefSeq-annotated species), `species`, `subfamily`, `role` (`ant` or `outgroup`), `annotation_source` (`GAGA` or `RefSeq`), `refseq_accession` (pinned; on a GAGA row it marks a RefSeq comparison download) and `reason`. | Read by the `s00_preparation` builders, which check it against the agreed sample (56 ants in 12 subfamilies, 4 outgroups). |
| [params.toml](params.toml) | Every analysis parameter and seed, one table per step. | Read by `param` / `antpipe.params`; cited in step READMEs. |
| [families.tsv](families.tsv) | The four target families, their scope (core: Ag5, PLA1; extension: hyaluronidase, DPP-IV), the Step 3 in- and out-anchors (accessions; empty for the extension) and their default/optional reference FASTAs. | Read by s00_preparation (validates the anchors and writes `data/references/anchors/`) and by the steps that search the gene families (from s03_homologs). |

Change the sample only by a decision recorded in [PDR.md](../PDR.md), then edit the taxon-selection table and rebuild with `FORCE=1 make s00`. A new RefSeq accession also needs the snapshot fetch described in the [s00 README](../scripts/s00_preparation/README.md#run). Reference acceptance decisions belong in [data/references/reference_decisions.tsv](../data/references/reference_decisions.tsv); rebuild the references after changing those decisions.

All analysis parameters and seeds are in [params.toml](params.toml); scripts read them and never hard-code values (see the [design system](../docs/design_system.md#5-parameters-and-seeds)). The family mapping does not trigger searches.
