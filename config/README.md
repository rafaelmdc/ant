# Project configuration

Paths in these tables are relative to the repository root.

| File | Purpose | Current use |
| --- | --- | --- |
| [taxa_selection.tsv](taxa_selection.tsv) | The agreed sample: 56 ants and 4 outgroups. Columns: `dataset_id` (GAGA ID, or the RefSeq accession for RefSeq-annotated species), `species`, `subfamily`, `role` (`ant` or `outgroup`), `annotation_source` (`GAGA` or `RefSeq`), `refseq_accession` (pinned; on a GAGA row it marks a RefSeq comparison download) and `reason`. | Read by the `s00_preparation` builders, which check it against the agreed sample (56 ants in 12 subfamilies, 4 outgroups). |
| [params.toml](params.toml) | Every analysis parameter and seed, one table per step. | Read by `param` / `antpipe.params`; cited in step READMEs. |
| [families.tsv](families.tsv) | The four target families, their scope (core: Ag5, PLA1; extension: hyaluronidase, DPP-IV), the in- and out-anchors of the homologue search (`s03`) (accessions; empty for the extension) and their default/optional reference FASTAs. | Read by s00_preparation (validates the anchors and writes `data/references/anchors/`) and by the steps that search the gene families (from s03_homologs). |
| [au_hypotheses.tsv](au_hypotheses.tsv) | The gene-tree hypotheses tested by the AU test: `family`, `hypothesis` and `clade`. A clade is `role=` or `subfamily=` (manifest columns, commas for several values), `tips=` (protein IDs) or `clade_file=` (a file in `au_clades/`). | Read by s05_gene_trees, one AU test per family. |
| [au_clades/](au_clades/) | One TSV per hypothesis whose clade is a list of copies: `protein`, then `copy` (the copy number shown in Fig. A5 of the report) and `species` for the reader. Only `protein` is read. | Read by s05_gene_trees through `clade_file=`. |
| [sting_traits.tsv](sting_traits.tsv) | The sting and venom-chemistry state of each of the 56 ants, from the literature. Columns: `dataset_id`, `species`, `subfamily` (as in the taxon table), then `sting`, `chemistry` (each with `_level`, `_sources` and `_evidence`) and `status` (`draft` or `reviewed`). A state is `unknown`, one state or `a\|b`; see the [sting and venom coding rules](../docs/decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10). | Read by s10_trait_evolution; checked by `traits.py`. |
| [trait_sources.tsv](trait_sources.tsv) | The sources cited by `sting_traits.tsv`: `key`, `doi`, `url` and `citation`. | Read by s10_trait_evolution. |

Change the sample only by a decision recorded in [PDR.md](../docs/decision-record.md), then edit the taxon-selection table and rebuild with `FORCE=1 make s00`. A new RefSeq accession also needs the snapshot fetch described in the [s00 README](../scripts/s00_preparation/README.md#run). Reference acceptance decisions belong in [data/references/reference_decisions.tsv](../data/references/reference_decisions.tsv); rebuild the references after changing those decisions.

All analysis parameters and seeds are in [params.toml](params.toml); scripts read them and never hard-code values (see the [design system](../docs/design_system.md#5-parameters-and-seeds)). The family mapping does not trigger searches.
