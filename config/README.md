# Project configuration

Paths in these tables are relative to the repository root.

| File | Purpose | Current use |
| --- | --- | --- |
| [taxa_selection.tsv](taxa_selection.tsv) | The 38 proposed ant datasets, pilot membership and reasons for inclusion. | Read by `scripts/s00_preparation/build_gaga_inventory.py` to generate the review tables. |
| [params.toml](params.toml) | Every analysis parameter and seed, one table per step. | Read by `param` / `antpipe.params`; cited in step READMEs. |
| [families.tsv](families.tsv) | The four target families, their scope (core: Ag5, PLA1; extension: hyaluronidase, DPP-IV) and their default/optional reference FASTAs. | Read by step scripts that search the gene families (from s03_homologs). |

Edit the taxon-selection table and rebuild the inventory to change the proposed sample. Reference acceptance decisions belong in [data/references/reference_decisions.tsv](../data/references/reference_decisions.tsv); rebuild the references after changing those decisions.

All analysis parameters and seeds are in [params.toml](params.toml); scripts read them and never hard-code values (see the [design system](../docs/design_system.md#5-parameters-and-seeds)). The family mapping does not trigger searches.
