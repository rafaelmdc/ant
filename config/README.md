# Project configuration

Paths in these tables are relative to the repository root.

| File | Purpose | Current use |
| --- | --- | --- |
| [taxa_selection.tsv](taxa_selection.tsv) | The 38 proposed ant datasets, pilot membership and reasons for inclusion. | Read by `scripts/s00_preparation/build_gaga_inventory.py` to generate the review tables. |
| [families.tsv](families.tsv) | The four target families, their scope (core: Ag5, PLA1; extension: hyaluronidase, DPP-IV) and their default/optional reference FASTAs. | A mapping for the ad hoc pilot; no analysis launcher consumes it yet. |

Edit the taxon-selection table and rebuild the inventory to change the proposed sample. Reference acceptance decisions belong in [data/references/reference_decisions.tsv](../data/references/reference_decisions.tsv); rebuild the references after changing those decisions.

Search thresholds and other analysis parameters have not been chosen. Record tested values in the [test-run notes](../analysis/test_run/RUN_TEMPLATE.md) before promoting them into shared configuration or the later Nextflow workflow. The family mapping does not trigger searches.
