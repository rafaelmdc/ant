# Reviewed analysis results

Small, reviewed outputs that the report uses: candidate summaries, curated alignments, trees, figures and tables, each with a short interpretation. No results exist yet.

Put each artifact in `docs/reports/<step>/` and name the run that produced it by step and `run_id` (for example `s05_gene_trees/20261201T101500Z`). Its provenance record in `logs/<step>/<run_id>/provenance.json` gives the commit, parameters, environments and input checksums. Bulk outputs stay in the ignored `results/` directory, and downloaded or intermediate data never belongs here. See the [design system](../design_system.md#6-provenance).

Planning documents and data findings are in [gaga_inventory.md](../gaga_inventory.md) and the [project decision record](../../PDR.md).
