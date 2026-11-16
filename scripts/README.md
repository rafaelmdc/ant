# Preparation helpers

Run these commands from the repository root. The helpers also locate their inputs relative to their own file paths, so they can be invoked by absolute path from another directory.

| Command | Purpose | Network access |
| --- | --- | --- |
| `python scripts/inventory/build_gaga_inventory.py` | Validate source snapshots and rebuild inventory, proposed-sample and download tables. | None |
| `python scripts/inventory/check_inventory_urls.py` | Refresh endpoint availability and timestamps in `data/inventory/url_checks.tsv`. | HEAD requests; no sequence payload downloads |
| `bash scripts/setup/fetch_notung.sh` | Download Notung 2.9.1.5 into `tools/notung/` (ignored by Git) and verify its SHA-256 checksum. Java comes from the `ant-phylo` environment. | Downloads one zip file (about 5 MB) |
| `python scripts/references/prepare_reference_sequences.py` | Validate existing reference records and rebuild four default queries, optional references and QC tables. | None |

The Python helpers use only Python's standard library and have been checked with Python 3.14.3. The analysis tools are in the conda environments described in [docs/environments](../docs/environments/README.md). They are preparation utilities, not a biological analysis pipeline.

Develop initial analysis commands or scripts under [analysis/test_run/](../analysis/test_run/README.md), recording their inputs, versions and outcomes. Move reusable code here when its behaviour is established. The later [Nextflow workflow](../workflow/README.md) should call validated tools/helpers with explicit inputs and outputs.
