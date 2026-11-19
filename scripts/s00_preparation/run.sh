#!/usr/bin/env bash
# s00_preparation: rebuild the inventory and reference tables from committed snapshots.
# Run with: make s00. Offline; the snapshot fetch and URL check are manual commands (README.md).
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"

step_input data/sources config/taxa_selection.tsv config/families.tsv data/references/reference_decisions.tsv

in_env ant-py python scripts/s00_preparation/build_gaga_inventory.py
in_env ant-py python scripts/s00_preparation/build_sample_manifest.py
in_env ant-py python scripts/s00_preparation/prepare_reference_sequences.py

step_output data/inventory data/references
