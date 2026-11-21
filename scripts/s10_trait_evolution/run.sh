#!/usr/bin/env bash
# s10_trait_evolution: sting and venom tip states for the ancestral-state reconstruction (Step 10). Run with: make s10
# Copy this folder to scripts/sNN_<name>/ to start a new step (docs/design_system.md).
# run_step.sh provides STEP, RUN_DIR, OUT_DIR and INTERIM_DIR, and runs this script with ant-py.
# shellcheck source=../lib/common.sh
source "$ANT_ROOT/scripts/lib/common.sh"

# 1. Declare inputs, and verify raw-data checksums before using them.
# step_input data/raw/<source>/<dataset>
# ant_py -m antpipe.checksums verify data/checksums/raw.sha256

# 2. Read parameters from config/params.toml; never hard-code them.
# threads="$(param global.threads)"

# 3. Run tools through their environment; Python logic lives next to this script.
# in_env ant-phylo blastp -query ... -out "$INTERIM_DIR/hits.tsv" -num_threads "$threads"
# ant_py "$ANT_ROOT/scripts/sNN_<name>/summarise.py" "$INTERIM_DIR/hits.tsv" "$OUT_DIR/summary.tsv"

# 4. Declare outputs.
# step_output "$OUT_DIR"
