#!/usr/bin/env bash
# Check an installed SignalP 6.0 against UniProt: predict the Step 3 anchor proteins and compare
# each call with the signal peptide UniProt records for it. Run with: make check-signalp
# Writes envs/signalp_check.tsv (committed); prints it.
# shellcheck source=../scripts/lib/common.sh
source "$(dirname "${BASH_SOURCE[0]}")/../scripts/lib/common.sh"
cd "$ANT_ROOT"

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
cat data/references/anchors/*.faa >"$work/anchors.faa"
in_env ant-signalp signalp6 --fastafile "$work/anchors.faa" --organism eukarya \
  --output_dir "$work/out" --format none --mode fast >/dev/null 2>&1
version="$(in_env ant-signalp python -c \
  'import importlib.metadata as m; print(m.version("signalp6"))')"

ant_py - "$work/out/prediction_results.txt" "$version" <<'EOF' | tee envs/signalp_check.tsv
import json, sys
from pathlib import Path

results, version = Path(sys.argv[1]), sys.argv[2]
print("accession\tsignalp_version\tprediction\tsignalp_cleavage_after\tuniprot_signal\tagrees")
for line in results.read_text().splitlines():
    if line.startswith("#"):
        continue
    fields = line.split("\t")
    accession, prediction = fields[0].split()[0], fields[1]
    cut = fields[4].split(":")[1].split(".")[0].strip().split("-")[0] if fields[4] else ""
    entry = json.loads(Path(f"data/sources/references/{accession}.json").read_text())
    signal = [f for f in entry.get("features", []) if f["type"] == "Signal"]
    uniprot = f"1-{signal[0]['location']['end']['value']}" if signal else "none"
    agrees = "yes" if (prediction == "SP") == bool(signal) else "no"
    print(f"{accession}\t{version}\t{prediction}\t{cut}\t{uniprot}\t{agrees}")
EOF
