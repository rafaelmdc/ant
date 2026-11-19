# Entry points for the analysis. See docs/design_system.md.
SHELL := /bin/bash
.SHELLFLAGS := -euo pipefail -c
STEPS := s00 s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11
ENVS := ant-py ant-phylo ant-busco ant-r ant-signalp

.PHONY: help envs check check-signalp $(STEPS) sources refresh check-urls $(FETCH_TARGETS)

# Network snapshots for s00, one script per outside service (scripts/s00_preparation/fetch/).
# Each refreshes only its own files and sources.json entries; s00 itself stays offline.
PY := source scripts/lib/common.sh && in_env ant-py python
FETCH := scripts/s00_preparation/fetch
FETCH_TARGETS := fetch-erda fetch-ncbi-datasets fetch-busco fetch-pfam fetch-uniprot fetch-ncbi-eutils

help: ## List the available targets
	@grep -E '^[a-z0-9 -]+:.*## ' $(MAKEFILE_LIST) | sed -E 's/:.*## /\t/' | expand -t 12
	@echo "s00 … s11   Run one analysis step (FORCE=1 reruns a finished step)"

envs: ## Create the conda environments from their lock files and fetch Notung
	@for e in $(ENVS); do \
	  if conda env list | awk '{print $$1}' | grep -qx "$$e"; then echo "exists: $$e"; \
	  else conda create -y -n "$$e" --file "envs/$$e.linux-64.lock.txt"; fi; \
	done
	@bash envs/fetch_notung.sh

check: ## Run pre-commit hooks and the test suite in ant-py
	@source scripts/lib/common.sh && in_env ant-py pre-commit run --all-files && in_env ant-py pytest -q

check-signalp: ## Check an installed SignalP 6.0 against UniProt's signal peptides (envs/signalp_check.tsv)
	@bash envs/check_signalp.sh

$(STEPS):
	@bash scripts/lib/run_step.sh $@

fetch-erda: ## Snapshot GAGA's ERDA bundle listing (network)
	@$(PY) $(FETCH)/erda.py

fetch-ncbi-datasets: ## Snapshot NCBI Datasets reports for the RefSeq assemblies (network)
	@$(PY) $(FETCH)/ncbi_datasets.py

fetch-busco: ## Snapshot BUSCO's lineage index (network)
	@$(PY) $(FETCH)/busco.py

fetch-pfam: ## Snapshot the Pfam release's MD5 list (network)
	@$(PY) $(FETCH)/pfam.py

fetch-uniprot: ## Snapshot UniProt reference records; ACCESSIONS="..." for some only (network)
	@$(PY) $(FETCH)/uniprot.py $(ACCESSIONS)

fetch-ncbi-eutils: ## Snapshot NCBI protein records of the references (network)
	@$(PY) $(FETCH)/ncbi_eutils.py

sources: $(FETCH_TARGETS) ## Refresh every s00 snapshot (network)

check-urls: ## HEAD-check every manifest endpoint into data/inventory/url_checks.tsv (network)
	@$(PY) scripts/s00_preparation/check_inventory_urls.py

refresh: ## Chain: refresh every snapshot, rebuild s00, then check every endpoint
	@$(MAKE) --no-print-directory sources
	@FORCE=1 $(MAKE) --no-print-directory s00
	@$(MAKE) --no-print-directory check-urls
