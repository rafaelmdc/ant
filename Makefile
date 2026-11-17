# Entry points for the analysis. See docs/design_system.md.
SHELL := /bin/bash
.SHELLFLAGS := -euo pipefail -c
STEPS := s00 s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s11
ENVS := ant-py ant-phylo ant-busco ant-r ant-signalp

.PHONY: help envs check $(STEPS)

help: ## List the available targets
	@grep -E '^[a-z0-9 ]+:.*## ' $(MAKEFILE_LIST) | sed -E 's/:.*## /\t/' | expand -t 12
	@echo "s00 … s11   Run one analysis step (FORCE=1 reruns a finished step)"

envs: ## Create the conda environments from their lock files and fetch Notung
	@for e in $(ENVS); do \
	  if conda env list | awk '{print $$1}' | grep -qx "$$e"; then echo "exists: $$e"; \
	  else conda create -y -n "$$e" --file "envs/$$e.linux-64.lock.txt"; fi; \
	done
	@bash envs/fetch_notung.sh

check: ## Run pre-commit hooks and the test suite in ant-py
	@source scripts/lib/common.sh && in_env ant-py pre-commit run --all-files && in_env ant-py pytest -q

$(STEPS):
	@bash scripts/lib/run_step.sh $@
