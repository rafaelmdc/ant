# Entry points for the analysis. See docs/design_system.md.
SHELL := /bin/bash
.SHELLFLAGS := -euo pipefail -c
# The steps written so far: one per scripts/sNN_<name>/ folder, or a lettered scripts/sNNx_<name>/
# (s10b); s11 is still to come.
STEPS := $(sort $(foreach d,$(wildcard scripts/s[0-9][0-9]_* scripts/s[0-9][0-9][a-z]_*),$(firstword $(subst _, ,$(notdir $(d))))))
# Steps with checks.py: make checks-sNN checks the run whose results are in results/ (.done).
CHECKS := checks-s03 checks-s04 checks-s05 checks-s06 checks-s07 checks-s08 checks-s09 checks-s10b
ENVS := ant-py ant-phylo ant-generax ant-busco ant-r ant-signalp

.PHONY: help envs check check-signalp $(STEPS) $(CHECKS) checks figures fig-s1 fig-1 fig-2 fig-4 fig-s3 fig-s4 fig-3 \
  pilot-s05 domain-coverage-s03 tree-variants-s03 differences-s07 summary-s06 summary-s08 summary-s09 duplication-identity-s08 splice-stops-s09 hidden-models-s09 rerun-s09 generax-build-s08 sources refresh check-urls $(FETCH_TARGETS)

# Network snapshots for s00, one script per outside service (scripts/s00_preparation/fetch/).
# Each refreshes only its own files and sources.json entries; s00 itself stays offline.
PY := source scripts/lib/common.sh && in_env ant-py python
FETCH := scripts/s00_preparation/fetch
FETCH_TARGETS := fetch-erda fetch-ncbi-datasets fetch-busco fetch-pfam fetch-uniprot fetch-ncbi-eutils

help: ## List the available targets
	@grep -E '^[a-z0-9 -]+:.*## ' $(MAKEFILE_LIST) | sed -E 's/:.*## /\t/' | expand -t 12
	@echo "$(firstword $(STEPS)) … $(lastword $(STEPS))   Run one analysis step (FORCE=1 reruns a finished step)"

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

checks-s03 checks-s04 checks-s05 checks-s06 checks-s07 checks-s08 checks-s09 checks-s10b: ## Check a step's last run into its report's checks/run_checks.tsv
	@step="$$(basename scripts/$(@:checks-%=%)_*)" && run="$$(cat "results/$$step/.done")" && \
	  source scripts/lib/common.sh && ant_py "scripts/$$step/checks.py" --root . \
	  --run "logs/$$step/$$run" --out "docs/reports/$$step/checks/run_checks.tsv"

checks: $(CHECKS) ## Run every step's checks on its last run

fig-s1: ## Draw Fig. S1 (exploratory trees) from the last s03 run into its report folder
	@bash scripts/s03_homologs/figure.sh docs/reports/s03_homologs/figures/fig_s1

fig-2: ## Draw Fig. 2 and Fig. S2 (gene trees) from the last s05 run into its report folder
	@bash scripts/s05_gene_trees/figure.sh docs/reports/s05_gene_trees/figures/fig_2

fig-1: ## Draw Fig. 1 (species tree, sting states) from the last s07 run into its report folder
	@bash scripts/s07_species_tree/figure.sh docs/reports/s07_species_tree/figures/fig_1

fig-4: ## Draw Fig. 4 (saturation, protein vs nucleotide trees) from the last s06 run
	@bash scripts/s06_codon_signal/figure.sh docs/reports/s06_codon_signal/figures/fig_4

fig-s3: ## Draw Fig. S3 (duplications and losses before the genome check) from the last s08 run
	@bash scripts/s08_reconciliation/figure.sh docs/reports/s08_reconciliation/figures/fig_s3

fig-s4: ## Draw Fig. S4 (losses checked in the genomes) from the last s09 run
	@bash scripts/s09_loss_verification/figure.sh docs/reports/s09_loss_verification/figures/fig_s4

fig-3: ## Draw Fig. 3 (ancestral sting), Fig. S5 (chemistry) and Fig. S6 (with Ag5/PLA1 events), last s10b run
	@bash scripts/s10b_ancestral_states/figure.sh docs/reports/s10b_ancestral_states/figures

figures: fig-s1 fig-1 fig-2 fig-4 fig-s3 fig-s4 fig-3 ## Draw every report figure

pilot-s05: ## Time MAFFT, IQ-TREE and a short MrBayes run per family (sets mrbayes_ngen)
	@bash scripts/s05_gene_trees/pilot/pilot.sh data/interim/s05_gene_trees_pilot

# Step 3's reported checks (docs/reports/s03_homologs/checks/).
domain-coverage-s03: ## Score the anchors with s03's hmmscan against the fragment rule (domain_coverage.md)
	@pfam=( data/cache/s03_homologs/*/Pfam-A.hmm ) && [[ $${#pfam[@]} == 1 && -f "$${pfam[0]}" ]] || \
	  { echo "need exactly one pressed Pfam-A.hmm in data/cache/s03_homologs/ (make s03)" >&2; exit 2; }; \
	  bash scripts/s03_homologs/domain_coverage.sh "$$PWD/$${pfam[0]}" docs/reports/s03_homologs/checks/domain_coverage

tree-variants-s03: ## Score exploratory-tree variants: FAMILY= ALIGNMENTS= REFERENCE= [REFERENCE_MIN=95] [VARIANTS=...]
	@[[ -n "$(FAMILY)" && -n "$(ALIGNMENTS)" && -n "$(REFERENCE)" ]] || \
	  { echo "usage: make tree-variants-s03 FAMILY=ag5 ALIGNMENTS=DIR REFERENCE=TREEFILE [REFERENCE_MIN=95] [VARIANTS='a b']" >&2; exit 2; }
	@bash scripts/s03_homologs/tree_variants.sh "$(FAMILY)" "$(ALIGNMENTS)" "$(REFERENCE)" \
	  "data/interim/s03_homologs_variants/$(FAMILY)" "$(or $(REFERENCE_MIN),95)" $(VARIANTS)

summary-s06: ## Tables for the Step 6 report: saturation by pair class, protein vs nucleotide trees
	@source scripts/lib/common.sh && ant_py scripts/s06_codon_signal/summary.py --root . \
	  --out docs/reports/s06_codon_signal/tables

summary-s08: ## Summary tables for the Step 8 report, from the last s08 run
	@source scripts/lib/common.sh && ant_py scripts/s08_reconciliation/summary.py --root . \
	  --out docs/reports/s08_reconciliation/tables

summary-s09: ## The numbers of the Step 9 report, from the last s09 run
	@source scripts/lib/common.sh && ant_py scripts/s09_loss_verification/summary.py --root . \
	  --out docs/reports/s09_loss_verification/tables

duplication-identity-s08: ## Post hoc: do the analyses duplicate the same copies? (duplication_identity.md)
	@source scripts/lib/common.sh && ant_py scripts/s08_reconciliation/identity.py --root . \
	  --out docs/reports/s08_reconciliation/checks/duplication_identity

rerun-s09: ## The one rerun of the trees and Step 8 with the intact missed copies (FORCE=1 repeats it)
	@bash scripts/s09_loss_verification/rerun.sh

hidden-models-s09: ## Post hoc: intact models hidden behind broken or incomplete loci (hidden_models.md)
	@bash scripts/s09_loss_verification/hidden_models.sh \
	  docs/reports/s09_loss_verification/checks/hidden_models

splice-stops-s09: ## Post hoc: broken loci whose stops sit at splice boundaries (splice_stops.md)
	@source scripts/lib/common.sh && ant_py scripts/s09_loss_verification/splice_stops.py --root . \
	  --out docs/reports/s09_loss_verification/checks/splice_stops

generax-build-s08: ## Check the GeneRax builds on a simulated family (generax_build.md)
	@bash scripts/s08_reconciliation/generax_build.sh docs/reports/s08_reconciliation/checks/generax_build

differences-s07: ## List where the concatenated, ASTRAL and GAGA trees differ (tree_differences.md)
	@source scripts/lib/common.sh && ant_py scripts/s07_species_tree/differences.py \
	  --results results/s07_species_tree --gaga data/sources/gaga/reference_tree.tre \
	  --out docs/reports/s07_species_tree/checks/tree_differences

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
