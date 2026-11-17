# Ant venom-gene phylogenetics

Course project on the duplication and loss of venom allergen genes across ants, and whether they track the loss or reduction of the sting. The plan is the [proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf), with the changes in the [decision record](PDR.md):

- **56 ants across 12 subfamilies.** 50 use GAGA study annotations and 6 use RefSeq. Four hymenopteran outgroups: *Vespula*, *Polistes*, *Apis* and *Nasonia*.
- **Core gene families:** Antigen 5 (Ag5) and phospholipase A1 (PLA1). **Extension, after the core:** hyaluronidase and dipeptidyl peptidase IV (DPP-IV).
- **Analyses:** a BUSCO species tree (concatenation and ASTRAL), gene trees, reconciliation (Notung and GeneRax), genome checks of inferred losses, and ancestral states of the sting.

The first steps will be run **ad hoc**, recording commands and decisions, before a **modular Nextflow workflow** is built. No download, BUSCO, BLAST or tree analysis has been run yet.

## Start here

1. Read the [project decision record](PDR.md).
2. The 56-ant sample is listed in the [decision record](PDR.md#sampling). The inventory tables still hold Rafael's [38-ant GAGA sample](data/inventory/proposed_taxa.tsv); the [full inventory](data/inventory/gaga_species_inventory.tsv) contains all 163 GAGA datasets.
3. Use the [default reference queries](data/references/queries/all_queries.faa): Ag5 and PLA1 are core; hyaluronidase and DPP-IV are the extension ([config/families.tsv](config/families.tsv)). Four [supporting references](data/references/supporting/all_supporting_queries.faa) are optional; see the [validation findings](data/references/README.md).
4. Install the software: five conda environments (in [envs/](envs/)) and Notung ([setup guide](docs/environments.md)). SignalP 6.0 needs a personal academic licence.
5. Follow the [ad hoc run guide](analysis/test_run/README.md) and record each run with its notes template.

## Repository layout

```text
PDR.md                    Project scope and decisions
config/                   Taxon selection and reference-file mapping
data/
  inventory/              Full inventory, proposed sample and download manifest
  references/             Reference FASTAs, curation decisions and validation
  sources/                Small source snapshots with provenance/checksums
  archive/                Earlier survey, retained for provenance
analysis/test_run/        Ad hoc run guide, run notes and future step scripts
scripts/
  inventory/              Inventory preparation and URL-check helpers
  references/             Reference preparation and validation helper
  setup/                  Fetches tools that are not on conda (Notung)
docs/
  environments/           Conda environment files, lock files and setup guide
  proposals/              Project proposal v2
  reports/                Small, reviewed artifacts from completed analyses
  gaga_inventory.md       GAGA data findings
workflow/                 Plan for the later modular Nextflow implementation
tools/                    Fetched third-party tools (ignored by Git)
```

Large downloads go in `data/raw/`, intermediate files in `data/interim/` or `work/`, and run outputs in `results/test_run/<run_id>/`. These generated locations are ignored by Git. Keep reviewed notes and small curation decisions in the repository. See the [data guide](data/README.md).

## Preparation helpers

From the repository root, rebuild the existing metadata and reference products:

```sh
python scripts/inventory/build_gaga_inventory.py
python scripts/references/prepare_reference_sequences.py
```

Both use committed snapshots and Python's standard library. They do not run the biological analyses. The optional network check and helper details are in [scripts/README.md](scripts/README.md).

## Current status

- **Done:** inventory and reference preparation.
- **Agreed 16 November 2026:** the scope (see the [changelog](CHANGELOG.md)).
- **Archive access:** the GAGA archive on ERDA is reachable again ([#19](https://github.com/rafaelmdc/ant/issues/19)), with per-species protein/CDS/GFF3/genome bundles.
- **Software:** five conda environments in `envs/` (`ant-py`, `ant-phylo`, `ant-busco`, `ant-r`, `ant-signalp`), pinned and tested on Linux, with lock files; see [docs/environments.md](docs/environments.md).
- **Not started:** proposal Step 1 ([#13](https://github.com/rafaelmdc/ant/issues/13), downloads and checksums) and Step 2 ([#31](https://github.com/rafaelmdc/ant/issues/31), BUSCO).
- **Isoforms:** use GAGA's full gene sets, not the representative-isoform files; see the [decision record](PDR.md#data-and-annotation).

Track work in the [project tracker (#1)](https://github.com/rafaelmdc/ant/issues/1). Its sub-issues follow the proposal's Steps 1–11; the mapping from steps to issues is in the [decision record](PDR.md#work-tracking). Link run notes, methods and reviewed outputs to the relevant issues.

Further context: [GAGA inventory findings](docs/gaga_inventory.md), [updated proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf), and the [later Nextflow plan](workflow/README.md).

## Branches and pull requests

- **Start every pull request from the latest `main`:** `git fetch` then `git switch -c <branch> origin/main`. Do not branch from another open PR's branch. If your work depends on an unmerged PR, wait for it to be merged.
- **One topic per PR.** Once a PR is merged, do not push more commits to its branch. Open a new PR from `main` instead, otherwise the extra commits never reach `main`.
- **Delete the branch once its PR is merged,** both on GitHub and locally:

  ```sh
  git switch main && git pull --ff-only
  git branch -d <branch>             # local copy
  git push origin --delete <branch>  # GitHub copy, unless already removed
  git fetch --prune                  # drop stale remote-tracking refs
  ```

  The repository owner can enable GitHub's "Automatically delete head branches" setting (Settings → General → Pull Requests) so that the GitHub copy is removed on merge. The local copy still needs deleting by hand.
- Record decisions and notable changes in [CHANGELOG.md](CHANGELOG.md).
