# Contributing

How changes reach `main`. The analysis rules (step folders, parameters, provenance, raw data) are in the [design system](../docs/design_system.md).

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
- Record decisions and notable changes in [CHANGELOG.md](../docs/changelog.md).

## Before opening a PR

- [ ] `make check` passes (pre-commit hooks and the test suite).
- [ ] Every step you changed has its `README.md` updated (Method and Decisions).
- [ ] New or changed values are in `config/params.toml`, not hard-coded.
- [ ] `docs/changelog.md` records the change.
- [ ] Every check or comparison you report is a committed script, with its finding written up in `docs/reports/<step>/` (design system §1).
- [ ] Nothing under `data/raw/`, `data/interim/` or `results/` is committed; provenance records of reported runs are.
