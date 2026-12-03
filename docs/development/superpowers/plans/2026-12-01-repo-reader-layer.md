# A Repository That Reads Like the Paper — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Reorganise the repository's reader-facing documents around the submitted report, so that a biologist following the report's link finds the paper's steps, numbers and terms. The submitted PDF is preserved exactly.

**Architecture:**
- The submission is frozen as a tag and a release.
- A short front README leads to one hub (`docs/README.md`), which maps the paper's 12 Methods steps to reports, code and runs.
- Every reader-facing document is reworded to the paper's numbering and terms.
- Code changes only for the ancestral-state tier rename (merged from an existing branch) and for numberless in-figure titles.

**Tech Stack:** Markdown, git/gh, Python + R figure scripts (`ant-py`, `ant-r`), pytest via `make check`.

**Spec:** `docs/superpowers/specs/2026-12-01-repo-reader-layer-design.md`

## Global Constraints

- **The submitted PDF is untouchable.** `paper/build/main.pdf` (sha256 `b2270a824b56cd768f7da79fc313dc739c1f2b3b14e7b519e6acba229933a6c3`) and `paper/build/submission.zip` (sha256 `392a106cd5df41ce6663effc9a04eafc10f781a2aa3bc6087cc3feff3847117c`) are never rebuilt, moved or edited. Never run `make -C paper` or tectonic. Re-check both checksums at the end of every task.
- **`paper/` is frozen.** Nothing under `paper/` is edited.
- **No information lost.** Text may be moved, retitled or reworded, never dropped.
- **Provenance is never edited.** `logs/**/provenance.json` stays as written.
- **No deletion** of files, branches or worktrees without asking the user.
- **Terms:**
  - tiers become "strongly supported / most likely / equivocal";
  - loss verdicts are "supported / unresolved / refuted" in prose; the table values `verified`, `broken`, `refuted_max` and `ag5_verified_losses` are mapped in the glossary;
  - model state probabilities are "probability", never "p =".
- **Paper numbering, from the submitted PDF:**
  - main Figures 1–10, Tables 1–5, appendix A1–A18, supplementary tables S1–S13;
  - pipeline Fig. S1 → A1–A2, Fig. 1 → A3–A4, Fig. 2 → A5–A6, Fig. S3 → A7–A10, Fig. S4 → A11–A14, Fig. S6 → A15–A16, Fig. S7 → A17–A18.

  Confirm each mapping with `pdftotext paper/build/main.pdf` before writing it.
- **Paper steps → pipeline:**

  | Paper step | Pipeline |
  |---|---|
  | 1 Sample | s00 + s01 |
  | 2 Annotation quality | s02 |
  | 3 Homologue search | s03 |
  | 4 Family delimitation | s03 |
  | 5 Species trees | s07 |
  | 6 Gene trees | s04 + s05 |
  | 7 Protein or nucleotides | s06 |
  | 8 Reconciliation | s08 |
  | 9 Genome checks | s09 |
  | 10 Sting and venom | s10 |
  | 11 Ancestral states | s10b |
  | 12 Synthesis | s11 |

- **Image:** `docs/assets/ant-portrait.jpg`, from the Commons file "Portrait of an ant, profile view", by Retro Lenses, CC BY 4.0, downscaled to 1,600 px wide. The credit goes under the image with a link to `https://commons.wikimedia.org/wiki/File:Portrait_of_an_ant,_profile_view.jpg`. The local `image.png` is not committed.
- **Repo rules:** a branch from `origin/main`, a PR into `main`, and CI green. `git add` new files before `make check`. Report prose follows the field-standard-terms, cohesive-prose and no-colon-formula rules.

## Review Focus

1. **Moved files leave dangling links**, from the README, PDR, CHANGELOG, `scripts/*/README.md` or other documents, into `docs/development/`. `test_docs_links.py` checks only Markdown links, so Task 4 adds a check for bare-path mentions too.
2. **The report-layout tests** require each step report's `##` headings to stay exactly Summary / Methods / Results / Interpretation / Files [/ Sources]. Rewording must not rename them. Covered by the existing `tests/layout/test_report_layout.py`.
3. **The scripts README headings** (Purpose / Inputs / Method / Decisions / Outputs / Run) must stay. Covered by `tests/layout/test_step_layout.py`.
4. **A paper figure number written wrong** spreads into every page. Task 4 adds a test that the hub's figure map matches `pdftotext` of the submitted PDF.
5. **Merging the tier branch** could reintroduce old palette colours in s10b figure code. Covered by Task 1: redraw, then `grep` for the old hexes.

---

### Task 1: Freeze the submission, merge the tier rename, commit run records

**Files:**
- Branch: `repo-reader-layer` from `origin/main`
- Merge: local branch `asr-support-terms` (199c197, 53bb1f4, 347f141)
- Add: `logs/s07_species_tree/20261122T134945Z/provenance.json`, `logs/s07_species_tree/20261122T171102Z/provenance.json`, `logs/s08_reconciliation/20261123T192753Z/provenance.json`, `logs/s09_loss_verification/20261123T210236Z/provenance.json`

**Interfaces:**
- Produces: tag `v1.0-submitted` on `4194edf`; a GitHub release whose assets are the two untouched files. The release URL is used by Task 3.

- [ ] **Step 1:** Check both sha256 values against Global Constraints. Then run `git tag -a v1.0-submitted 4194edf -m "Report as submitted, 1 December 2026"`, `git push origin v1.0-submitted` and `gh release create v1.0-submitted paper/build/main.pdf paper/build/submission.zip --title "Report as submitted (1 December 2026)" --notes "<two lines: the report title; built from this commit; checksums>"`. Expected: `gh release view v1.0-submitted --json assets` lists both assets, with sizes matching the files on disk.
- [ ] **Step 2:** `git switch -c repo-reader-layer origin/main`, then `git merge --no-ff asr-support-terms`. Resolve conflicts by keeping `main`'s palette and figure code, and the branch's tier names, tables and reports.
- [ ] **Step 3:** Run `make fig-3`. Then `grep -rniE "#(1A9641|FDAE61|D7191C|E69F00|CC79A7|0072B2|009E73|C2410C|2F6FB0|6D4BB5)" scripts/` must give nothing. Look at `fig_s6` and `fig_s7` page 1 (`pdftoppm -r 60`) to confirm the palette and the numberless pies-clear layout.
- [ ] **Step 4:** `git add` the four `provenance.json` files (only those, never the run logs). Run `make check`. Expected: all pass, including `tests/s11_synthesis/test_synthesis.py::test_cli_on_real_results`.
- [ ] **Step 5: Commit** "Merge the ancestral-state tier rename; commit the superseded run records".

### Task 2: In-figure titles without numbers

**Files:**
- Modify: the figure-title builders in `scripts/s08_reconciliation/figure_data.py`, `scripts/s09_loss_verification/figure_data.py`, `scripts/s10b_ancestral_states/figure_data.py`, and the titles in `scripts/s07_species_tree/figure*.{py,R}`, `scripts/s05_gene_trees/figure*`, `scripts/s03_homologs/figure*` and `scripts/s06_codon_signal/figure*` (locate them with `grep -rn '"Fig\. ' scripts/`)
- Test: `tests/s08_reconciliation/test_figure.py:59`, `tests/s09_loss_verification/test_figure.py:65`, `tests/s10b_ancestral_states/test_figure.py:49,109-110,129`

**Interfaces:**
- Produces: titles without a leading `Fig. …` label. The panel letter stays where a figure has panels, for example `"a. Ag5: 3 of 4 losses supported by the genomes"`.

- [ ] **Step 1:** Change the assertions so the tests fail first: `found == "a. Ag5: 3 of 4 losses supported by the genomes"` (s09); `found == "a. Ag5: 5 duplications and 1 loss inferred, before the genome check"` (s08); `[p["title"][:3] for p in panels] == ["a. ", "b. "]` (s10b, two places); and the `fig_3` / `fig_s5` expected title prefixes become `""` (no label). Run them. Expected: FAIL.
- [ ] **Step 2:** Drop the label in each title builder. Keep the descriptive text unchanged.
- [ ] **Step 3:** Run `pytest tests/s0* tests/s1* -q`. Expected: PASS. Then run `make figures`, and `grep -rl "Fig\. S[0-9]\|Fig\. [0-9]\." docs/reports/*/figures/*/*.png` must give nothing; check this with `pdftotext` on each figure PDF.
- [ ] **Step 4: Commit** "Report figures: titles without pipeline numbers".

### Task 3: Front README and image

**Files:**
- Create: `docs/assets/ant-portrait.jpg`
- Rewrite: `README.md`
- Modify: `LICENSE-docs` (add the image's credit and licence)

**Interfaces:**
- Consumes: the release URL from Task 1; the hub path `docs/README.md` (Task 4).

- [ ] **Step 1:** Download the original (`https://upload.wikimedia.org/wikipedia/commons/d/d6/Portrait_of_an_ant%2C_profile_view.jpg`, with a generic User-Agent) into a fresh folder, then `convert -resize 1600x -quality 85` it to `docs/assets/ant-portrait.jpg`. Expected: 1600 px wide, under 600 KB.
- [ ] **Step 2: Write the README**, about one screen:
  - the image, with its credit line;
  - `# Losing the sting, keeping the toxin? Duplication and loss of the venom allergen genes antigen 5 and phospholipase A1 across ants`;
  - 2–3 sentences of question and answer, in the report's wording (from its abstract and conclusion: Ag5 duplicated often and was lost on the formicine stem with the sting, PLA1 was kept);
  - **Read the report** → the release;
  - **Explore the analysis** → `docs/README.md`;
  - **Reproduce** → a 3-line code block (`make envs`, `make s00`, `make help`) and a link to the hub's "How the analysis is built";
  - **Cite and licence**: `CITATION.cff`, MIT for code, CC BY 4.0 for documentation.

  Every item of the current README goes to a stated destination in Task 4:
  - "Start here" and the repository layout → the hub's "How the analysis is built";
  - the status list and issue links → the hub's "Project history";
  - the isoform note → the glossary.
- [ ] **Step 3:** Run `pytest tests/layout -q`. Expected: PASS. Use `grep` to confirm that every link from the old README still appears somewhere in `README.md` or `docs/README.md` (both are committed in Task 4, so run this check again at the end of Task 4).
- [ ] **Step 4: Commit** together with Task 4, which makes the hub that the README links to.

### Task 4: The hub, `docs/development/`, link integrity

**Files:**
- Create: `docs/README.md`, `docs/development/README.md`, `tests/layout/test_hub.py`
- Move (`git mv`): `docs/superpowers/` → `docs/development/superpowers/`; `docs/gaga_inventory.md` → `docs/development/gaga_inventory.md`
- Modify: `docs/reports/README.md` (it becomes the index of detailed reports, opening with a link back to the hub); every file that links to a moved path

**Interfaces:**
- Produces: hub anchors `#the-twelve-steps`, `#glossary`, `#how-the-analysis-is-built` and `#project-history`. The step reports (Task 5) link to `../../README.md#glossary`.

- [ ] **Step 1: Write the failing tests** in `tests/layout/test_hub.py`:
  - `test_hub_lists_the_twelve_paper_steps_in_order`: parse the hub's step table. Assert that the first column is exactly `["1 Sample", "2 Annotation quality", "3 Homologue search", "4 Family delimitation", "5 Species trees", "6 Gene trees", "7 Protein or nucleotides", "8 Reconciliation", "9 Genome checks", "10 Sting and venom", "11 Ancestral states", "12 Synthesis"]`, and that each row links an existing `docs/reports/<step>/README.md` and an existing `scripts/<step>/` folder.
  - `test_hub_figure_numbers_exist_in_the_submitted_pdf`: skip if `paper/build/main.pdf` is absent. Every `Fig\. A\d+`, `Figure \d+`, `Table S?\d+` named in the hub must occur in `pdftotext` of that PDF.
  - `test_no_bare_path_to_moved_docs`: no tracked `.md` file outside `docs/development/` mentions `docs/superpowers/` or `docs/gaga_inventory.md`.

  Run them. Expected: FAIL.
- [ ] **Step 2: Write the hub** with four sections, in this order.
  - **The twelve steps:** a table with the columns Paper step | What it did (one sentence) | In the paper | Detailed report | Code and run. Paper numbers follow Global Constraints. Runs are the `run_id`s from the current `docs/reports/README.md` table (with s10b and s11 updated to the runs merged in Task 1), and the four Task 1 records are listed as superseded.
  - **Glossary:**
    - robust node and robust event;
    - supported / unresolved / refuted loss, with the table values `verified`, `refuted_max`, `broken` → pseudogene;
    - strongly supported / most likely / equivocal;
    - conclusion holds / depends;
    - annotation sources GAGA and RefSeq, and isoforms;
    - pipeline step ids (`s00`–`s11`, `s10b`) and how they map to the paper.
  - **How the analysis is built:**
    - the design system, environments, `config/params.toml` and provenance;
    - tests, running one step, and the old README's "Start here" and layout;
    - `CONTRIBUTING.md`.
  - **Project history:** the proposal, the PDR, the CHANGELOG, `docs/development/`, `workflow/README.md`, the tracker #1 and its sub-issues (#13–#33), and the release.
- [ ] **Step 3:** `git mv` the moved files. Update all links. Write `docs/development/README.md`, an index of internal documents in two sentences plus a list. Run `pytest tests/layout -q`. Expected: PASS, including `test_docs_links.py`.
- [ ] **Step 4:** `git add`, run `make check`, check that both sha256 values are unchanged, then **commit** README, image, LICENSE-docs, the hub and the moves: "Front page and hub organised by the paper's steps".

### Task 5: Step reports in the paper's language

**Files:**
- Modify: `docs/reports/s*/README.md` (13 reports) and `docs/reports/*/checks/*.md`

**Interfaces:**
- Consumes: the hub anchors from Task 4; the mappings in Global Constraints.

- [ ] **Step 1:** In each report:
  - The H1 becomes the paper step name: `# Reconciliation (paper step 8)`.
  - Directly under the H1 goes the line `Pipeline step \`s08_reconciliation\` · In the paper: Figure 7, Figs. A7–A10, Table S7 · [Glossary](../../README.md#glossary)`.
  - "Step N" in prose becomes the paper step's name. It stays as `sNN` only where a path or command is meant.
  - Figure references use paper numbers: the first mention is "Fig. A17 (pipeline Fig. S7)", and later mentions are paper numbers only. Pipeline Figs. 1–4 and S5 are called "the step's report figure", with the paper figure that redrew them.
  - Tier words become the paper's (Task 1 already covers s10b and s11; check the others).

  Keep the `##` headings exactly as they are.
- [ ] **Step 2:** Do the same for `checks/*.md` (H1 and step references only).
- [ ] **Step 3:** Run `pytest tests/layout -q` and check both sha256 values. Expected: PASS and unchanged. Then `grep -rnE "\bStep [0-9]+b?\b" docs/reports` must give no prose hits. Every remaining hit has to be inside a path or code span; list any that are left in the commit message.
- [ ] **Step 4: Commit** "Step reports: the paper's step names, numbers and terms".

### Task 6: PDR, methods READMEs, data and workflow READMEs

**Files:**
- Modify: `PDR.md`, `scripts/*/README.md` (13), `data/README.md`, `workflow/README.md`, `CHANGELOG.md` (one new top entry only)

- [ ] **Step 1: PDR.**
  - Headings `## Step N rules` become `## <Paper step name> (paper step K; pipeline sNN)`.
  - `## Implementation phases`, `## Work tracking` and `## Next steps` move to the end, under `## Project history (as planned in November 2026)`.
  - All decision text and dates stay. Fix any anchors that other files link to; `test_docs_links.py::test_anchors_resolve` will catch broken ones.
- [ ] **Step 2: Methods READMEs.** The H1 gains the paper step name. In the prose, "Step N" and pipeline figure labels follow the Task 5 rules. The six required `##` headings stay.
- [ ] **Step 3:** Apply the same rules to `data/README.md` and `workflow/README.md`. Add a CHANGELOG entry dated 2026-12-01 that summarises the reorganisation and links the hub and the release.
- [ ] **Step 4:** Run `make check` and check both sha256 values. Expected: PASS and unchanged. **Commit** "PDR and methods READMEs in the paper's language".

### Task 7: Close-out

- [ ] **Step 1:** Push `repo-reader-layer` and open a PR into `main` (body: what moved where, the no-information-lost check, and the frozen release). Watch CI until it is green.
- [ ] **Step 2:** Close issues #1 and #32, each with a comment linking the hub, the release `v1.0-submitted`, and PRs #64 and this one.
- [ ] **Step 3:** Compare the local branches `report-draft` and `report-figures` (worktrees `../ant-report` and `../ant-figures`) with `main`. List every file or change they hold that `main` lacks, and bring that list to the user. Delete nothing.
- [ ] **Step 4:** Final check that both sha256 values are unchanged and the release assets match them.
