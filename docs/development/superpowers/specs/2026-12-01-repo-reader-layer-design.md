# A repository that reads like the paper

Date: 2026-12-01. Base: `origin/main` (PR #64 merged; the report has been submitted).

## Intent

The report links to this repository, in Methods, "Software and reproducibility". The person who follows that link is an evolutionary biologist. They know the paper's twelve Methods steps, figure numbers and terms. They do not know the pipeline's internal numbering (`s00`–`s11`, `s10b`), its figure labels (Fig. S1–S7) or its working language ("called", "favoured", "Step 8 rules").

The repository should welcome that reader. The front page should be short and friendly, one hub should map everything to the paper, and every document should speak the paper's language. It must stay complete for anyone who wants to rerun or audit the analysis.

## Goals

1. A simple front `README.md`: the ant photo, the question and the answer in two or three sentences, and links to the report, the hub, how to reproduce, and how to cite.
2. A central hub, `docs/README.md`, that the README's "further context" (and the paper's link, through the README) leads to. It is organised by the paper's twelve Methods steps.
3. All of `docs/`, the PDR and the step reports reworded to the paper's numbering, figure and table numbers and terms. Technical choices and details stay; they are reworded, not removed.
4. Open issues resolved, unmerged work brought in or accounted for, and the local repo left consistent (code, results and reports using the same terms).

## Non-goals and anti-goals

- **Non-goal:** restructuring the code into the paper's twelve steps. The paper's steps do not map one-to-one onto the pipeline's: `s00`+`s01` → 1, `s03` → 3 and 4, `s04`+`s05` → 6. Script folders, `results/`, run records and make targets keep their names (decided: approach 2 below).
- **Anti-goal:** losing information. Every fact, decision, number, link and file now in the repository remains reachable. Text may be moved, retitled or reworded, but is never dropped.
- **Anti-goal:** rewriting provenance. Run records (`logs/**/provenance.json`) are never edited, because they record what actually ran under the names it ran with.
- **Anti-goal:** deleting anything without asking the user first. This covers files, branches, worktrees and sections.

## Approaches considered

| | What changes | Verdict |
|---|---|---|
| 1. Restructure the code into the paper's 12 steps | Split `s03`; merge `s00`/`s01` and `s04`/`s05`; rename everything | Rejected: it rewrites working, tested code, and the run records would no longer match the code |
| **2. A reader layer in the paper's 12 steps** | The hub and all reports use paper numbering, figure numbers and terms; internal names stay and are mapped once in the hub | **Chosen by the user** |
| 3. Rename only the folders that map one-to-one | A mix of paper and pipeline numbering | Rejected: more confusing than either option above |

## Decided

### Front README

- **Image:** "Portrait of an ant, profile view", Wikimedia Commons Featured Picture (2020 Picture of the Year finalist), by Retro Lenses, CC BY 4.0, 3,444 × 2,250 px. It is downloaded from `https://upload.wikimedia.org/wikipedia/commons/d/d6/Portrait_of_an_ant%2C_profile_view.jpg`, stored as `docs/assets/ant-portrait.jpg` (downscaled to about 1,600 px wide for the page; the original source is linked), and credited under the image with author, licence and source link. Its licence is added to `LICENSE-docs`.
- The user's `image.png` (untracked, from ausemade.com.au, where no reuse licence is given) is **not** committed. Deleting the local file is the user's call.
- **Content:**
  - the report's title as the heading;
  - a two- to three-sentence summary in the report's words;
  - four links: the report PDF (`paper/build` is ignored by Git, so this is the committed source in `paper/`, or a release if the builder sets one up and the user agrees), the hub, a three-command reproduce block, and citation and licence.
- **Removed from the README:** no status list, no issue numbers, no repository tree. Their content moves to the hub (layout) and to the history section (status and issues).

### The hub (`docs/README.md`)

The current `docs/reports/README.md` content moves into the hub or stays as the reports index, linked from the hub.

1. **One table of the paper's twelve Methods steps**, in paper order. For each step:
   - its paper name;
   - one plain sentence on what it did;
   - the paper's figures and tables: main Figures 1–10, Tables 1–5, appendix figures A1–A18 and supplementary tables S1–S13;
   - the detailed report;
   - the code folder(s) and run(s).

   Paper numbers are taken from the submitted PDF, the build of `main` at the submission tag (see "Submission"). For example, pipeline Fig. S7 is A17–A18 and pipeline Fig. S6 is A15–A16.
2. **Glossary in the paper's terms:** robust node, robust event, supported / unresolved / refuted loss, strongly supported / most likely / equivocal, and the conclusion tiers. Each entry gives where the term is defined.
3. **How the analysis is built:** the design system, environments, parameters, provenance, tests, and how to rerun one step. This is reworded for a biologist reader; the content is kept.
4. **Project history:**
   - the proposal and decision record;
   - the changelog;
   - the closed project tracker (#1) and its sub-issues;
   - the internal working documents in `docs/development/`.

### Step reports (`docs/reports/<step>/README.md`)

- **Folders keep their names.** Each report opens with a line naming its paper step(s) and the paper's figures and tables it supports.
- **Titles use the paper's step name.** The pipeline id stays in a subtitle or in the opening line.
- **Figure references use paper numbers** (for example "Fig. A17"). The first mention in each report also gives the pipeline label (for example "pipeline Fig. S7"), so the figure folder names (`fig_s7/`) still make sense. A pipeline figure with no single paper counterpart (pipeline Figs. 1–4 and S5) is called "the step's report figure", with a line naming the paper figure that redrew or summarised it (builder's call: this avoids clashes such as pipeline Fig. 1 ≠ paper Fig. 1).
- **In-figure titles** of the pipeline figures lose their numbers and keep their descriptive text ("Fig. S7a. Ag5 on ancestral venom chemistry: …" → "Ag5 on ancestral venom chemistry: …"). That way they can never contradict the paper's numbering. File and folder names stay. Tests that assert titles are updated (builder's call).
- **"Step N" in running text** becomes the paper's step name, with the pipeline id where a path is meant.
- **Wording** follows the user's standing rules: field-standard terms, "probability" for model-based state probabilities (never "p ="), cohesive prose, and computational detail kept but explained.

### PDR, changelog, other docs

- **PDR:**
  - section headings become paper step names, for example "Step 8 rules" → "Reconciliation (step 8; pipeline `s08`)";
  - "Next steps", "Implementation phases" and "Work tracking" are kept, marked as historical and moved to the end under "Project history";
  - decisions and their dates are unchanged.
- **CHANGELOG:** unchanged except for a new top entry for this reorganisation.
- **`docs/development/`** (new):
  - `docs/superpowers/` (design specs and plans);
  - `docs/gaga_inventory.md` (the GAGA data survey);
  - a link to `workflow/README.md` (the later Nextflow plan; the file stays where it is).

  Every link to a moved file is updated; `tests/layout/test_docs_links.py` must pass. `docs/design_system.md` and `docs/environments.md` stay in `docs/` (they are how the analysis is built).
- **CONTRIBUTING.md:** kept; linked from the hub's "How the analysis is built".

### Submission (decided by the user)

- `paper/` is frozen as submitted. The merge commit of PR #64 on `main` (4194edf, which holds the submitted text and figures) gets the tag `v1.0-submitted`. A GitHub release of that tag carries `main.pdf` and `submission.zip` as assets. The README's "Read the report" links to that release.
- After the tag, nothing in `paper/` is reworded. A later rebuild may differ from the submitted PDF (for example the appendix pages pick up the untitled figures); the tag and release are the record of what was submitted.

### Terms (decided by the user)

- Only the ancestral-state tiers are renamed in code (below). Other pipeline words in code and tables (loss verdict `verified` = the paper's "supported", loci `broken` = "pseudogene / broken", columns such as `ag5_verified_losses` and `refuted_max`) stay. The hub's glossary maps each of them to the paper's term, and the step reports' prose uses the paper's term.

### Consistency fixes

- **Ancestral-state tiers:** the local branch `asr-support-terms` (199c197, 53bb1f4, 347f141; 29 Nov) renames "called / favoured / unresolved" to the paper's "strongly supported / most likely / equivocal" in code, reruns s10b and s11, and updates their reports and tables. It is **merged** (not rebased) into this work, so the commits its run records name (for example 53bb1f4) stay in `main`'s history (builder's call). Conflicts are resolved against tonight's figure changes. Its rerun outputs and run records are kept, and the s10b figures are redrawn with the palette. Afterwards `make check` passes locally, including `test_cli_on_real_results`.
- **Run records:** the four untracked `provenance.json` files (s07 ×2 and s09, success; s08, failed; 22–23 Nov) are committed. The hub's run table marks which runs the report uses. Run logs stay ignored, as now.
- **Issues:** close #1 (project tracker) and #32 (figures, report and presentation; the user confirms the presentation was delivered, and the tag above completes its rule), each with a closing comment that links the hub, the release and the merged PRs.
- **Other unmerged local branches and their worktrees:** `report-draft` (ff65c69), `report-figures` (6ca112d; worktrees `../ant-report` and `../ant-figures`). The builder compares them with `main`, lists anything they hold that is not on `main`, and brings the list to the user. Nothing is deleted without approval.

### Scope of the rewording (builder's call)

- **Reworded:**
  - `README.md`, `docs/**` and `PDR.md`;
  - the methods READMEs `scripts/*/README.md` (the step reports link to them, so readers reach them);
  - `data/README.md` and `workflow/README.md`.
- **Not reworded:**
  - code, code comments and test docstrings (only test assertions on in-figure titles change);
  - the bodies of closed issues;
  - anything in `paper/` (frozen).

## Constraints

- Work on a new branch from `origin/main`, delivered as a PR into `main`. Pre-commit and `make check` must pass, and CI must be green.
- Memory rules apply: the Makefile stays in sync with any hand-run script; new files are staged before `make check`; every check becomes a committed script and report; report prose follows the field-standard-terms, probability-not-p, cohesive-prose and no-colon-formula rules.
- Figure styling stays as merged in #64 (the palette, Liberation Sans).

## Left to the builder

- The exact one-sentence descriptions in the hub table, drawn from the report's Methods.
- How the report PDF is offered from the README. The default is the LaTeX source plus the build command; a GitHub release with the PDF only if the user agrees.
- The order of glossary entries, and how to split long PDR sections when re-heading them.
