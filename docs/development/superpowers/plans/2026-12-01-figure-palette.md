# One Palette for Every Figure — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Recolour every main and supplementary figure to the approved 8-colour palette, with the matching shape and fill encodings, and replace the Fig. 1 tags with the robustness box. No information is lost.

**Architecture:** Both code bases read one palette file, `scripts/lib/palette.tsv`: the Python main figures through `paper/figure-src/shared/figstyle.py`, and the R supplementary figures through a new `scripts/lib/palette.R`. Parity therefore needs no separate check. A palette check script (colour-vision ΔE) with a make target and a committed report guards the values. Each figure script is then recoloured, the figures are redrawn, and the paper is rebuilt.

**Tech Stack:** Python 3 + matplotlib (`ant-py` env), R + ape (`ant-r` env), pytest via `make check`, Tectonic for the paper.

**Spec:** `docs/superpowers/specs/2026-12-01-figure-palette-design.md`

## Global Constraints

- Palette, verbatim: Formicinae `#dc61b4`, Myrmicinae `#c9a64a`, Ponerinae `#1f9175`, Dolichoderinae `#885af5`, Dorylinae `#83461b`, Pseudomyrmecinae `#0eb0fd`, other ant subfamilies `#bdbdbd`, outgroups `#555555`, duplication `#114fba`, loss `#db551d`.
- Neutrals: ink `#1a1a1a`, mid-grey `#8a8a8a`, light grey `#c8c8c8`.
- Each hue is used for its meaning only, in every figure. No other element may be blue, vermilion or a subfamily hue (tints of a meaning's hue keep that meaning).
- Text is never in a palette hue: subfamily colour goes on chips, ring segments, bands or bars; species names stay ink.
- Sting: functional = ink, reduced = mid-grey, lost = white (squares, pies). Sting branches: functional ink, reduced mid-grey, lost light grey, all at about the same width. No dashes, no double lines.
- Venom chemistry: symbols ● protein, ▲ formic acid, ◆ alkaloid, × non-venom defence, in ink. Pie and square fills: protein ink, alkaloid mid-grey, formic acid diagonal hatching, non-venom defence dots.
- Duplication = triangle. Loss = circle (filled = supported by the genome; open = unresolved or not yet checked; the legend names which). Allergen reference = black star, drawn as a polygon.
- Evidence level = size: full-size mark = coded for the species, smaller = from a congener or the subfamily.
- No event mark, count or label overlaps a node pie.
- Typeface Liberation Sans only (`pdffonts`). Playbook rules in `paper/figure-src/FIGURE-PLAYBOOK.md` §6–§8 apply.
- Repo rules: every check is a committed script + make target + report `.md`; `git add` new files before `make check`; make targets are listed in the README where the Makefile requires it (`tests/layout/test_make_targets.py`).
- Work on a branch `figure-palette` made from `paper`, with the PR into `paper`.

## Review Focus

1. **A state missing from the data** (for example a sting state with no tips in one family): legends must list only the states drawn, and the pie and square fills must not error on an absent state. Test in Task 4.
2. **Pies at the root or on very short branches:** event marks must still clear the pie, even when the branch is shorter than the pie diameter. Test in Task 4.
3. **Ambiguous tip states `a|b` with patterned fills:** two adjacent squares, each with its own hatch or dots, must stay distinct. Test in Task 4.
4. **Greyscale print:** duplication blue and loss vermilion stay apart because their shapes differ (triangle vs circle). Checked by the greyscale render in Task 7.
5. **Leftover old colours:** any hard-coded hex from the old palettes left in a figure script breaks the one-meaning rule. Test in Task 1 (a scan for the old hexes).

---

### Task 1: The palette file, its readers and its check

**Files:**
- Create: `scripts/lib/palette.tsv`, `scripts/lib/palette.R`, `scripts/lib/palette_check.py`, `docs/reports/figure_palette.md` (written by the check)
- Modify: `paper/figure-src/shared/figstyle.py`, `scripts/lib/figure_layout.R:1-10`, `Makefile` (new target `palette-check`), `README.md` (target list, if required by `test_make_targets.py`)
- Test: `tests/lib/test_palette.py`

**Interfaces:**
- Produces, `palette.tsv` columns `key	hex	meaning`. Keys: `formicinae myrmicinae ponerinae dolichoderinae dorylinae pseudomyrmecinae other_ants outgroups duplication loss ink grey_mid grey_light`.
- Produces (Python, `figstyle`):
  - `SUBFAMILY: dict[str, str]`, keyed `'Formicinae', …, 'other ant subfamilies', 'outgroups (not ants)'`;
  - `DUPLICATION`, `LOSS`, `INK`, `GREY_MID`, `GREY_LIGHT`;
  - `RAMP = ('#eeeeee', INK)` (grey support ramp);
  - `STING_FILL = {'functional': INK, 'reduced': GREY_MID, 'lost': 'white'}`;
  - `STING_BRANCH = {'functional': INK, 'reduced': GREY_MID, 'lost': GREY_LIGHT}`;
  - `CHEM_FILL = {'protein': INK, 'alkaloid': GREY_MID, 'formic_acid': 'hatch', 'non_venom_defence': 'dots'}`;
  - `tint(hex: str, t: float) -> str` (mix with white; `t` = share of the colour);
  - `Canvas.star(x, y, r, **kw)` and `Canvas.patch(x, y, w, h, fill)`, where `fill` may be a hex, `'hatch'` or `'dots'`.
  - `ACCENT` and `NAVY` are removed (importing them must fail).
- Produces (R, `palette.R`, sourced by `figure_layout.R`):
  - `sub_cols` (same names as today), `col_duplication`, `col_loss`, `ink`, `grey_mid`, `grey_light`;
  - `STATE_FILL` (named chr: functional, reduced, lost, protein, alkaloid, formic_acid, non_venom_defence → hex / `"hatch"` / `"dots"`);
  - `draw_pie(x, y, r, shares, fills)`, `fill_square(x, y, half, fill)` and `draw_star(x, y, r, col)`, all in user coordinates;
  - `pie_box(x, y, r)`, which returns a data.frame row `kind="pie", x0, y0, x1, y1` for the layout tables.
- Produces: `python scripts/lib/palette_check.py --out docs/reports/figure_palette.md` exits 1 if any check fails.

- [ ] **Step 1: Write the failing tests** in `tests/lib/test_palette.py`:
  - `test_palette_values_are_the_approved_ones`: reads `palette.tsv` and asserts the exact hex for every key in Global Constraints.
  - `test_figstyle_reads_the_palette`: imports figstyle and asserts `SUBFAMILY['Formicinae'] == '#dc61b4'`, `DUPLICATION == '#114fba'` and `LOSS == '#db551d'`; also asserts that importing `NAVY` raises.
  - `test_colourblind_separation`: `palette_check.worst_pairs(hexes)` gives a CVD minimum ≥ 8.0 (protan/deutan, Machado 2009 severity 1.0, OKLab ΔE×100) and a normal-vision minimum ≥ 15.0 over all pairs of the 10 meaning colours. The expected values are about 10.0 and 17.9.
  - `test_no_old_hex_left`: scans `paper/figure-src/*/draw_*.py`, `scripts/**/figure*.R` and `scripts/lib/*.R` for any of `#C2410C #2F6FB0 #6D4BB5 #1A9641 #FDAE61 #D7191C #E69F00 #CC79A7 #0072B2 #009E73 #D55E00 #E7298A #E6AB02 #1B9E77 #7570B3 #8C510A #56B4E9 #1d4e79 #c2452d #006b5f #96366f #b9cde0 #f0ece6 #c47a1c #8f3412` (case-insensitive) and expects none. It is marked `xfail(strict=True)` until Task 6 removes the last one.
  - `test_r_palette_matches` (skip without `ant-r`): runs `Rscript -e 'source("scripts/lib/palette.R"); cat(col_duplication, sub_cols[["Formicinae"]])'` and asserts `#114fba #dc61b4`.
- [ ] **Step 2: Run** `pytest tests/lib/test_palette.py -v`. Expected: FAIL, because `palette.tsv` doesn't exist yet.
- [ ] **Step 3: Implement** `palette.tsv`, the figstyle readers, `palette.R`, and `palette_check.py` with `worst_pairs(hexes: list[str]) -> dict` (keys `cvd`, `cvd_pair`, `normal`, `normal_pair`) and `main(argv) -> int`, which writes the report table: each pair's protan / deutan / tritan / normal ΔE, plus the thresholds. Use the Machado 2009 severity-1.0 matrices and the OKLab conversion, as in the dataviz validator.
  - In `figure_layout.R`, replace the `sub_cols` literal with `source(file.path(dirname(sys.frame(1)$ofile), "palette.R"))`. `$ofile` is set because every caller loads it with `source()`. `palette.R` finds `palette.tsv` the same way.
  - `draw_pie` draws its wedges with `polygon()`. Hatching uses `density=25, angle=45`. Dots are a grid of `points(pch=16, cex=0.15)` kept inside the wedge by angle and radius. Every wedge gets an ink outline.
- [ ] **Step 4: Add the make target** `palette-check: ## Check the figure palette for colour-blind separation (docs/reports/figure_palette.md)`. Run it, then run `pytest tests/lib/test_palette.py -v`. Expected: PASS, except `test_no_old_hex_left`, which is xfail.
- [ ] **Step 5: Commit**
```bash
git add scripts/lib/palette.tsv scripts/lib/palette.R scripts/lib/palette_check.py docs/reports/figure_palette.md tests/lib/test_palette.py paper/figure-src/shared/figstyle.py scripts/lib/figure_layout.R Makefile README.md
make check && git commit -m "Figure palette: one file for Python and R, and its colour-blind check"
```

### Task 2: Fig. 1 (methods overview), with the robustness box

**Files:**
- Modify: `paper/figure-src/methods-1/draw_methods_1.py`
- Test: none beyond the existing `numbers()` asserts. Visual check per playbook §7.5.

**Interfaces:**
- Consumes: `figstyle.INK`, `DUPLICATION`, `LOSS`, `Canvas.poly`, `Canvas.circle`.

- [ ] **Step 1:** Remove the `agree` argument and badge from `step_box`, and the badge legend. Change the step texts: 6 → `'ML, Bayesian and NJ trees'`; 8 → `'Notung and GeneRax, every root'`; 9 → `'genome searched at each loss'`; 12 → `f"{n['conclusions']} conclusions tested"`.
- [ ] **Step 2:** Add `robustness_box(c, x, y, w, h, n)`:
  - an unnumbered box with an ink outline on white;
  - the heading `'Robustness'` with `'a result is kept only if every alternative analysis recovers it'`;
  - a ruled table with columns result | criterion | Ag5 | PLA1, holding exactly the rows in the spec;
  - the event cells drawn as a blue triangle + number and a vermilion circle + number;
  - all numbers taken from `numbers()`.

  Place it in the bottom row across columns 2–4, with its top level with step 4's top. Keep every existing arrow. Add `down` arrows into the box from the bottom of steps 7, 9 and 12.
- [ ] **Step 3:** Change the key line to `'Two numbers: Ag5 / PLA1.  ▲ duplications, ● losses.  "uses": …'`, with the ▲ and ● drawn as shapes in their colours. Rewrite `caption()` so it describes the box instead of the "tags", keeping all four definitions.
- [ ] **Step 4:** Run `python paper/figure-src/methods-1/draw_methods_1.py`. Rasterise the output with `pdftoppm -r 200` and check for collisions, overflow and unaligned bottoms. Expected: no text outside its box, and the box bottom level with step 4 or the figure ending at the box.
- [ ] **Step 5: Commit** `git commit -m "Fig. 1: robustness box replaces the agreement tags"`.

### Task 3: The other main figures (Python)

**Files:**
- Modify: `paper/figure-src/figure-{1..7}/draw_figure_*.py`, `paper/figure-src/methods-{2,3}/draw_methods_*.py`, `paper/figure-src/FIGURE-PLAYBOOK.md` §6 (colour row)
- Test: visual and greyscale per figure (playbook §7.5–7.6)

**Interfaces:**
- Consumes: everything Task 1 adds to `figstyle`.

- [ ] **Step 1: Figs. 1–4, methods-2, methods-3.** Apply these replacements and update each `caption()` that names a colour:
  - `ACCENT` diamonds → `Canvas.star` in ink. Figure-1's caption becomes "Black stars mark…".
  - `NAVY` glyphs and wedges → `INK`.
  - `LIGHT` → `GREY_LIGHT`.
  - Navy-based `RAMP` uses → the grey `RAMP`.
  - Figure-3's local constants → imports from figstyle. Its p = 0.05 line becomes ink, dashed.
  - Figure-4's pair classes → grey ramp steps, and its dup/loss bars → `DUPLICATION` / `LOSS`.
  - Methods-2: Ag5 → `INK`, PLA1 → `GREY_MID`, with the caption's "navy" → "black".
  - Methods-3: exons → `INK`. "Supported" becomes bold ink.
- [ ] **Step 2: Figs. 5–7.**
  - Fig. 5: duplication markers become triangles (`'^'`). "Copies differ" is an open triangle. `INTERNAL` = `tint(DUPLICATION, 0.52)`. The Formicinae band = `tint(SUBFAMILY['Formicinae'], 0.13)`, in the figure and in its legend.
  - Fig. 6: duplication / loss rows → `DUPLICATION` / `LOSS`, keeping the filled / open circles. Ag5 / PLA1 → `INK` / `GREY_MID`.
  - Fig. 7:
    - branches use `STING_BRANCH`, at about the same width (drop the 1.0 vs 0.63 width rule);
    - sting boxes use `STING_FILL` with an ink edge;
    - evidence uses size: a full box (w×1.5) for species-level codes, a 0.65× box from a congener or the subfamily. Venom glyphs scale the same way;
    - "not strongly supported" chips get a small `?` after the chip instead of an outline;
    - the Formicinae band is tinted as in Fig. 5;
    - `UNKNOWN` is drawn as `'?'` in `MUTED`.
- [ ] **Step 3:** Run `make -C paper figures`. Rasterise each PDF. Check at 200 dpi and in greyscale (`convert -colorspace Gray`). Expected: every legend entry from before is still present, no collisions, and only Liberation Sans in `pdffonts`.
- [ ] **Step 4:** Update the colour row of the playbook §6 to the new rules. **Commit:** `git commit -m "Main figures: the shared palette, triangles for duplications, sting and venom by fill"`.

### Task 4: The R event trees: pies, marks and overlaps

**Files:**
- Modify: `scripts/lib/event_tree.R`, `scripts/s10b_ancestral_states/figure.R`
- Test: `tests/s10b_ancestral_states/test_figure.py`, `tests/s08_reconciliation/test_figure.py`

**Interfaces:**
- Consumes: `palette.R` from Task 1 (`draw_pie`, `fill_square`, `pie_box`, `STATE_FILL`, `col_duplication`, `col_loss`).
- Produces: layout tables gain rows `kind="pie"`.

- [ ] **Step 1: Write the failing tests** (skip without `ant-r`), built from a small tree as in `test_every_event_is_drawn_and_nothing_overlaps`, but with a `pies` table and a `states` table:
  - `test_no_mark_or_label_touches_a_pie` (s10b): no `pie` box intersects any `duplications`, `number`, loss-kind or `label` box. One duplication sits on a branch whose parent node has a pie, and one sits on the shortest branch.
  - `test_states_absent_from_the_data_are_not_in_the_legend` (s10b): the pies hold only `protein` and `alkaloid`. The draw succeeds, and the legend text (read from a returned or written legend file, or the layout `states` row text) has no `formic` or `non venom`.
  - `test_ambiguous_tip_gets_two_squares` (s10b): a tip `formic_acid|alkaloid` produces two `state` boxes that don't overlap.
  - `test_loss_kinds_use_the_loss_colour` (s08): `grep` `event_tree.R` finds no `col_unresolved`, and `LOSS_COL[["unresolved"]] == col_loss` via `Rscript -e`.
- [ ] **Step 2: Run** `pytest tests/s10b_ancestral_states/test_figure.py tests/s08_reconciliation/test_figure.py -v`. Expected: the new tests FAIL.
- [ ] **Step 3: Implement.**
  - **Losses:** `LOSS_COL` and `LOSS_BG` use `col_loss` only, so unresolved becomes an open vermilion circle. Remove `col_unresolved`. `edge_col` for branches with losses becomes `col_loss`. "Refuted" keeps the ink × only where no chemistry × is in the same figure. In S6 and S7, which have no refuted losses, nothing changes.
  - **Duplications:** the triangle is filled `col_duplication` with no white edge. It sits at `x0 + max(0.16*(x1-x0), r_pie + rx)` from the parent node. If the branch is too short for that, it goes at the branch midpoint and its count goes below the branch.
  - **Pies and squares:** `draw_states` uses `draw_pie` and `fill_square` with `STATE_FILL`. Unknown is drawn as `?` in `muted` instead of a white square. Each pie's `pie_box` is added to `marks` before the labels are placed (`place_labels` already avoids `blocked` boxes).
  - **Legends:** the state legends in `draw_events` and in s10b `draw_state_tree` show only the drawn states, each with its fill. Hatching and dots are drawn with `fill_square` beside `legend(..., pch=NA)` text, or another manual layout.
  - **Fig. 3 and Fig. S5:** apply the same changes in `draw_state_tree`.
- [ ] **Step 4: Run** the tests. Expected: PASS. Then run `make fig-s3 fig-s4 fig-3`, and check the overlap tests on the reported panels (`test_nothing_overlaps_in_the_reported_panels`).
- [ ] **Step 5: Commit** `git commit -m "Event trees: palette fills for pies and squares, loss marks in one colour, nothing on a pie"`.

### Task 5: The other R figures (s03, s05, s06, s07)

**Files:**
- Modify: `scripts/s03_homologs/figure_trees.R`, `scripts/s05_gene_trees/figure_tree.R`, `scripts/s06_codon_signal/figure.R`, `scripts/s07_species_tree/figure.R`
- Test: existing `tests/s0{3,5,6,7}_*/test_figure*.py`, plus `test_no_old_hex_left`

**Interfaces:**
- Consumes: `palette.R` (`sub_cols`, `ink`, `grey_mid`, `grey_light`, `STATE_FILL`, `draw_star`, `fill_square`).

- [ ] **Step 1: Recolour.**
  - s03: the ring uses `sub_cols` from `palette.R`, with RefSeq copies as `tint`. Family branches → ink, outside → `plain`. The venom-reference marker → `draw_star` in ink. The non-venom-relative triangles → ink. The defining-split diamond stays ink.
  - s05: `sub_cols` from `palette.R`. Venom tip text → ink. The white asterisk → `draw_star` in ink beside the tip.
  - s06: `class_cols` → `grey_light`, `grey_mid`, `ink`, each with its own `pch` (1, 2, 0). Lines → ink.
  - s07: tip text → ink, with a `sub_cols` chip. `sting_cols` → `STATE_FILL` squares with an ink edge.
- [ ] **Step 2: Run** `pytest tests/s03_homologs tests/s05_gene_trees tests/s06_codon_signal tests/s07_species_tree -v`. Expected: PASS. In particular, `test_labels_and_legends_touch_no_branch_and_labels_no_label` must still pass.
- [ ] **Step 3: Commit** `git commit -m "Supplementary trees: the shared palette and stars for allergens"`.

### Task 6: Redraw, words, and the paper

**Files:**
- Modify: `docs/reports/*/figures/**` (redrawn outputs), `docs/reports/*/README.md` (sentences that name a figure colour), `paper/captions/*.txt`, `paper/floats/*.tex`, `paper/figures/*.pdf`, `paper/sections/appendix.tex` (only if a caption names a colour), `tests/lib/test_palette.py` (remove the xfail)
- Test: `test_no_old_hex_left` now strict-passing; `make check`

- [ ] **Step 1:** Run `make figures` (root) and `make -C paper figures`. Then `grep -niE "purple|orange|green|blue|red diamond|navy|teal|plum|beige"` over `docs/reports/*/README.md`, `paper/captions` and `paper/sections`. Rewrite only the sentences that describe a figure's encoding, keeping the authors' wording otherwise.
- [ ] **Step 2:** Remove the `xfail` from `test_no_old_hex_left`. Run `make check`. Expected: all pass.
- [ ] **Step 3:** Run `make -C paper`. Expected: `build/main.pdf` builds. Rasterise the pages with Fig. 1, Figs. 5–7 and appendix Figs. A13–A16, and look at them.
- [ ] **Step 4: Commit** the redrawn outputs, words and paper: `git commit -m "Redraw every figure in the shared palette; captions and step reports follow"`.

### Task 7: Final review against the spec

- [ ] **Step 1:** Write a before/after legend inventory for each figure in `docs/reports/figure_palette.md` (appended by hand under the check's table). Every legend entry from before is either present or mapped to its new encoding, which gives the no-information-lost proof.
- [ ] **Step 2:** Make a greyscale render of each figure. Confirm that duplication and loss marks are told apart by shape, and the pies and squares by fill.
- [ ] **Step 3: Commit** `git commit -m "Figure palette: before/after legend inventory"`.
