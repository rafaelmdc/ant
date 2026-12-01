# How the ANT report figures were made

A working guide for anyone, human or agent, who needs to audit an existing figure or build a new one for the ANT report in the same way. It describes the method, not one figure. The figures themselves are listed in [`results-figure-plan.md`](results-figure-plan.md).

## 1. The three-level audit

Every figure, existing or new, is judged on three levels, in this order.

| Level | Question | What fails it |
|---|---|---|
| **1. Scientific accuracy** | Does every mark show what the data say, at the scope the text uses? | Numbers that differ from the text or the tables. Simplified trees that drop tips silently. A test whose assumptions are violated. Ties drawn as wins. Excluded data hidden. Mixed scopes (73 proteomes vs the 60-species sample). |
| **2. Visual storytelling** | Can a reader state the figure's point in one sentence before reading the caption? | No reading order. Arrows going in all directions. The main result buried among equal-weight elements. The same tree drawn several times. One argument split over two panels. Prose where a table or matrix would do. |
| **3. Typography and clarity** | Is it legible at print size and visually consistent with the other figures? | More than one typeface. More than three text sizes. Titles inside the figure. Axes without labels or units. Text collisions. Symbols that mean two things. Uneven spacing and empty corners. |

Write the audit before touching anything. Give each problem a concrete cause and a fix. A verdict like "looks unscientific" is not enough: say why (for example, rounded boxes and conversational questions, where a ruled table and real gene models would do).

## 2. Look at how strong papers do it, and open the figures

Before designing, find two or three published figures that do the same job, and look at the actual images, not the captions. Springer and Nature figure images can usually be fetched from `media.springernature.com/full/springer-static/image/art%3A<DOI>/MediaObjects/<file>_HTML.png` (find the file name in the article page). Benchmarks used so far:

| Job | Benchmark | What it taught |
|---|---|---|
| Stability of key groupings across analyses | DiscoVista (Sayyari et al. 2018), Fig. 1a | A matrix: rows are focal splits, columns are analyses, cells show support or absence |
| Rooting uncertainty, AU tests | Coleman et al. 2021 (*Science*), Fig. 1 | Collapse whole named clades; draw alternative roots as small trees |
| Alternative topologies | Shen et al. 2017 (*Nat. Ecol. Evol.*), Fig. 1 | Tiny identical schematics that differ only at the contested node |
| Gene copies across species | Koludarov et al. 2023 (*BMC Biol.*), Fig. 4 | One dot per copy, aligned to the species tree |
| Pipeline overview and filters | Sharma et al. 2018 (*Nat. Commun.*), Fig. 1; Koludarov Fig. 1 | A linear pipeline with how much each step removes |
| Why a method is needed | Emms & Kelly 2019 (*Genome Biol.*), Fig. 1 | A small conceptual schematic |

Do not follow an earlier plan just because it exists. The first plan (Codex) chose some weak precedents and designs; every figure was re-derived from the audit.

## 3. Where figures are needed: auditing a section

To decide where a section needs a figure, walk the text subsection by subsection and record, in a table:

1. the **claim** (usually the subsection heading),
2. the **key numbers** stated in the text,
3. which existing panel carries it, if any,
4. a **status**: covered, partial, or gap,
5. the **data** that would back a figure.

A subsection needs a figure when its claim rests on a comparison, a pattern across species or branches, a filtering cascade, or a decision rule written as prose. It does not need one when a single number or a short table says it (for example, gene names vs homology, or Table 2 on robustness). Rank the gaps by how much they help the reader and how much work they are. See section 2 of `results-figure-plan.md` for the Results audit, and section 7 for the Methods.

## 4. Data first: every number from the committed tables

- **Never type a number into a figure.** Every value is read from `../ant/docs/reports/<step>/tables/` (or trees and gene sets) by the figure's script.
- **Assert the text's numbers.** Each script ends its data loading with assertions such as `assert (ag5, pla1) == (128, 108)`. If the data or the text changes, the script stops instead of drawing a wrong figure.
- **Check scope.** Before plotting a count, check which set it covers (60 sampled species, 73 annotations, 10 ants with shared assemblies, robust vs all events) and that it matches the text's scope. Several real mismatches were found this way.
- **Verify method details against the source.** Software versions come from the pinned lock files in `../ant/envs/`; thresholds from `config/params.toml` and the step READMEs.
- **Report discrepancies; do not silently fix the text.** Put them in the plan or notes for the authors.

## 5. Honesty rules

- **Reduced trees collapse whole clades and show their copy counts.** Keep every branch on the path to a named copy; never drop tips silently. (The first Ag5 panel kept 11 of 128 copies, which made *Nasonia* look like the sister of Sol i 3.)
- **Every rooted tree shows what roots it.** Draw the outgroup, or for a subtree its sister group collapsed with a count; otherwise the root carries no information. If the outgroups were excluded from an analysis (for example the trait reconstruction), still draw them, dashed, and say what was not scored for them.
- **Show the data a filter excluded.** For example, Fig. 4a plots the pairs too saturated for a corrected distance in their own strip, instead of omitting them.
- **Draw ties as ties.** Use zero-based axes for counts, and say so when a decision rests on a pre-set rule rather than a real difference (the Ag5 nucleotide choice).
- **Statistics only where they are valid.** Compared proportions get 95% Wilson intervals. A test needs independent units: the pooled Fisher's test on gene copies was dropped as pseudoreplication and replaced by a within-species paired Wilcoxon test. Where the Results call a comparison descriptive (sting changes vs Ag5 losses), add intervals but no test.
- **Primary verdicts are labelled as primary,** and known doubtful cases (the *Tetraponera* loss) are named in the caption.
- **Post-hoc choices** stay marked as post hoc (open symbols for post-hoc AU tests).

## 6. House style

All figures import [`shared/figstyle.py`](shared/figstyle.py):

| Element | Rule |
|---|---|
| Size | 160 mm wide (report text width); height sized to the content |
| Typeface | Liberation Sans only (metric-compatible with Arial), embedded as TrueType; real italics, never mathtext italics for whole species names |
| Text sizes | 8.5 pt bold lower-case panel letters; 6.5 pt labels; 5.5 pt secondary; nothing smaller than 4.5 pt |
| Titles | None inside the figure; the panel's message is the first sentence of its caption |
| Colour | Greys and navy (`RAMP`/`NAVY`) for support and agreement. The event and sting comparison figures use teal for duplications and plum for losses, with shapes, signs or fill distinguishing the marks in grayscale. Red (`ACCENT`) identifies venom-allergen proteins and their species. Sting states use their own ordinal palette. |
| Encodings | One meaning per symbol within a figure. Absent = pale cell with a dash; empty halves = open outline; dashed branch = lineage without a copy, or support not estimated |
| Layout | One grid per figure: panels share left and right edges; legends and last lines share baselines across columns; no empty corners |
| Tables in figures | Ruled (thick top and bottom rules, light separators), not boxes |

Helpers in `figstyle.py`:
- `Canvas`: draw in millimetres
- `species()`: italicise binomials, keep "sp.", "cf." and similar upright
- `wilson()`: 95% Wilson interval
- `p_text()`: format p-values
- `export()`: writes PDF, SVG, 600-dpi PNG, an A4 proof with the caption, and `caption.txt`

Check colours with the dataviz palette validator (colour-vision deficiency separation and contrast) before using a new one. Symbols missing from Liberation Sans, such as ✓ and ◆, must be drawn, not typed.

## 7. Building a figure, step by step

1. **Audit** (section 1), and write down the one-sentence message.
2. **Benchmark** (section 2): pick the display form from a published example that does the same job.
3. **Data layer:** load the tables, compute everything, and assert the text's numbers.
4. **Draw** with `figstyle`. Copy the structure of an existing script (`figure-N/draw_figure_N.py`, `methods-N/draw_methods_N.py`).
5. **Render and look at it.** Rasterise with `pdftoppm -r 200`, crop the busy areas, and check for collisions, overflow past the right edge, uneven spacing, labels covering data, and arrows crossing. Iterate until clean; nearly every figure needed three to six passes.
6. **Check the outputs.** `pdffonts` must show only Liberation Sans faces. Look at the A4 proof with its caption, and if it relies on colour, a greyscale render.
7. **Write the caption** from the data (numbers interpolated, not typed). It defines every encoding and states every caveat.
8. **Record it** in `results-figure-plan.md`: what it shows, what it replaces, and any text changes it requires.

## 8. Pitfalls already met (check for these)

- **Rerooting moves node labels.** Biopython's `root_with_outgroup` re-attaches support labels to the wrong branches. Read supports from the tree as stored, keyed by the bipartition, and reroot only for drawing.
- **Mathtext spacing.** `$\mathit{M.\ pharaonis}$` renders with a wide gap; use `style='italic'` for wholly italic text.
- **Missing glyphs** (✓, ◆) render blank in Liberation Sans; draw them as shapes.
- **Canvas text sits under inset axes.** Labels drawn on the base canvas are hidden by separate scatter axes; draw them inside the axes or outside their area.
- **Captions are built before the figure is drawn** in `export()`, so any statistic used in a caption must be computed at load time.
- **Fixed constants drift.** When one panel is aligned to another (legend baselines, panel heights), compute the position or assert it, so a later edit cannot silently misalign it.
- **Labels over the tree.** Never put callouts over branches; an evolutionary biologist will want every branch visible. Use margins, bands and legend lines.

## 9. Files and commands

```
figure-1 … figure-7/draw_figure_N.py   Results figures (folder order = proposed report order)
methods-1 … methods-3/draw_methods_N.py   Methods figures (methods-1 proposed as Fig. 1)
methods-4/make_methods_4.py               key-resources table (TSV, Markdown, PDF preview)
shared/figstyle.py                        house style and helpers
results-figure-plan.md                    figure index, coverage audit, gaps, text changes
archive/codex-drafts/                     superseded first drafts
```

Run any script from its own folder, for example `cd figure-5/v2 && python3 draw_figure_5.py`. Requirements: Python 3 with Biopython, Matplotlib and SciPy; the sibling `../ant` repository; Liberation Sans installed.
