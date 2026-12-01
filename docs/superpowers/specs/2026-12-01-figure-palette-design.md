# One palette for every figure, and a robustness box in the methods overview

Date: 2026-12-01. Branch: `paper` (Rafa's LaTeX report).

## Intent

The report's figures come from two separate code bases that disagree about colour:

- **Main figures** (`paper/figure-src/`, Python, Rafa's v2 set): mostly greys and a navy ramp; duplication teal, loss plum, allergens red; sting states grey / amber / rust.
- **Supplementary figures** (the appendix pages taken from `docs/reports/`, drawn by the pipeline's R scripts in `scripts/`): subfamily colours (Dark2-like); duplication purple, loss orange; sting green / orange / red; venom chemistry in Okabe–Ito.

A reader moving between the two sets meets one meaning in two colours (duplication is teal in one set and purple in the other), and one colour used for two meanings (orange is loss in one place and the alkaloid state in another). The goals are:

1. **One meaning, one colour, across the whole paper.** A colour never stands for two things, and a thing never appears in two colours.
2. **Livelier figures.** Subfamilies and evolutionary events are in colour.
3. **Fully colourblind-safe.** This is checked with the dataviz palette validator, not judged by eye, and every colour also has a second encoding (shape, fill or position).
4. **More rigour in the methods overview (Fig. 1).** The navy "all agree" / "lowest count" tags are replaced by one robustness box that states the criterion.

The user leans towards the supplementary palette and also likes parts of Rafa's. The merge aims for cohesion.

## Non-goals and anti-goals

- **Non-goal:** any change other than colour, the encodings that go with colour, and the Fig. 1 box. The layout, data, panels, captions' content and typeface stay as they are.
- **Anti-goal:** losing information. Every distinction a reader can make today must still be possible after the change. If removing a colour would merge two categories, they are separated by shape, fill or a label instead.
- **Anti-goal:** a palette that passes on screen but fails for colourblind readers or in greyscale print.

## Constraints

- House style (`paper/figure-src/FIGURE-PLAYBOOK.md` §6): Liberation Sans, sizes, one meaning per symbol within a figure, no empty corners. Figure-style memory: no empty space, columns end level.
- The dataviz validator (`validate_palette.js`) with `--pairs all`, light mode, white surface. Target: CVD ΔE ≥ 8, normal-vision ΔE ≥ 15, lightness and chroma within band.
- About 16 things currently carry colour (6 subfamilies, duplication, loss, 3 sting states, 4 venom chemistries, allergen references). At most about 8 colours stay distinguishable for colourblind readers (searched: 8 colours pass with ΔE 10.0, while 10 colours reach only 7.9).
- The supplementary figures are drawn by the pipeline scripts, so recolouring them means editing `scripts/lib/*.R` and the step `figure.R` scripts and redrawing the `docs/reports/*/figures/` outputs that the appendix includes.
- Repo rules: every check becomes a committed script with a make target; stage new files before `make check`.

## Approaches considered (for the palette)

| | What gets hue | Colourblind margin | Verdict |
|---|---|---|---|
| **A. 8 colours** | 6 subfamilies + duplication + loss. Sting states and venom chemistry in black/greys, told apart by fill and shape | closest pair ΔE 10.0 (passes) | **Chosen by the user** |
| B. 10 colours | A + one colour for sting marks and one for venom marks | ΔE 7.9 (below target; safe only with shapes) | Rejected: fails the "fully colourblind-safe" goal |
| C. Events and traits in colour, subfamilies neutral | duplication, loss, sting, chemistry | passes | Dropped: the user wants subfamily colour, and the s1 ring would lose information |

For the methods box, two placements were shown: in the flow in the empty bottom row (chosen) and a full-width band at the end (rejected, because it makes the figure taller and leaves the empty corner).

## The palette (decided)

All values come from the validator search; the set passes every check (CVD ΔE 10.0 deutan, Formicinae ↔ Ponerinae; normal ΔE 17.9; tritan 8.4).

| Meaning | Colour | Second encoding |
|---|---|---|
| Formicinae | `#dc61b4` pink | chip / ring segment / band, plus a label or legend |
| Myrmicinae | `#c9a64a` gold | as above |
| Ponerinae | `#1f9175` green | as above |
| Dolichoderinae | `#885af5` purple | as above |
| Dorylinae | `#83461b` brown | as above |
| Pseudomyrmecinae | `#0eb0fd` sky | as above |
| other ant subfamilies | neutral grey `#bdbdbd` | as above |
| outgroups (not ants) | dark grey `#555555` | as above |
| **Duplication** | `#114fba` blue | square mark |
| **Loss** | `#db551d` vermilion | circle mark; open circle = unresolved / not supported by the genome |

Rules that come with it:

- **Each hue above is used for that meaning only, everywhere.** No other element in any figure may use blue, vermilion or a subfamily hue.
- **Text stays in ink** (`INK`, `MUTED`). Gold and sky are below 3:1 contrast on white, so subfamily colour goes on chips, ring segments, bands or branch colour, never on text. (The supplementary species labels are coloured text today; they become ink labels with a subfamily chip.)
- **Shades of a meaning's hue** keep the same meaning: a pale tint of a subfamily colour can be its background band (for example the Formicinae shading in Figs. 5 and 7, currently beige `#f0ece6`), and a lighter tint of the duplication blue can mark a subtype of duplication (for example "on an internal branch" in Fig. 5b), always with a legend entry.
- **Everything else is neutral** (ink, greys, white), told apart by fill and shape:
  - Sting states: functional = ink, reduced = grey, lost = white/open (squares, pies; see decision 2). Where branches are coloured by sting state (Fig. 7, Fig. S6), they use grey steps at about the same width: functional ink, reduced mid-grey (about `#8a8a8a`), lost light grey (about `#c8c8c8`). Chosen by the user (option A, `sting-branches.html`). A double-line "lost" style was rejected. Dashes are not used, because dashed means a lineage without a copy.
  - Venom chemistry: ● protein, ▲ formic acid, ◆ alkaloid, × non-venom defence, in ink.
  - Allergen references (currently red diamonds): a black star, drawn as a shape, because ◆ already means alkaloid.
  - Support / agreement ramp (currently navy `RAMP`): a grey ramp, so that blue means duplication only.
  - Ag5 vs PLA1 where a figure contrasts the two families (Fig. 6, methods-2 bars; currently navy vs grey): ink vs mid-grey.
  - GAGA vs RefSeq glyphs and other two-way contrasts that are neither events nor subfamilies: ink vs grey, or filled vs open.
  - The s1 family-delimitation ring keeps subfamily colours. Its "in the family" branches (blue now) become ink and "outside" grey; the non-venom-relative triangles (orange now) become ink triangles.
- Where a figure today shows **duplications vs losses** in other colours (for example the navy / pale-blue bars in Fig. 4b), they switch to the duplication blue and loss vermilion.
- The palette lives in one place per code base, kept identical: `paper/figure-src/shared/figstyle.py` (constants) and an R equivalent in `scripts/lib/` (replacing the per-script colour vectors in `figure_layout.R`, `event_tree.R`, `s03_homologs/figure_trees.R`, `s05_gene_trees/figure_tree.R`, `s06_codon_signal/figure.R`, `s07_species_tree/figure.R`). A check asserts the two files hold the same values.

## Decisions after the builder check (2026-12-01)

Decided by the user:

1. **Symbols: one meaning per symbol across the paper, where a reader could confuse them, without going overboard.** The aim is clarity for the reader, not a full re-design of shapes. Fix the collisions that share a figure or invite confusion:
   - duplication goes back to a **triangle** (as in the R figures today), so the square stays the coded tip state;
   - the venom ● protein must not be read as the loss circle (they share Figs. A15–A16; size and fill against the vermilion loss circle, plus the legend);
   - "loss refuted" × and non-venom ×: give refuted its own mark if both appear in one figure;
   - Fig. 6's filled / open circles (main run vs rerun) stay as they are; they become blue / vermilion only where the row is duplications / losses.
   Leave shapes alone where nothing is confusable.
2. **Stochastic-map pies (Figs. S6, S7 = A13–A16, also fig_3 / fig_s5):** no colour in the wedges.
   - Venom chemistry: protein = solid ink, alkaloid = mid-grey, formic acid = diagonal hatching, non-venom defence = dots.
   - Sting: functional = ink, reduced = grey, lost = white.
   - Tip squares keep white for "unknown"; the same fills are used for the tip squares and in the legends. (Mockup: `pies.html`.)
3. **Evidence level vs state (Fig. 7 and anywhere else that uses filled vs outlined for evidence):** state is carried by fill; evidence moves to size. A full-size mark means coded at species level; a smaller mark means coded from a congener or the subfamily. Venom symbols follow the same rule. "Not strongly supported" chips keep their own marker, which the builder picks so that it doesn't use fill.
4. **No mark overlaps a pie.** In the R event trees, duplication triangles (and any event mark) currently sit on top of the node pies (visible in Fig. S7a near the base of Myrmicinae). Place event marks on the branch away from the pie, and offset count labels. This applies to every event tree with pies, and is checked by looking at the render.

Builder calls (mine, from the check):

- **Loss marks in R figures:** "inferred, not yet checked" (Figs. A5–A8) and "unresolved" (A9–A12) both use the open vermilion circle. They never share a figure, and each legend names its kind. The unresolved blue goes, because blue is duplication only. "Supported" = filled vermilion.
- **Scope:** also `scripts/s10b_ancestral_states/figure.R` and the s08 / s09 figure drivers. fig_3 and fig_s5 are recoloured too, for consistency with the step reports. Only the figure stages are rerun, and the redrawn `docs/reports/*/figures` outputs are committed.
- **Formicinae band in Figs. 5 and 7:** a pale tint of the Formicinae pink replaces the beige. The existing "Formicinae" label stays, so no new legend is needed.

## Fig. 1 (methods overview): the robustness box (decided)

Mockup approved on 2026-12-01 (`.superpowers/brainstorm/.../methods-arrows-v2.html`).

- **Remove** the four navy tags (steps 6, 8, 9, 12) and the tag line of the key.
- **Add one unnumbered box**, "Robustness", in the empty bottom row across columns 2–4, beside step 4 and level with it at the top. It has a solid ink outline on white, so it reads as a check, not a step. The Methods keep twelve steps.
- **Heading:** "Robustness: a result is kept only if every alternative analysis recovers it".
- **A small ruled table** with columns result | criterion | Ag5 | PLA1:
  - gene-tree nodes (6) | recovered by ML, Bayesian and NJ trees | 40/125 | 53/105
  - events (8) | inferred by both methods, on both species trees, under every root | ■48 ●31 | ■24 ●19 (blue square / vermilion circle)
  - losses (9) | supported by the genome in every analysis | 25/31 | 10/19
  - conclusions (12) | hold under every method choice | 5 of 8 (spanning both columns)
- **All existing arrows stay** (down each column, and across the column tops). New arrows run into the box from the bottom of step 7, from step 9 (one long arrow through the empty cell below it) and from step 12.
- **Step texts change** so that a number is not shown twice: 6 → "ML, Bayesian and NJ trees"; 8 → "Notung and GeneRax, every root"; 9 → "genome searched at each loss"; 12 → "8 conclusions tested". Their "uses" lines stay.
- **The key** becomes one line: "Two numbers: Ag5 / PLA1. ■ duplications, ● losses. "uses": …".
- **All numbers** keep coming from the step tables through `numbers()`, with the existing asserts.
- **The caption** is rewritten to describe the box instead of "tags", keeping all four definitions.

## Verification

- A committed palette check (script + make target) that runs the validator on the palette with `--pairs all` and fails on any FAIL, and asserts that the Python and R palette files match.
- Every redrawn figure: render it and look at it (playbook §7.5), run `pdffonts`, and check a greyscale render.
- A before/after inventory per figure: every legend entry that existed before still exists, so no information is lost.
- `make -C paper` builds with tectonic.

## Left to the builder

- Exact grey steps for the support ramp and the sting / chemistry pies, chosen to pass `--ordinal` validation.
- How each figure's legend is reworded to the new encodings, within the existing layout.
- How the redrawn supplementary PDFs reach the paper (the appendix reads them from `docs/reports/`).
