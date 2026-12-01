# LaTeX conversion of the report: plan

Source text: `ant pain-per-1.pdf` (Google Docs export of 1 December 2026, 46 pages, ~19.5k words).
Figures: the v2 set in `ant-report-figures/` (1 December 2026). The revision set in the
`ant-figures` worktree was reviewed and not used: only 4 of its 17 outputs exist and they
redraw the v2 figures. Its `suggestions.tsv` is used as an edit list.

Build: `make -C paper` (Tectonic). Output: `paper/build/main.pdf`.

## Template

OUP authoring template v1.2 (CTAN, November 2025), the house template of GBE, MBE and
Systematic Biology: `\documentclass[large,contemporary,namedate,webpdf]{oup-authoring-template}`.
Two columns, 178 mm text width, 9 pt; author-year citations with `oup-abbrvnat`.
Figures are 160 mm wide and span both columns (`figure*`). Goal: about half of the
46 pages.

## Phases

0. **Setup.** `paper/` with the class, `.bst`, figures copied as PDF, Makefile. Status: done.
1. **Text.** Abstract, Introduction, Methods, Results and discussion, Limitations,
   Conclusion converted from the PDF with italics kept. Headings numbered (2.1, 2.1.1).
   Results subsection titles keep the claim, without quotes. References to
   `references.bib`; fix Zmasek 2001 (extra DOI) and Albalat 2016a (no 2016b).
2. **Tables.** Table 1 (reference proteins) widened. Sampling table (appendix) becomes
   a numbered table so there is one Table 1. Table 2 (robustness) in house style.
   Supplementary Tables S1 to S11 and ASTRAL figures go in `supplement.tex`.
3. **Figures and numbering**, all by `\label`/`\ref`:

   | Paper | Folder |
   |---|---|
   | Fig. 1 | methods-1 (overview of the analysis) |
   | Fig. 2 | figure-1 (copies per species, family split, GAGA vs RefSeq) |
   | Fig. 3 | figure-2 (species trees) |
   | Fig. 4 | figure-3 (gene trees, support, roots, AU) |
   | Fig. 5 | figure-4 (saturation, protein vs nucleotide) |
   | Fig. 6 | figure-5 (duplications, losses, genome verdicts) |
   | Fig. 7 | figure-6 (reanalysis, tandem clusters) |
   | Fig. 8 | figure-7 (sting, venom, events on changed branches) |
   | Fig. 9 | methods-2 (candidate funnel), in Methods |
   | Fig. 10 | methods-3 (loss verdicts), in Methods |
   | Table | methods-4 (key resources), in Software and reproducibility |

   Captions from each folder's `caption.txt`, number updated. Clears the two "Fig. 2",
   "Figure X", "Fig. SX" and the ancestral-sting "Fig. 3" (p. 31, goes to the traits figure).
4. **Text edits** (from `notas rafael.txt` and `suggestions.tsv`; checked against the
   latest PDF, items already in it are dropped):
   1. Data retrieval dates: GAGA and RefSeq 17 November 2026; BUSCO
      `hymenoptera_odb10` (release 2024-01-08) 17 November; Pfam 39.0 19 November;
      reference proteins 5 and 19 November (from `docs/reports/s01_download/README.md`,
      `data/references/README.md`).
   2. Copy-count agreement in the 10 ants sharing an assembly: 14 of 20 counts, 26 of 41 loci.
   3. Tandem clusters: Wilcoxon signed-rank within species (13 vs 1, 4 ties, p = 0.0025)
      in Results, and the test in Methods. No pooled Fisher test.
   4. AU tests: say no multiple-testing correction was applied.
   5. FastTree 2.2.0; "see Isoform selection" to "see Representative isoform selection";
      unresolved losses "shown but not interpreted"; fill "(Table S?)" and "[repository URL]".
   6. Species-tree support: state that low gene concordance (26 of 57 branches below 50%
      gCF) makes event placement among the poneroids and at the base of Myrmicinae
      uncertain, and what protects the conclusions (ASTRAL comparison, robust-event rule).
5. **Figure items flagged in the notes.** Fig. 6b (folder figure-5, panel b): try one
   diverging panel per family (duplications right, losses left); keep the old one if
   not clearer. methods-3: review at column width. Fig. 2a labels: plain binomials.
6. **Check.** No undefined references, every figure and table cited in order, figure
   numbers match the text, page count reported.

## Status (1 December 2026)

Done: phases 0, 1, 3, 4, 5 and 6 for the main text. 26 pages, no undefined references.

- Floats are numbered in order of appearance, so the Methods figures come first:
  Fig. 1 overview, Fig. 2 candidate funnel, Fig. 3 loss verdicts, Figs. 4 to 10 the Results
  figures (folders figure-1 to figure-7). Tables: 1 sampling, 2 reference proteins,
  3 key resources, 4 robustness (A, B).
- Fig. 8b (folder figure-5) redrawn as one diverging bar per family; all tree figures print
  plain binomials. Figure scripts now live in `figure-src/` and read `docs/reports/`.
- References: Notung cited an unrelated 2016 coral paper (now Chen et al. 2000); Ward 2014
  had lost its entry (its DOI was attached to Zmasek 2001); Camargo et al. 2007 had a title
  only; Wheeler 1910 was missing; duplicate Albalat 2016a/b and Han 2013a/b merged.

- The ASTRAL figures are in Appendix A. Appendix B contains Tables S1–S13, with S11a for
  formicine copy counts, S11b for shared losses, and S12 for flagged N-terminal fragments.
  The submission archive includes all supplementary TSVs and the Ag5 and PLA1 tip lookups.

Open: confirm the meaning of the dagger symbols in the sampling table (inferred from the
counts: 13 compared, 18 not compared). The repository URL is in the text.
