# Report figures and supplementary data

The report *Losing the sting, keeping the toxin?* is in the [v1.0-submitted release](https://github.com/rafaelmdc/ant/releases/tag/v1.0-submitted), as submitted on 1 December 2026: the PDF and an archive with the complete supplementary data. Its LaTeX source is not part of this repository. This folder holds what the report was drawn and tabulated from.

| Path | Holds |
|---|---|
| `figure-src/` | The scripts that draw the report's main figures, with their [playbook](figure-src/FIGURE-PLAYBOOK.md): `methods-1` to `methods-3` are Figures 1–3, and `figure-1` to `figure-7` are Figures 4–10 |
| `figures/` | The figure PDFs as they appear in the report |
| `captions/` | The figure captions, as written by each drawing script |
| `supplement/` | The full supplementary tables S1–S13 as TSV files, and the two gene-tree protein-identifier lookups ([contents](supplement/README.md)) |

Each figure script reads the step outputs in `docs/reports/` and is run from its own folder, for example `cd figure-src/figure-5 && python draw_figure_5.py`; it writes the PDF and its caption beside itself. The appendix figures A1–A18 are the step figures in `docs/reports/*/figures/`, drawn with `make figures` from the repository root.
