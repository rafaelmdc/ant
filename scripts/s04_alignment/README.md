# s04_alignment: Gene trees (report step 6)

## Purpose

Aligns each family's gene set three ways, as the proposal's alignment asks, and checks that the conserved cysteines line up ([#15](https://github.com/rafaelmdc/ant/issues/15)). The gene-tree step builds its trees from these alignments.

## Inputs

- `results/s03_homologs/<family>/<family>.faa`: the Ag5 and PLA1 gene sets of the homologue search, one protein per gene, for the 60 sample datasets.
- `config/params.toml`: `[s04_alignment]`, and `s03_homologs.families`.

## Method

Each family's gene set was renamed to safe taxon names (`t0001`, `t0002`… in file order; `names.py`), because the gene-set names hold `-` and `.`, which NEXUS treats as punctuation. The names were restored in the copies written for reading.

The sequences were aligned with MAFFT 7.525 L-INS-i (Katoh & Standley 2013; `mafft_args`: `--localpair --maxiterate 1000`), on one thread. Two trimmed versions were made with trimAl 1.5.1 (Capella-Gutiérrez et al. 2009): `-gappyout` and `-automated1` (`trimal_modes`). For each version the step recorded the sequences, columns, sequences left without residues, gap fraction and run time.

A column of the untrimmed alignment was taken as a conserved cysteine when at least half the sequences had a residue there (`cys_min_occupancy`, 0.5) and at least `cys_min_fraction` (0.9) of those residues were cysteines. For each sequence the step listed the conserved columns where it lacked one. The check reports and removes nothing.

## Decisions

- Three alignment versions, untrimmed, `gappyout` and `automated1` — the proposal's design, so that nodes depending on trimming can be found (the gene-tree step).
- MAFFT on one thread — MAFFT's multithreaded iterative refinement need not give the same alignment twice; L-INS-i on about 130 sequences takes minutes on one thread.
- Safe taxon names — MrBayes reads NEXUS, where `-` and `.` are punctuation; the same names are used by every tool so that trees can be compared directly.
- An occupancy bar for conserved cysteines — the untrimmed alignments are about 75–80% gaps, so without it a column where a few divergent sequences share a cysteine counted as conserved (the first run, `20261120T190850Z`, found 34 such columns per family and every sequence lacking one).
- Cysteines are reported, not enforced — a sequence missing a conserved cysteine may be a fragment or a divergent copy, which the homologue search already flags; the alignment does not change the gene set.

## Outputs

- `results/s04_alignment/<family>/names.tsv`: safe name to gene-set name.
- `results/s04_alignment/<family>/{untrimmed,gappyout,automated1}.aln`: the alignments, with safe names (input of the gene-tree step).
- `results/s04_alignment/<family>/<version>.named.aln`: the same alignments with the gene-set names.
- `results/s04_alignment/alignment_summary.tsv`: one row per family and version.
- `results/s04_alignment/cysteine_columns.tsv` and `cysteines.tsv`: conserved cysteine columns, and each sequence's cysteines in them.

## Run

`make s04` (after `make s03`).

After a run, `make checks-s04` (the run in `results/`, by its `.done`) checks the outputs: every gene-set sequence in every alignment, equal row lengths, and the untrimmed alignment unchanged from the gene set. It exits 1 on any failure.
