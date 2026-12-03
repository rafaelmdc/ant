# Do the coding sequences encode the gene-set proteins?

**Question.** A codon alignment is only valid if each coding sequence encodes the protein that was aligned. Do the CDS files of the download encode the 236 proteins of the gene sets of the homologue search, and how does PAL2NAL treat those that do not?

**Answer.** 231 CDS encode their protein exactly once the stop codon is removed. Four RefSeq models differ from their genomic CDS at 1 or 5 codons, and one is frameshifted against it. These are proteins NCBI corrected against the genome sequence:
- Ag5: *Nasonia vitripennis* `NP_001155154.1` (5 codons) and `XP_031786258.1` (1 codon, a stop in the genome);
- PLA1: *Polistes canadensis* `XP_014608408.1` (5 codons) and *Polyergus mexicanus* `XP_070149425.1` (1 codon, a stop in the genome);
- PLA1, frameshifted: *Polistes canadensis* `XP_014608407.1` (a CDS of 942 nt with its stop codon, for a protein of 336 residues).

PAL2NAL 14.1 rejects any protein with a residue its codon does not encode, even with `-nomismatch`. It writes the error where the alignment should be and exits with status 0. It accepts X over any codon. Following the user's decision (22 November 2026), the residues that differ were therefore given to PAL2NAL as X, and their codons were set to gaps afterwards; 7 of the 12 lie in the columns kept. The frameshifted copy was left out of the nucleotide analysis.

**Script.** `scripts/s06_codon_signal/codons.py` (`prepare` matches each protein to its CDS; `gappyout` gaps the codons that differ; `check` translates the codon alignment back and stops the run if any codon encodes a residue other than the alignment's). PAL2NAL's behaviour is pinned by `tests/s06_codon_signal/test_codons.py::test_pal2nal_with_x_over_a_mismatch_keeps_the_codon_columns`, which runs the real PAL2NAL. Run by `make s06`.

**Data.** [../tables/cds_match_ag5.tsv](../tables/cds_match_ag5.tsv) and [../tables/cds_match_pla1.tsv](../tables/cds_match_pla1.tsv): each copy, its status (`exact`, `mismatch`, `frameshift`), the codons that differ, and whether it was kept. The run checks ([run_checks.tsv](run_checks.tsv)) confirm, per family, that the codon alignment holds the kept copies, is 3 × the protein alignment's columns, and translates back to it.
