# How many "broken" loci owe their stop to a splice boundary? (post hoc)

**Status.** Post hoc: noticed while reading the finished run, and committed afterwards (user decision, 23 November 2026). The first version, on the run before the corrections, counted 7 annotated copies and did not see that one of them has a real stop. It changes no rule, class, verdict or count. A locus with any in-frame stop is still *broken*, as decided before the run.

**Question.** The gene-model program can place an intron boundary a few bases off and so read a stop that the gene does not have. How many of the broken loci could be explained this way, and what would change?

**Answer** (on the corrected run).
- **Unannotated loci:** 3 of 44 broken Ag5 loci, and 0 of 12 broken PLA1 loci, have every stop within two codons of an intron boundary.
  - `GAGA-0392__gaga__L0002` and `GAGA-0392__gaga__L0007` (*Leptanilla*, Ag5) are nearly full length or full length. Without the stop each would be *intact*, a further missed copy. Both are nearest to copies of their own species and bear on no loss.
  - `GAGA-0028__gaga__L0011` (*Myrmica rubra*, Ag5) covers 28% of its query. Without the stop it would be *unresolved*, and so would the one loss it bears on, on the *Myrmica rubra* branch in one analysis (GeneRax, ASTRAL). That loss is not robust, so the robust counts stand.
- **Annotated copies:** 6 of the 21 annotated copies whose locus is called broken (4 Ag5, 2 PLA1) are of this kind. For 5 of them the coding sequence of the annotation encodes the protein exactly (the protein-or-nucleotide test), so the stop is not in the gene. The sixth, *Polyergus* PLA1 (`XP_070149425.1`), has a real stop in the genome, which NCBI corrected in the protein (the protein-or-nucleotide test).
- **Limit of the defect calls.** 21 of the 279 loci on annotated copies (8%) are called broken, so a defect does not by itself prove a pseudogene. The check covers only stops at boundaries; frameshifts and stops inside exons may be real or may be sequencing or alignment errors.

**Method.** Each broken family locus of the sample genomes, on an annotated copy or on no gene, was put in one kind: frameshift, stop inside an exon, or stop at a boundary (the centre of every stop codon within two codons of an intron boundary of the model). For the unannotated loci of the last kind, the class without the stop is *intact* if at least 80% of the query is covered, otherwise *unresolved*. The affected losses are those whose lineage holds the locus's nearest copy and where its species counts as a pseudogene.

**Script.** `scripts/s09_loss_verification/splice_stops.py`, on the run's tables and cached gene models. Run by `make splice-stops-s09`.

**Data.** [kinds.tsv](splice_stops/kinds.tsv), loci per kind; [loci.tsv](splice_stops/loci.tsv), the three loci; [losses.tsv](splice_stops/losses.tsv), the losses they would change.
