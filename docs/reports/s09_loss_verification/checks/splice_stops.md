# How many "broken" loci owe their stop to a splice boundary? (post hoc)

**Status.** Post hoc: noticed while reading the finished run, and committed afterwards (user decision, 23 November 2026). It changes no rule, class, verdict or count. A locus with any in-frame stop is still *broken*, as decided before the run.

**Question.** The gene-model program can place an intron boundary a few bases off and so read a stop that the gene does not have. How many of the broken loci could be explained this way, and what would change?

**Answer.**
- **Unannotated loci:** 2 of 42 broken Ag5 loci, and 0 of 11 broken PLA1 loci, have every stop within two codons of an intron boundary.
  - `GAGA-0392__gaga__L0002` (*Leptanilla*, Ag5) is full length. Without the stop it would be *intact*, a fourth missed copy. It is nearest to a copy of its own species and bears on no loss.
  - `GAGA-0028__gaga__L0010` (*Myrmica rubra*, Ag5) covers 28% of its query. Without the stop it would be *unresolved*, and so would the one loss it bears on, on the *Myrmica rubra* branch in one analysis (GeneRax, ASTRAL). That loss is not robust, so the 29 of 31 verified robust losses stand.
- **Annotated copies:** 7 of the 25 annotated copies whose locus is called broken (5 Ag5, 2 PLA1) are of this kind. One was looked at: the annotated protein of *Leptanilla* `Lesp_g00053` reads straight through the position.
- **Limit of the defect calls.** 25 of the 269 loci on annotated copies (9%) are called broken, so a defect does not by itself prove a pseudogene. The check covers only stops at boundaries; frameshifts and stops inside exons may be real or may be sequencing or alignment errors.

**Method.** Each broken family locus of the sample genomes, on an annotated copy or on no gene, was put in one kind: frameshift, stop inside an exon, or stop at a boundary (the centre of every stop codon within two codons of an intron boundary of the model). For the unannotated loci of the last kind, the class without the stop is *intact* if at least 80% of the query is covered, otherwise *unresolved*. The affected losses are those whose lineage holds the locus's nearest copy and where its species counts as a pseudogene.

**Script.** `scripts/s09_loss_verification/splice_stops.py`, on the run's tables and cached gene models. Run by `make splice-stops-s09`.

**Data.** [kinds.tsv](splice_stops/kinds.tsv), loci per kind; [loci.tsv](splice_stops/loci.tsv), the two loci; [losses.tsv](splice_stops/losses.tsv), the losses they would change.
