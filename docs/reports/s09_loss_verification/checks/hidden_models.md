# Do broken or incomplete loci hide models that read as whole? (post hoc)

**Status.** Post hoc: the final review found it after the first results had been read, and the check was added then (user decision, 24 November 2026). It changes no rule, class, verdict or count.

**Question.** The best-scoring gene model stands for a locus, as decided before the run. Where that model has a defect or is incomplete, do other models read the same place as a whole gene, and would an intact copy there contradict a loss?

**Answer.**
- **13 unannotated loci** of the sample genomes (9 Ag5, 4 PLA1) hide at least one intact model.
- **Two robust PLA1 losses would be refuted** if the hidden model were right. Both are already unresolved under the rules, so no supported loss changes.
  - *Trachymyrmex cornetzi* to *Acromyrmex* (one of its two losses, in all four analyses): hidden models in *Acromyrmex* (`GAGA-0014__gaga__L0012`), *T. septentrionalis* (`NCBI-0016__gaga__L0005`) and *T. cornetzi* (`NCBI-0017__gaga__L0008`). The *Acromyrmex* one is family by the rules as written, and RefSeq annotates a gene there (GeneID:105151546). The GAGA/RefSeq comparison leaves that gene unresolved, since its locus is undetermined and broken.
  - *Cyphomyrmex costatus* (one of its two losses, in all four analyses): `NCBI-0006__gaga__L0001`.
- **The two *Trachymyrmex* loci and the *Cyphomyrmex* locus are undetermined by the rules** because their best hit is `Tzet_g01932_i1`, an isoform that the homologue search left out as not secreted, of a gene whose other isoform is a member. Taking every isoform of an accepted gene as a member makes them family (`call_by_gene`).
- **One Ag5 loss that is not robust** (*Probolomyrmex*, one analysis) would also be refuted.

**Reading.** A protein can be aligned around real damage, so a hidden intact model is not proof of a working gene. In the *Trachymyrmex* and *Cyphomyrmex* loci the best-scoring model has one to three frameshifts. These losses are best read as probably not losses, and are reported as unresolved.

**Method.** For every unannotated locus of the sample genomes that is not intact, and is family or undetermined, the hidden models share at least 30% of the shorter coding sequence with it, have no frameshift or in-frame stop, cover at least 80% of their query and lie on no annotated gene. The best-scoring one was compared by BLASTp with the same proteins as the loci of the run. An intact copy of its nearest lineage was then put in the place of the species' status in every loss of that lineage.

**Script.** `scripts/s09_loss_verification/hidden_models.py`, through `hidden_models.sh`. Run by `make hidden-models-s09`.

**Data.** [models.tsv](hidden_models/models.tsv), the loci and their best hidden model; [losses.tsv](hidden_models/losses.tsv), the losses an intact copy there would refute, per analysis.
