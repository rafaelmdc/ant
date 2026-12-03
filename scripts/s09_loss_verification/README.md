# s09_loss_verification: Genome checks (report step 9)

## Purpose
Checks every loss inferred in reconciliation against the genomes, settles the disagreements between the GAGA and RefSeq annotations, and maps the gene copies (the proposal's genome check, [#27](https://github.com/rafaelmdc/ant/issues/27)).

## Inputs
- The download: the raw genomes, annotations and proteins, verified against `data/checksums/raw.sha256`.
- The homologue search: the gene sets, `candidates.tsv`, `annotation_comparison.tsv`, `locus_comparison.tsv`, `copy_number.tsv`, `step9_queue.tsv`, and the anchors.
- The protein-or-nucleotide test: the all-nucleotide gene trees. The species trees: the rooted species trees. Reconciliation: the gene trees, `events.tsv`, `branches.tsv`, `robust.tsv`.

## Method
**Search.** The 60 sample genomes, and the RefSeq assemblies of the three comparison ants whose assembly is not GAGA's, were searched with the 236 gene-set proteins: tblastn (BLAST+ 2.17.0, E ≤ `s03_homologs.blastp_evalue`), hits joined into regions (`region_gap`, `region_flank`), and miniprot 0.18 on the regions (`miniprot_args`). A model with two or more separate whole models inside it (each at least `min_coverage` of its query) was set aside, so that neighbouring genes were separate loci (`merged_models.tsv`). Models sharing at least `locus_overlap` of the shorter coding sequence on one strand were one locus, the best-scoring kept (`loci9.py`). One cache entry per genome.

**Loci.** A locus's coding sequence was compared with the annotated genes (`classify.py`), its protein with the members and with the homologue search's rejected candidates and anchors (BLASTp, E ≤ `family_evalue`), and its completeness and defects with `min_coverage`, `edge_bp` and `gap_run`.

**Losses.** Reconciliation's losses were placed again on each gene tree (`lineages.py`), with the copies sister to each lost one; their numbers had to match reconciliation's on every branch. The genomes' loci then gave each loss a verdict (`verdicts.py`).

**Other evidence.** Each GAGA/RefSeq disagreement and each item of the homologue search's queue got a verdict from the loci at it (`comparison.py`). In the sensitivity control, every annotated copy had to be found by queries of other species, in both searches: a model counted only if its query and the hits that opened its region were another species' (`controls.py`, `min_sensitivity`). Copies with at most `cluster_max_genes` annotated genes between neighbours on a scaffold were a cluster (`positions.py`).

**Triggered rerun.** The intact missed copies of the sample genomes (`missed_copies.tsv`, `sample` yes), with the coding sequence of their gene model, were added to the gene sets, and the alignment, the protein-or-nucleotide test's codon alignment and all-nucleotide tree, and reconciliation were run once on the result, with those steps' own commands and parameters (`rerun.sh`, `rerun.py`). Reconciliation's `run.sh` ran unchanged, in a folder that is this repository except for the trees of the protein-or-nucleotide test. Each copy is named `<dataset>__genome__<scaffold>_<start>`, and had to be in every alignment and tree.

**Post hoc checks.** `splice_stops.py` sorted the broken loci by whether every in-frame stop lay within two codons of an intron boundary. `hidden_models.py` looked, at each unannotated locus that is broken or incomplete, for intact models sharing its place and lying on no annotated gene, and listed their number, the best-scoring one and the losses it would contradict. Neither changes a class or a verdict.

## Decisions
The rules and their reasons are in the [decision record](../../docs/decision-record.md#genome-check-rules-report-step-9-pipeline-s09). Also:

- Regions are extracted and searched with miniprot, not the whole genomes — miniprot reports only its best locus per query by default, and every locus is wanted.
- The genome of an annotation's absence is searched in GAGA's when the assembly is shared — the same sequence.
- A model over two genes is set aside rather than split — the models of the two genes then stand for their own loci; every one is listed.

## Outputs
In `results/s09_loss_verification/`:

- `loci.tsv`: every locus, with its annotation, family call, class and nearest copies.
- `losses.tsv`: per analysis and loss, the verdict and the status of each species below the branch; `branch_verdicts.tsv` per branch; `surviving.tsv` per analysis.
- `absences.tsv` (Table 1): per species without a copy, the class of the absence and BUSCO completeness.
- `missed_copies.tsv`: intact copies no annotation has.
- `merged_models.tsv`: the models set aside because several whole genes lie inside them.
- `comparison.tsv`, `queue.tsv`: verdicts on the GAGA/RefSeq disagreements and on the homologue search's queue.
- `sensitivity.tsv`, `sensitivity_rates.tsv`: the control.
- `positions.tsv`, `clusters.tsv`: gene positions and tandem clusters.

## Run
`make s09`, then `make checks-s09`, `make summary-s09` and `make fig-s4`. `make rerun-s09` adds the intact missed copies to the gene sets and runs the trees and reconciliation again (`rerun.sh`, `rerun.py`; results in `results/s09_loss_verification_rerun/`). Post hoc checks: `make splice-stops-s09` ([broken loci and splice boundaries](../../docs/reports/s09_loss_verification/checks/splice_stops.md)) and `make hidden-models-s09` ([intact models hidden behind a locus](../../docs/reports/s09_loss_verification/checks/hidden_models.md)).
