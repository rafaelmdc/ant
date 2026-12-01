# Supplementary data

These UTF-8 TSV files accompany *Losing the sting, keeping the toxin?* The PDF at the root of the submission archive contains the numbered tables in Appendix B. Open the TSVs in a spreadsheet or read them with a tab-delimited parser. Quoted cells may include punctuation and line breaks.

| File | Contents and provenance |
|---|---|
| `S1_busco.tsv` | Completeness metrics for the primary and comparison annotations, from the Step 2 BUSCO summary. |
| `S2_gaga_vs_refseq_busco.tsv` | Paired BUSCO scores from Step 2, joined to assembly comparisons from Step 1. |
| `S3_gene_set_copy_numbers.tsv` | Step 3 family copy numbers restricted to the 60 primary datasets, with one row per family and dataset. |
| `S4_annotation_loci.tsv` | Step 3 GAGA–RefSeq locus comparison for shared assemblies. |
| `S5_names_vs_homology.tsv` | All 1,028 Step 3 RefSeq protein records behind the name-based summary in the PDF. |
| `S6_alignments.tsv` | Step 4 gene-family alignment and trimming summary. |
| `S7_reconciliation_events.tsv` | Step 8 event totals and counts of branches sensitive to analysis choices. |
| `S8_trait_codes.tsv` | The 56 species-level rows used for trait coding, including evidence levels, source keys and evidence notes. |
| `S8_trait_sources.tsv` | Citations for the keys used in the S8 trait codes. |
| `S9_trait_change_branches.tsv` | Step 11 gene events on the branches where the sting or venom chemistry changed. In the pipeline's `tier` column, `called`, `favoured` and `unresolved` correspond to strongly supported, most likely and equivocal in the report. |
| `S10_loss_baseline.tsv` | Step 11 frequencies of branches carrying verified losses. `inner` and `tip` denote internal and terminal branches. |
| `S11a_formicine_copies.tsv` | Step 11 copy counts for the 11 sampled formicines. |
| `S11b_shared_losses.tsv` | Step 11 branches carrying at least one verified loss in each family. |
| `S12_flagged_truncated_members.tsv` | Step 3 gene-set members retained without a predicted signal peptide because the N-terminus is incomplete. |
| `S13_family_absences.tsv` | Step 9 whole-family absences with verdicts, candidate locus IDs and defect counts. |
| `ag5_tips.tsv`, `pla1_tips.tsv` | Step 5 protein identifiers keyed by the species and numbered copies shown in Figs. A5 and A6. |

The numbered files preserve the report-table exports. In the repository, the step outputs are under `docs/reports/`, and trait coding and sources are under `config/`.
