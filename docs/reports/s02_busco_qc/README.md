# Annotation quality (report step 2): BUSCO completeness of the 73 proteomes

Pipeline step `s02_busco_qc` · In the report: Tables S1, S2 · [Guide and glossary](../../README.md#glossary)

Produced by four runs of `s02_busco_qc`, all from a clean working tree:

- `20261118T011023Z` (commit `d8b3eaa`) finished and cached 4 BUSCO jobs, then stopped when the session that started it ended, so it has no finish record.
- `20261118T040827Z` (commit `d8b3eaa`) reused those 4 and ran the other 69, from 04:08 to 19:56 UTC on 18 November 2026.
- `20261118T200024Z` (commit `49d03ea`) took all 73 BUSCO results from the cache and added the comparison tables.
- `20261118T201132Z` (commit `4d26493`) again took all 73 BUSCO results from the cache. It declares the kept BUSCO files through a checksum manifest, so its record is under 3 KB. The tables here are from this run and are byte-identical to the previous run's.

The records of `040827Z` and `200024Z` listed the checksum of every kept file and were 85 MB each, too large to commit; they were deleted on 19 November 2026. The committed records are `011023Z` and `201132Z`. The BUSCO results are reused from the cache only when every input that affects them matches, so `201132Z` stands for the results of all four runs.

Method and decisions: [s02 README](../../../scripts/s02_busco_qc/README.md).

## Summary

- **Method.** BUSCO 6.1.0 in protein mode against `hymenoptera_odb10` on all 73 proteomes, each reduced to one protein per gene.
- **Completeness** ranged from 80.7% to 99.5%. Two datasets are below the 90% flag, both Proceratiinae: *Proceratium* cf. *bruelheidei* (83.0%) and *Probolomyrmex* sp. (80.7%). The other 58 sample datasets are at 91.7% or above.
- **Annotation method.** In the ten ants that share an assembly, RefSeq and GAGA differ by −0.1 to +0.8 points. *P. barbatus*, with a different assembly, differs by +4.5.
- **Published values** are reproduced within 0.5 points for 43 of 50 GAGA datasets. NCBI's are reproduced within 0.1 points where NCBI used BUSCO 4.x; where it used 5.7.1, they are 0.5–0.6 points lower than here.
- The single-copy BUSCO sequences are kept for the species tree (the species-tree step).

## Methods

The 73 proteomes from the download were used: the 50 GAGA and 10 RefSeq datasets of the sample (56 ants, 4 outgroups), and the RefSeq annotations of the 13 ants that GAGA also annotated. All raw files were first verified against `data/checksums/raw.sha256`.

Each proteome was reduced to one protein per gene, the longest; when two were equally long, the first in the file was kept. Proteins were assigned to genes as follows:

- **GAGA:** through the `Parent` of their mRNA in the GFF.
- **RefSeq:** through the `gene` and `protein_id` fields of the CDS headers.
- **No assignment:** the protein was treated as its own gene.

BUSCO 6.1.0 was run in protein mode against `hymenoptera_odb10` (release 2024-01-08, 5,991 genes), offline, with 8 threads. Gene set and versions:

- The gene set was downloaded by the download and pinned by checksum.
- The BUSCO environment is pinned by its lock file.
- The same BUSCO version and gene set were used for all 73 proteomes.

Each result was compared with its published protein BUSCO value, and the difference is this step's complete % minus the published one:

- **GAGA datasets:** the GAGA study's genome-quality table, which does not record the BUSCO version.
- **RefSeq datasets:** NCBI's annotation report, which records the version: BUSCO 4.0.2, 4.1.4 or 5.7.1.

Datasets below 90% complete were flagged. All code ran in `ant-py` (Python 3.13, standard library) and `ant-busco`.

## Results

**Isoform selection.**

| Source | Datasets | Protein models | Genes kept | Proteins with no gene |
| --- | ---: | ---: | ---: | ---: |
| GAGA | 50 | 16,799–53,952 | 11,126–15,628 | 3–52 per dataset |
| RefSeq | 23 | 19,297–34,173 | 9,876–15,668 | 13 in one dataset (*Ooceraea biroi*), 0 in the rest |

**Completeness.** Complete BUSCOs ranged from 80.7% to 99.5%. Two datasets are below 90%, both Proceratiinae, as expected from GAGA's own figures:

| Dataset | Species | Complete | Fragmented | Missing | Published |
| --- | --- | ---: | ---: | ---: | ---: |
| GAGA-0537 | *Proceratium* cf. *bruelheidei* | 83.0% | 7.5% | 9.5% | 83.3% |
| GAGA-0580 | *Probolomyrmex* sp. | 80.7% | 8.7% | 10.6% | 80.7% |

The other 58 sample datasets are at 91.7% or above. The lowest of them:

| Dataset | Species | Complete | Note |
| --- | --- | ---: | --- |
| GAGA-0234 | *Typhlomyrmex rogenhoferi* | 91.7% | |
| NCBI-0003 | *Atta cephalotes* | 93.4% | |
| GAGA-0392 | *Leptanilla* sp. | 93.6% | |
| GCF_003070985.1 | *Temnothorax curvispinosus* | 94.4% | RefSeq; 6.0% duplicated, the highest in the sample |
| NCBI-0012 | *Pogonomyrmex barbatus* | 95.0% | |
| GCF_009193385.2 | *Nasonia vitripennis* | 95.4% | outgroup |

Duplicated BUSCOs are 0.1–3.0% in all other datasets.

**GAGA vs RefSeq (13 ants).** RefSeq minus GAGA complete %:

| Species | GAGA | RefSeq | Difference | Same assembly (s01) |
| --- | ---: | ---: | ---: | --- |
| *Dinoponera quadriceps* | 98.1 | 98.4 | +0.3 | yes |
| *Harpegnathos saltator* | 98.9 | 99.2 | +0.3 | yes |
| *Odontomachus brunneus* | 98.9 | 98.9 | 0.0 | yes |
| *Ooceraea biroi* | 98.6 | 98.5 | −0.1 | yes |
| *Camponotus floridanus* | 99.3 | 99.3 | 0.0 | yes |
| *Formica exsecta* | 97.2 | 97.5 | +0.3 | yes |
| *Nylanderia fulva* | 98.5 | 99.0 | +0.5 | yes (98.7% of bp) |
| *Monomorium pharaonis* | 98.3 | 99.1 | +0.8 | yes (93.6% of bp) |
| *Wasmannia auropunctata* | 97.7 | 98.4 | +0.7 | yes |
| *Acromyrmex echinatior* | 99.2 | 99.4 | +0.2 | yes |
| *Linepithema humile* | 98.4 | 99.1 | +0.7 | no |
| *Solenopsis invicta* | 99.1 | 99.1 | 0.0 | no; duplicated 2.7% GAGA vs 0.8% RefSeq |
| *Pogonomyrmex barbatus* | 95.0 | 99.5 | +4.5 | no; fragmented 3.0% vs 0.2% |

**Agreement with published values.**

| Published by | BUSCO version | Datasets | Mean difference | Range | Within 0.5 points |
| --- | --- | ---: | ---: | --- | ---: |
| GAGA study table | not recorded | 50 | +0.32 | −0.3 to +1.0 | 43 |
| NCBI | 4.0.2 | 12 | 0.00 | −0.1 to +0.1 | 12 |
| NCBI | 4.1.4 | 2 | 0.00 | 0.0 to 0.0 | 2 |
| NCBI | 5.7.1 | 9 | +0.56 | +0.5 to +0.6 | 4 |

The seven GAGA datasets more than 0.5 points away are all higher here: *O. brunneus* and *S. invicta* (+1.0), *Megaponera analis* and *Atta colombica* (+0.7), and *Acromyrmex echinatior*, *Trachymyrmex septentrionalis* and *Temnothorax longispinosus* (+0.6).

## Interpretation

- **Flagged species.** For *Proceratium* (GAGA-0537) and *Probolomyrmex* (GAGA-0580), about 10% of conserved single-copy genes are missing and 8% fragmented. Under the rule of the BUSCO check, an Ag5 or PLA1 absence in either species is unreliable until the genome search in the genome check ([#27](https://github.com/rafaelmdc/ant/issues/27)) confirms it. Both stay in the sample. *Outcome ([the homologue search](../s03_homologs/README.md)):* each has two Ag5 copies and one PLA1 copy, so neither lacks a family. They are the only two sampled Proceratiinae, and the one robust PLA1 loss on that branch ([the genome check](../s09_loss_verification/README.md): supported by both genomes) rests on them alone.
- **The rest of the sample.** Completeness of 91.7% or more supports treating absences as informative. The lowest, *Typhlomyrmex*, *Atta cephalotes* and *Leptanilla*, are above the threshold, but absences in them deserve a check in the genome check before they carry an argument. *Outcome ([the homologue search](../s03_homologs/README.md)):* all three have copies of both families. Single copies can still be lost: the two robust PLA1 losses shared by *Atta cephalotes* and *A. colombica* are unresolved in [the genome check](../s09_loss_verification/README.md).
- **Duplicated BUSCOs.** *T. curvispinosus*'s 6.0% duplicated BUSCOs, about twice the next highest, suggest some duplicated genes or uncollapsed haplotypes in its RefSeq annotation. Extra Ag5 or PLA1 copies in it should be checked for identical neighbouring copies before they are counted as expansions. *Outcome ([the genome check](../s09_loss_verification/README.md)):* two of its three Ag5 copies form a tandem cluster but are not sister copies in the gene tree, and its two PLA1 copies are not clustered. Identical copies were not looked for.
- **Annotation method.** In the ten ants that share an assembly, RefSeq and GAGA differ by −0.1 to +0.8 points: at this resolution the two pipelines are about equally complete. A GAGA vs RefSeq copy-number difference in these ants is therefore unlikely to come from overall completeness, and needs a gene-level explanation.
  - **_P. barbatus_:** the 4.5-point gap matches its different, more contiguous RefSeq assembly; GAGA's set has 3.0% fragmented genes.
  - **_S. invicta_:** completeness is equal but GAGA has more duplicated BUSCOs (2.7% vs 0.8%), again with a different assembly.
- **Reproducing published values.** GAGA's published values are reproduced to within 0.5 points for 43 of 50 datasets. The seven larger differences are all upward, by at most 1.0 point, consistent with a newer BUSCO version than the one GAGA used. NCBI's values are reproduced exactly (±0.1) where NCBI used BUSCO 4.x. Where NCBI used 5.7.1, they are 0.5–0.6 points lower than here in all nine. The cause of that consistent offset was not investigated; the BUSCO version and the gene-set release NCBI used are the likely candidates. These differences do not change which datasets are flagged.
- **For the species trees.** The single-copy BUSCO sequences of all 73 runs are kept in `results/s02_busco_qc/busco/` for the species tree ([#16](https://github.com/rafaelmdc/ant/issues/16)).

## Files

- [busco_summary.tsv](tables/busco_summary.tsv): one row per dataset.
- [annotation_comparison.tsv](tables/annotation_comparison.tsv): GAGA and RefSeq side by side.
- [published_agreement.tsv](tables/published_agreement.tsv): differences from published values.
- [isoform_selection.tsv](tables/isoform_selection.tsv): proteins per gene.
