# Project decision record: Antigen 5 and venom-gene evolution across ants

Date: 16 November 2026 (revised from the 5 November record)  
Status: Scope agreed by all three group members. Professor review pending.

The plan is the [project proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf) with the changes recorded below. Where this record and the PDF differ, this record applies. The [changelog](CHANGELOG.md) records when and why each decision was made. Nothing in this record means an analysis has already been run.

## Changes to the proposal

| Topic | Proposal v2 | Agreed |
| --- | --- | --- |
| Ant sample | 31 RefSeq ants, 6 subfamilies | **56 ants, 12 subfamilies**: the proposal's 31 plus Rafael's 38-ant GAGA sample (13 in both) |
| Annotation source | RefSeq only | **GAGA study annotations for the 50 ants that have them**; RefSeq for the other 6 ants and the outgroups |
| Gene families | Ag5; PLA1 optional | **Core: Ag5 and PLA1.** Extension, after the core: hyaluronidase and DPP-IV |
| One protein per gene | Longest isoform per gene | **Choose by domain completeness and match to the reference**, using the full gene set (see below) |
| Outgroups, methods, Steps 1–11 | As written | Unchanged |

## Questions

As in the proposal:

- Q1: How did Ag5 (and PLA1) duplicate and get lost across ants?
- Q2: Are inferred losses real deletions, pseudogenes or annotation gaps?
- Q3: Do gains and losses line up with sting loss in Formicinae and sting reduction in Dolichoderinae?

The extension asks whether hyaluronidase and DPP-IV show the same pattern. These are gene-family investigations: related copies may have functions outside venom.

## Sampling

The combined sample keeps the three selection criteria from the 5 November record:

- broad evolutionary coverage;
- usable annotated genomes, with exact versions recorded;
- contrasting sting and venom strategies, with *Solenopsis invicta* as the Sol i 3 reference.

A species is not required to have an initial Ag5 hit. A missing hit stays **not detected** until Step 9 classifies it.

| Subfamily | n | Ants |
| --- | ---: | --- |
| Myrmicinae | 20 | *Solenopsis invicta* (NCBI-0002) †, *Pogonomyrmex barbatus* (NCBI-0012) †, *Myrmica rubra* (GAGA-0028), *Tetramorium bicarinatum* (GAGA-0333), *Monomorium pharaonis* (GAGA-0245) †, *Wasmannia auropunctata* (NCBI-0014) †, *Pheidole pallidula* (GAGA-0080), *Acromyrmex echinatior* (GAGA-0014) †, *Atta cephalotes* (NCBI-0003) ‡, *Atta colombica* (NCBI-0004) ‡, *Trachymyrmex cornetzi* (NCBI-0017) ‡, *Trachymyrmex septentrionalis* (NCBI-0016) ‡, *Mycetomoellerius zeteki* (NCBI-0015) ‡, *Cyphomyrmex costatus* (NCBI-0006) ‡, *Cardiocondyla obscurior* (GAGA-0515) ‡, *Temnothorax americanus* (GAGA-0224) ‡, *Temnothorax longispinosus* (GAGA-0223) ‡, *Temnothorax nylanderi* (GAGA-0510) ‡, *Vollenhovia emeryi* (NCBI-0013) ‡, *Temnothorax curvispinosus* (RefSeq GCF_003070985.1) ‡ |
| Formicinae | 11 | *Camponotus floridanus* (NCBI-0005) †, *Lasius flavus s1* (GAGA-0024), *Formica exsecta* (NCBI-0008) †, *Nylanderia fulva* (GAGA-0341) †, *Oecophylla smaragdina* (GAGA-0336), *Cataglyphis aenescens* (GAGA-0354), *Anoplolepis gracilipes* (GAGA-0199) ‡, *Camponotus vicinus* (RefSeq GCF_025532165.1) ‡, *Cataglyphis hispanica* (RefSeq GCF_021464435.1) ‡, *Polyergus mexicanus* (RefSeq GCF_030449975.1) ‡, *Prenolepis imparis* (RefSeq GCF_030444845.1) ‡ |
| Ponerinae | 5 | *Dinoponera quadriceps* (NCBI-0007) †, *Harpegnathos saltator* (NCBI-0009) †, *Odontomachus brunneus* (NCBI-0011) †, *Megaponera analis* (GAGA-0025), *Leptogenys diminuta* (GAGA-0352) |
| Dolichoderinae | 4 | *Linepithema humile* (NCBI-0010) †, *Tapinoma melanocephalum* (GAGA-0337), *Iridomyrmex anceps* (GAGA-0363), *Liometopum microcephalum* (GAGA-0528) |
| Dorylinae | 3 | *Cerapachys sulcinodis* (GAGA-0379), *Dorylus orientalis* (GAGA-0534), *Ooceraea biroi* (NCBI-0001) † |
| Pseudomyrmecinae | 3 | *Pseudomyrmex spinicola* (GAGA-0343), *Tetraponera rufonigra* (GAGA-0365), *Pseudomyrmex gracilis* (RefSeq GCF_002006095.1) ‡ |
| Amblyoponinae | 2 | *Stigmatomma sp.* (GAGA-0391), *Mystrium camillae* (GAGA-0404) |
| Ectatomminae | 2 | *Stictoponera bicolor* (GAGA-0306), *Typhlomyrmex rogenhoferi* (GAGA-0234) |
| Myrmeciinae | 2 | *Myrmecia pilosula* (GAGA-0517), *Myrmecia croslandi 2n=4* (GAGA-0522) |
| Proceratiinae | 2 | *Proceratium cf. bruelheidei* (GAGA-0537), *Probolomyrmex sp.* (GAGA-0580) |
| Leptanillinae | 1 | *Leptanilla sp.* (GAGA-0392) |
| Paraponerinae | 1 | *Paraponera clavata* (GAGA-0552) |
| **Total** | **56** | |

† in both the proposal and Rafael's 38-ant GAGA sample. ‡ from the proposal only. Unmarked: from the GAGA sample only. GAGA lists *Mycetomoellerius zeteki* as *Trachymyrmex zeteki*.

- **Outgroups (RefSeq):** *Vespula vulgaris* GCF_905475345.1, *Polistes canadensis* GCF_001313835.1, *Apis mellifera* GCF_003254395.2 and *Nasonia vitripennis* GCF_009193385.2. *Drosophila* is no longer used.
- **Quality exceptions:** see [inventory findings](docs/gaga_inventory.md#quality-exceptions-and-identity-checks). These are the Proceratiinae (protein BUSCO 81–84%), the fragmented *Leptanilla* and *Typhlomyrmex*, and provisional names. They stay in the sample. The Step 2 rule (BUSCO below 90% means absences are unreliable until verified) applies to them. Step 2 found exactly two datasets below 90%, *Proceratium* GAGA-0537 (83.0%) and *Probolomyrmex* GAGA-0580 (80.7%); all others are at 91.7% or above ([report](docs/reports/s02_busco_qc/busco_completeness.md)).
- **Effect on the proposal's limitations:**
  - Myrmeciinae, Ectatomminae and the poneroid subfamilies are now represented.
  - Dolichoderinae has 4 species instead of 1, which strengthens the Formicinae-vs-Dolichoderinae comparison in Q3.
  - Pseudomyrmecinae has 3 species instead of 1, which reduces the long-branch risk the proposal noted for *Pseudomyrmex*.
  - Myrmicinae is still the largest group, at 20 of 56.

## Data and annotation

- **GAGA (50 ants).** Per-species bundles in the study archive on ERDA ([access and layout](docs/gaga_inventory.md#original-study-annotations-on-erda)). Each bundle holds proteins, CDS, GFF3 and the soft-masked genome.
  - GAGA re-annotated the NCBI-derived genomes with its own pipeline, so these 50 ants share one annotation method.
  - Use each bundle's genome together with its own annotation, both in Step 9 and for gene positions.
- **RefSeq (6 ants + 4 outgroups).** From the NCBI FTP server, with NCBI's original filenames and MD5 checksums (decided 17 November 2026, instead of the proposal's NCBI Datasets tool, which renames files; see the [s01 README](scripts/s01_download/README.md)).
  - Step 9 must keep this second annotation source in mind when classifying absences.
  - **Accessions are pinned** in [config/taxa_selection.tsv](config/taxa_selection.tsv) (decided 17 November 2026). The proposal names the six RefSeq ants by species only. A download by species name gets whatever NCBI lists as the reference that day, which changes without notice, so each species was pinned to NCBI's reference assembly on 17 November 2026. An accession pins the assembly but not its annotation, which NCBI can update in place, so the manifest also records the annotation release and date, and the downloaded files' checksums are the lasting record.
- **RefSeq comparison set (13 ants, decided 17 November 2026).** The 13 ants in both sources also get their RefSeq annotation downloaded, only to measure how much the annotation method changes Ag5 and PLA1 copy counts. GAGA's annotation stays the one used in the analysis. After download, a sequence-by-sequence comparison showed that ten of the 13 share the RefSeq assembly (93.6–100% of the GAGA genome in identical sequences), so for them a difference measures the annotation method alone; *S. invicta*, *L. humile* and *P. barbatus* have a different, more contiguous RefSeq assembly. In the ten sharing an assembly, RefSeq and GAGA BUSCO completeness differ by −0.1 to +0.8 points, so the two annotation methods are about equally complete ([report](docs/reports/s02_busco_qc/busco_completeness.md)). See the [sample datasets](docs/reports/s00_preparation/sample_datasets.md) and [download](docs/reports/s01_download/download_and_consistency.md) reports.
- **Use of the comparison set (decided 19 November 2026).** BUSCO counts conserved single-copy genes, which every pipeline annotates well. Ag5 and PLA1 are fast-evolving multi-copy families, often in tandem, where pipelines differ most: they merge neighbouring copies, split one gene, or miss a copy. BUSCO's agreement between GAGA and RefSeq therefore does not show that they agree on these two families; only counting them in both does.
  - GAGA's annotation stays the one analysed for all 13 ants. Switching some of them to RefSeq would confound annotation method with lineage, and BUSCO gives no completeness reason to switch ([s02 report](docs/reports/s02_busco_qc/busco_completeness.md)).
  - Step 3's first deliverable is Ag5 and PLA1 counted in both annotations of the 13 ants, before the search of all 73 proteomes.
  - In the ten ants that share an assembly, both annotations lie on the same sequences, so each disagreement can be resolved at the locus as a split, merged, missing or real copy. The resolved count is used, and the disagreement rate estimates the annotation error in the 37 GAGA-only ants and how far the 6 RefSeq-only ants differ by method.
  - In *S. invicta*, *L. humile* and *P. barbatus* a disagreement mixes assembly and annotation, so it is a warning, not a correction. A copy absent or fragmented in GAGA but intact in RefSeq goes to Step 9. This matters most for *P. barbatus*, whose GAGA gene set is 95.0% complete with 3.0% fragmented, against 99.5% in RefSeq.
- **Datasets:** 73 in total (50 GAGA bundles, 23 RefSeq assemblies), listed with URLs in the [download manifest](data/inventory/download_manifest.tsv).
- **Isoforms.** Use the **full** GAGA gene set, not GAGA's `*_noparpse_representative.*` files.
  - In *S. invicta*, the representative file picked a truncated Ag5 model (198 aa) and an extended PLA1 model (577 aa). The full set also contains models matching Sol i 3 (234 aa, 98.3% identical) and Sol i 1 (346 aa, identical).
  - The longest-isoform rule would also have picked the 577-aa PLA1 model.
  - Step 3 therefore keeps one isoform per gene, chosen by complete target domain and best match to the reference, and records the choice.
- **Reference queries** ([validated](data/references/README.md); family scope in [config/families.tsv](config/families.tsv)).
  - Core: Sol i 3 P35778 (identical to the proposal's NP_001291520.1) and Sol i 1 Q68KK0 (identical to NP_001291510.1).
  - Extension: Api m 2 Q08169 and Ves v 3 B1A4F7.
  - Optional supporting references are kept separately.

## Gene-family scope

- **Core: Ag5 and PLA1** go through proposal Steps 3–11 with every method comparison.
  - Ag5 is confirmed with Pfam CAP PF00188; PLA1 with Lipase PF00151.
  - Distinguish PLA1 from other lipases using the tree-defined clade, as Step 3 does for Ag5.
- **Extension: hyaluronidase and DPP-IV**, taken up after the core is complete. Whether they get the full method comparisons is decided then.
  - Hyaluronidase is confirmed with Glyco_hydro_56 PF01630; DPP-IV with DPPIV_N PF00930 plus Peptidase_S9 PF00326.
  - DPP-IV belongs to a large peptidase family with non-venom members, so defining it by clade is essential.
  - The *Dinoponera* hyaluronidase model with a length/domain conflict remains held out of the query sets.

## Interpretation limits

- A retained gene is not proof that its protein is present or active in venom.
- An initial missing hit is not proof of gene loss; annotation and assembly gaps must be considered (Step 9).
- A disagreement between trees does not by itself demonstrate functional change or duplication/loss. Weak phylogenetic signal and other explanations must be assessed.
- Multiple species sharing a trait do not necessarily represent independent evolutionary transitions. Sting loss and sting reduction each occur once in the sample (proposal Step 10).
- Existing expression evidence can support a venom association. Claims of activation, deactivation or altered activity need expression or functional evidence.

The project remains informative if Ag5 is retained in stingless lineages.

## Computing and feasibility

- The group has 16-core PCs. Step 2 gives the first runtime figure: BUSCO took 13–15 minutes per proteome with 8 threads on an 8-core machine with about 10 GB of memory, about 16 hours for all 73.
- The 73 downloaded datasets take 16.3 GB on disk, 13.7 GB of it the 50 GAGA datasets with their unpacked bundles (Step 1).
- With 56 ants and 4 outgroups, the Ag5 and PLA1 alignments may exceed the roughly 200 sequences for which the proposal chose MAFFT L-INS-i. MrBayes run time also grows. Check both once Step 3 gives the real sequence counts.

## Implementation phases

- Each proposal step is a scripted folder `scripts/sNN_<name>/` with a methods-style README, run with `make sNN` and recorded by a provenance log. The rules are in the [design system](docs/design_system.md).
- A small subset of ants can be used to test each step before the full run.
- After the steps and file formats work, implement the **modular Nextflow workflow** in the [migration plan](workflow/README.md). Its modules wrap the existing `scripts/sNN_*/run.sh` steps and keep the manual curation provenance.

## Work tracking

The issue tree follows the proposal's steps; the root is the project tracker [#1](https://github.com/rafaelmdc/ant/issues/1). Weeks are the proposal's timeline.

| Proposal step | Strand | Week | Issue |
| --- | --- | --- | --- |
| Steps 1–2: download and BUSCO | data | 1 | stage [#4](https://github.com/rafaelmdc/ant/issues/4): Step 1 [#13](https://github.com/rafaelmdc/ant/issues/13), Step 2 [#31](https://github.com/rafaelmdc/ant/issues/31) |
| Steps 3–6: Ag5 and PLA1 gene trees | gene trees | 2–3 | stage [#23](https://github.com/rafaelmdc/ant/issues/23): Step 3 [#14](https://github.com/rafaelmdc/ant/issues/14), Steps 4–5 [#15](https://github.com/rafaelmdc/ant/issues/15), Step 6 [#24](https://github.com/rafaelmdc/ant/issues/24) |
| Step 7: BUSCO species tree | species tree | 4 | stage [#5](https://github.com/rafaelmdc/ant/issues/5): [#16](https://github.com/rafaelmdc/ant/issues/16), [#17](https://github.com/rafaelmdc/ant/issues/17), [#18](https://github.com/rafaelmdc/ant/issues/18) |
| Steps 8–9: reconciliation and genome checks | integration, genome checks | 5 | stage [#25](https://github.com/rafaelmdc/ant/issues/25): Step 8 [#26](https://github.com/rafaelmdc/ant/issues/26), Step 9 [#27](https://github.com/rafaelmdc/ant/issues/27) |
| Steps 10–11: sting evolution and synthesis | integration | 6 | stage [#28](https://github.com/rafaelmdc/ant/issues/28): sting coding [#29](https://github.com/rafaelmdc/ant/issues/29), analysis [#30](https://github.com/rafaelmdc/ant/issues/30) |
| Figures, report and presentation | all | 7–8 | [#32](https://github.com/rafaelmdc/ant/issues/32) |
| Extension: hyaluronidase and DPP-IV | gene trees | after core | [#33](https://github.com/rafaelmdc/ant/issues/33) |

Completed preparation: inventory [#2](https://github.com/rafaelmdc/ant/issues/2), references [#3](https://github.com/rafaelmdc/ant/issues/3) and archive access [#19](https://github.com/rafaelmdc/ant/issues/19).

## Next steps

1. Confirm the revised scope with the professor.
2. Step 1 ([#13](https://github.com/rafaelmdc/ant/issues/13)) is done: all 73 datasets are in `data/raw/`, verified, read-only and pinned in `data/checksums/raw.sha256`, and pass the ID consistency checks (`s01_download/20261117T212152Z`; [report](docs/reports/s01_download/download_and_consistency.md)).
3. Step 2 ([#31](https://github.com/rafaelmdc/ant/issues/31)) is done: BUSCO 6.1.0 protein mode with `hymenoptera_odb10` (release 2024-01-08, downloaded by Step 1) on all 73 proteomes, longest protein per gene (`s02_busco_qc/20261118T201132Z`; [report](docs/reports/s02_busco_qc/busco_completeness.md)). Two datasets are flagged below 90%, and single-copy BUSCO sequences are kept for Step 7.
4. Step 3 ([#14](https://github.com/rafaelmdc/ant/issues/14)), as `scripts/s03_homologs/`: first the 13-ant GAGA vs RefSeq comparison of Ag5 and PLA1, then the search of all proteomes (see [Use of the comparison set](#data-and-annotation)).
5. Sting and venom coding ([#29](https://github.com/rafaelmdc/ant/issues/29)) can start now. Several added lineages, such as *Leptanilla*, *Proceratium* and *Probolomyrmex*, may need to be coded as unknown.

## Sources

- [Project proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf).
- [Vizueta et al. (2025), Adaptive radiation and social evolution of the ants](https://pubmed.ncbi.nlm.nih.gov/40527318/), and its [code repository](https://github.com/schraderL/GAGA) and [data archive](https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc).
- [NCBI annotated eukaryotic genomes](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/all/).
- [AntWeb Formicidae classification](https://www.antweb.org/description.do?family=formicidae&museumCode=AFRC&rank=family).
- [Bottom-Up Proteomic Analysis of Polypeptide Venom Components of the Giant Ant Dinoponera quadriceps (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6722740/).
- [Peptide toxins that target vertebrate voltage-gated sodium channels underly the painful stings of harvester ants (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10821600/).
