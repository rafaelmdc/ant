# Project decision record: Antigen 5 and venom-gene evolution across ants

Date: 16 November 2026 (revised from the 5 November record)  
Status: Scope agreed by all three group members. Professor review pending.

The plan is the [project proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf) with the changes recorded below. Where this record and the PDF differ, this record applies. The [changelog](CHANGELOG.md) records when and why each decision was made. A rule in this record does not by itself mean that its analysis has been run; what has been run is in [Next steps](#next-steps).

This record was kept while the work ran and uses the proposal's numbering: "Step N" is pipeline step `sNN` ("Step 10b" is `s10b`), and "Fig. 1–4" and "Fig. S1–S7" are pipeline figure labels. The section headings give the report's step names, and the [glossary of the guide](docs/README.md#glossary) maps both numberings to the report's.

## Changes to the proposal

| Topic | Proposal v2 | Agreed |
| --- | --- | --- |
| Ant sample | 31 RefSeq ants, 6 subfamilies | **56 ants, 12 subfamilies**: the proposal's 31 plus Rafael's 38-ant GAGA sample (13 in both) |
| Annotation source | RefSeq only | **GAGA study annotations for the 50 ants that have them**; RefSeq for the other 6 ants and the outgroups |
| Gene families | Ag5; PLA1 optional | **Core: Ag5 and PLA1.** Extension, after the core: hyaluronidase and DPP-IV |
| One protein per gene | Longest isoform per gene | **Choose by domain completeness and match to the reference**, using the full gene set (see below) |
| Family definition (Step 3) | The clade containing Sol i 3 and Ves v 5 "plus its close relatives" | **The smallest group with all in-anchors and no out-anchors**, decided by written rules only, with no case judged by hand ([Step 3 rules](#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)) |
| Outgroups, methods, other steps | As written | Unchanged |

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
- **Quality exceptions:** see [inventory findings](docs/development/gaga_inventory.md#quality-exceptions-and-identity-checks). These are the Proceratiinae (protein BUSCO 81–84%), the fragmented *Leptanilla* and *Typhlomyrmex*, and provisional names. They stay in the sample. The Step 2 rule (BUSCO below 90% means absences are unreliable until verified) applies to them. Step 2 found exactly two datasets below 90%, *Proceratium* GAGA-0537 (83.0%) and *Probolomyrmex* GAGA-0580 (80.7%); all others are at 91.7% or above ([report](docs/reports/s02_busco_qc/README.md)).
- **Effect on the proposal's limitations:**
  - Myrmeciinae, Ectatomminae and the poneroid subfamilies are now represented.
  - Dolichoderinae has 4 species instead of 1, which strengthens the Formicinae-vs-Dolichoderinae comparison in Q3.
  - Pseudomyrmecinae has 3 species instead of 1, which reduces the long-branch risk the proposal noted for *Pseudomyrmex*.
  - Myrmicinae is still the largest group, at 20 of 56.

## Data and annotation

- **GAGA (50 ants).** Per-species bundles in the study archive on ERDA ([access and layout](docs/development/gaga_inventory.md#original-study-annotations-on-erda)). Each bundle holds proteins, CDS, GFF3 and the soft-masked genome.
  - GAGA re-annotated the NCBI-derived genomes with its own pipeline, so these 50 ants share one annotation method.
  - Use each bundle's genome together with its own annotation, both in Step 9 and for gene positions.
- **RefSeq (6 ants + 4 outgroups).** From the NCBI FTP server, with NCBI's original filenames and MD5 checksums (decided 17 November 2026, instead of the proposal's NCBI Datasets tool, which renames files; see the [s01 README](scripts/s01_download/README.md)).
  - Step 9 must keep this second annotation source in mind when classifying absences.
  - **Accessions are pinned** in [config/taxa_selection.tsv](config/taxa_selection.tsv) (decided 17 November 2026). The proposal names the six RefSeq ants by species only. A download by species name gets whatever NCBI lists as the reference that day, which changes without notice, so each species was pinned to NCBI's reference assembly on 17 November 2026. An accession pins the assembly but not its annotation, which NCBI can update in place, so the manifest also records the annotation release and date, and the downloaded files' checksums are the lasting record.
- **RefSeq comparison set (13 ants, decided 17 November 2026).** The 13 ants in both sources also get their RefSeq annotation downloaded, only to measure how much the annotation method changes Ag5 and PLA1 copy counts. GAGA's annotation stays the one used in the analysis. After download, a sequence-by-sequence comparison showed that ten of the 13 share the RefSeq assembly (93.6–100% of the GAGA genome in identical sequences), so for them a difference measures the annotation method alone; *S. invicta*, *L. humile* and *P. barbatus* have a different, more contiguous RefSeq assembly. In the ten sharing an assembly, RefSeq and GAGA BUSCO completeness differ by −0.1 to +0.8 points, so the two annotation methods are about equally complete ([report](docs/reports/s02_busco_qc/README.md)). See the [sample datasets](docs/reports/s00_preparation/README.md) and [download](docs/reports/s01_download/README.md) reports.
- **Use of the comparison set (decided 19 November 2026).** BUSCO counts conserved single-copy genes, which every pipeline annotates well. Ag5 and PLA1 are fast-evolving multi-copy families, often in tandem, where pipelines differ most: they merge neighbouring copies, split one gene, or miss a copy. BUSCO's agreement between GAGA and RefSeq therefore does not show that they agree on these two families; only counting them in both does.
  - GAGA's annotation stays the one analysed for all 13 ants. Switching some of them to RefSeq would confound annotation method with lineage, and BUSCO gives no completeness reason to switch ([s02 report](docs/reports/s02_busco_qc/README.md)).
  - Step 3's first deliverable is Ag5 and PLA1 counted in both annotations of the 13 ants, before the search of all 73 proteomes.
  - In the ten ants that share an assembly, both annotations lie on the same sequences, so each disagreement is classified at the locus, by rule, as a matching, split, merged or missing copy. No count is changed by hand ([Step 3 rules](#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)): GAGA's count is the one analysed, a copy found only in RefSeq goes to Step 9 as a possible GAGA miss, and the disagreement rate estimates the annotation error in the 37 GAGA-only ants and how far the 6 RefSeq-only ants differ by method.
  - In *S. invicta*, *L. humile* and *P. barbatus* a disagreement mixes assembly and annotation, so it is a warning, not a correction. A copy absent or fragmented in GAGA but intact in RefSeq goes to Step 9. This matters most for *P. barbatus*, whose GAGA gene set is 95.0% complete with 3.0% fragmented, against 99.5% in RefSeq.
- **Datasets:** 73 in total (50 GAGA bundles, 23 RefSeq assemblies), listed with URLs in the [download manifest](data/inventory/download_manifest.tsv).
- **Isoforms.** Use the **full** GAGA gene set, not GAGA's `*_noparpse_representative.*` files.
  - In *S. invicta*, the representative file picked a truncated Ag5 model (198 aa) and an extended PLA1 model (577 aa). The full set also contains models matching Sol i 3 (234 aa, 98.3% identical) and Sol i 1 (346 aa, identical).
  - The longest-isoform rule would also have picked the 577-aa PLA1 model.
  - Step 3 therefore keeps one isoform per gene, chosen by complete target domain and best match to the reference, and records the choice ([Step 3 rules](#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)).
- **Reference queries** ([validated](data/references/README.md); family scope in [config/families.tsv](config/families.tsv)).
  - Core: Sol i 3 P35778 (identical to the proposal's NP_001291520.1) and Sol i 1 Q68KK0 (identical to NP_001291510.1).
  - Extension: Api m 2 Q08169 and Ves v 3 B1A4F7.
  - Optional supporting references are kept separately.

## Gene-family scope

- **Core: Ag5 and PLA1** go through proposal Steps 3–11 with every method comparison.
  - Ag5 is confirmed with Pfam CAP PF00188; PLA1 with Lipase PF00151.
  - Distinguish PLA1 from other lipases using the tree-defined clade, as Step 3 does for Ag5. The rules are in [Step 3 rules](#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03).
- **Extension: hyaluronidase and DPP-IV**, taken up after the core is complete. Whether they get the full method comparisons is decided then.
  - **Deferred** (decided by the user, 26 November 2026): the report is due on 1 December 2026, and Steps 3–9 for two more families would take more than a week, counting the laptop runs (about 1–2 days), the rules, the review and the write-up. The extension is future work. The report says that the same pipeline applies, with the queries and domains already chosen ([#33](https://github.com/rafaelmdc/ant/issues/33)).
  - Hyaluronidase is confirmed with Glyco_hydro_56 PF01630; DPP-IV with DPPIV_N PF00930 plus Peptidase_S9 PF00326.
  - DPP-IV belongs to a large peptidase family with non-venom members, so defining it by clade is essential.
  - The *Dinoponera* hyaluronidase model with a length/domain conflict remains held out of the query sets.

## Homologue search and family delimitation rules (report steps 3–4; pipeline s03)

Decided 19 November 2026. Step 3 ([#14](https://github.com/rafaelmdc/ant/issues/14)) defines the Ag5 and PLA1 gene sets by rules written in advance, and records every keep or drop with the rule that made it. **No case is decided by hand.** This guarantees the gene sets are reproducible, and nobody in the group has the expertise to judge odd cases one by one. A case the rules cannot settle is reported as unresolved, not judged. Thresholds go in `[s03_homologs]` in `config/params.toml`; details beyond these rules are left to the Step 3 design.

- **Search.** BLASTp of each family's default query (Sol i 3 P35778, Sol i 1 Q68KK0) against all proteomes, E ≤ 1e-5, as in the proposal (Camacho et al. 2009). The supporting references are not used as queries unless a recorded reason is added.
- **Domains: full Pfam.** Candidates are scanned with `hmmscan --cut_ga` against the full Pfam-A library (Eddy 2011; Mistry et al. 2021). A pinned Pfam release is downloaded and checksummed by Step 1, like the BUSCO gene set.
  - The downloaded annotations carry no domains: GAGA proteins have bare IDs, and RefSeq only product names.
  - Names do not track homology: in *S. invicta*, Sol i 3 is named "venom allergen 3", next to an unrelated "venom allergen 2".
  - A candidate must carry the family's domain: CAP PF00188 for Ag5, Lipase PF00151 for PLA1. A candidate without it is excluded before the tree.
  - **Complete domain** (decided by the user, 20 November 2026). A domain is complete when its best copy covers at least 0.8 times the lowest coverage among the family's in-anchors (`min_domain_coverage`). The in-anchors are complete proteins scanned with the same `hmmscan` call, so the bar follows what a known complete member covers. Ag5's in-anchors cover the whole CAP model, which gives a bar of 0.8. Sol i 1 covers only 53% of the Lipase model, giving 0.424 for PLA1. With a flat 0.8, 118 of PLA1's 138 members were flagged as fragments, most of them full length; the bar now flags 5 ([check](docs/reports/s03_homologs/checks/domain_coverage.md)). An incomplete domain marks a fragment and loses the choice of one protein per gene.
  - **Extra domains.** The four references have one domain each, but relatives often have more: CRISPs, for example, carry CAP plus a CRISP domain (PF08562). A hit counts as an extra domain only if it does not overlap the family domain and its Pfam family is not in the family domain's clan (CAP CL0659, AB_hydrolase CL0028). `hmmscan` reports every model above its threshold, and the AB_hydrolase clan has many families that match the same stretch of a lipase, so overlapping or same-clan hits are the same domain seen twice. The clan table comes with the pinned Pfam release.
  - **The single-domain rule is applied after the tree, not before.** Candidates with an extra domain still enter the exploratory tree. Inside the family, they are left out of the analysed gene set, as the proposal asks, but counted in their own column and listed for Step 9 and the GAGA vs RefSeq locus comparison: they may be fused gene models, like the excluded *Dinoponera* hyaluronidase, or real fusions. Outside the family they are simply non-members. A gene copy is therefore never lost without a record of where it fell.
  - **Repeated family domain.** A protein with two or more non-overlapping family-domain hits is flagged as a possible merge of neighbouring copies, which annotation pipelines produce in tandem arrays. Its gene counts once, as annotated, and it is listed for Step 9 and the locus comparison.
- **Secretion.** Signal peptides are predicted with SignalP 6.0 (Teufel et al. 2022), to keep secreted proteins as the proposal asks. Its licence means each user installs it ([environments](docs/environments.md)).
  - **Truncated gene models** (decided 19 November 2026, after review): a protein that lacks a signal peptide is excluded, unless its gene model is truncated at the N-terminus, in which case it is kept and flagged.
  - A protein counts as truncated if it does not start with M, or if its BLAST match starts after query position 30 while the protein has no more than 30 residues before the match. Either way it lacks the region where a signal peptide would be, so SignalP cannot judge it.
  - Signal peptides share a structure but little sequence (von Heijne 1990), so a full-length homolog often matches only over the domain. Sol i 3's signal peptide is residues 1–22 and its CAP domain starts around 69. Such a homolog still has its N-terminal region and is judged by SignalP like any other protein.
  - The first version flagged every protein whose match started after position 30, which would have exempted most homologs from the filter.
- **One protein per gene.** A GAGA gene is the `Parent` of its mRNAs, and a RefSeq gene is its NCBI GeneID, as in the proposal. Among a gene's proteins, keep the one with the complete target domain, then the best BLAST score to the family's query, then the longest, then the first in the file. The code also prefers a protein without an extra domain, after the complete domain and before the score ([s03 README](scripts/s03_homologs/README.md)). That criterion decided 13 PLA1 isoforms of nine genes, none of them in the family, and no Ag5 isoform.
- **Family = the anchored clade of an exploratory tree.** All candidates of a family are placed in one quick tree, together with *in-anchors* (known family members) and *out-anchors* (well-identified proteins known to lie outside the family).
  - The family is the smallest group of the tree that contains every in-anchor and no out-anchor. This is the same as rooting the tree on the out-anchors and taking the in-anchors' clade.
  - Ag5: in-anchors Sol i 3 P35778 (ant) and Ves v 5 Q05110 (wasp). Out-anchors: human GLIPR1 P48060 and GAPR-1/GLIPR2 Q9H4G4, CAP proteins from vertebrate subfamilies separate from Ag5. Within the CAP superfamily, Ag5 proteins form their own clade, found mainly in stinging and blood-feeding insects (Gibbs et al. 2008; Blank et al. 2020).
  - PLA1: in-anchors Sol i 1 Q68KK0 (ant) and Ves v 1 P49369 (wasp). Out-anchors: human pancreatic lipase P16233 and lipoprotein lipase P06858. Venom-type PLA1s belong to the pancreatic lipase gene family (Aoki et al. 2007), and these two are well-characterised vertebrate members of it.
  - **Why one ant and one wasp in-anchor:** ant and vespid allergen sequences form separate clades (Baumann et al. 2018). With both, the family spans ants and wasps, and includes every gene descended from their common ancestral gene, venom-expressed or not.
  - **Why vertebrate out-anchors:** a vertebrate protein cannot descend from an ancestral aculeate gene, so it lies outside any true family clade. If the tree places an out-anchor inside the in-anchors' group, the tree is wrong there, and the step stops and reports it.
  - All six anchors besides Sol i 3 and Sol i 1 are reviewed UniProt entries carrying the expected Pfam domain (UniProt, checked 19 November 2026). The five not yet in the references (all but Ves v 1, already a supporting reference) are added through `s00`, which validates them like the existing references. Anchors enter only the exploratory tree, not the search.
- **Exploratory tree, by family** (decided 19 November 2026, revised by the user on 20 November after the first full run and the Ag5 validation; `exploratory_method`). Both start from a MAFFT `--auto` alignment.
  - **Ag5: IQ-TREE 2** (Minh et al. 2020) on the untrimmed alignment, with ModelFinder (Kalyaanamoorthy et al. 2017) limited to LG, WAG and JTT (Whelan & Goldman 2001; Jones et al. 1992) with gamma rates, and 1000 ultrafast bootstraps. This is the first run's tree (2026-11-19, 12 h 16 min), reused from the cache under the same key.
  - **PLA1: FastTree 2** (Price et al. 2010) with the LG matrix and gamma rates (Le & Gascuel 2008), single-threaded and seeded. It runs on an alignment from which trimAl (Capella-Gutiérrez et al. 2009) removes columns with residues in fewer than 10% of the sequences (`exploratory_trim_gap`).
  - This tree only defines membership; the trees that are analysed are built in Steps 4–5 with the full method comparison.
  - **Why not IQ-TREE for both:** on Ag5's 342 sequences, UFBoot never met its convergence criterion (Hoang et al. 2018), so the search ran 975 iterations, although the best log-likelihood improved by only 0.013% after iteration 300. With trimming and a 300-iteration cap, PLA1's 1,035 sequences still projected to 12–21 h on this machine (4 cores, 8 hardware threads, 9 GB of memory).
  - **Why only near-empty columns are trimmed:** the untrimmed alignments were mostly empty columns opened by fragments and divergent copies (Ag5: 359 of 2,262 columns held residues from at least 10% of sequences). Aggressive automated filtering often worsens single-gene trees (Tan et al. 2015); this trim keeps 94% of Ag5's residues and leaves no sequence empty.
  - **Why not FastTree for both:** checked on Ag5 against the IQ-TREE family, six faster trees all failed. These were FastTree, trimmed or not and with its slower search or not, and IQ-TREE's fast and standard searches on the trimmed alignment with SH-aLRT. Five placed GAPR-1, an out-anchor, just inside the in-anchors' group, and the sixth (FastTree's slower search on the trimmed alignment) left the defining split at SH-like 0.127, below the bar of 0.95. The family's contents themselves were stable: in five of the six, the 151 IQ-TREE members and the in-anchors share a 162-leaf group with GAPR-1, as they do in the IQ-TREE tree ([report](docs/reports/s03_homologs/checks/exploratory_tree_method.md#validation-on-ag5)).
  - **Limitation (PLA1):** FastTree finds less likely trees than IQ-TREE (Zhou et al. 2018), and the Ag5 check shows its errors fall at the family boundary, next to an out-anchor. PLA1 has no full IQ-TREE reference. The risk is limited in four ways:
    - **Fast methods agree.** Three more FastTree searches (the untrimmed alignment, the slower search, and both) and IQ-TREE's fast search with SH-aLRT all give the same 138 members. The defining split has support 1.0 or SH-aLRT 100. On Ag5, all six fast trees disagreed with IQ-TREE.
    - **The boundary has no fragile spot.** Both out-anchors are at least two edges from the family, and no RefSeq protein named PLA1 lies near the boundary ([check](docs/reports/s03_homologs/checks/family_boundary.md)).
    - **Errors cannot pass silently.** An out-anchor drawn into the family stops the step.
    - **Steps 4–5 re-test the family.** A protein wrongly let in shows up as an odd placement there. A protein wrongly left out never reaches those steps.
- **Support.** The split that defines a family needs the support of its own method: UFBoot ≥ 95 for IQ-TREE (`min_ufboot`), and FastTree SH-like support ≥ 0.95 (`min_sh_support`). SH-like local supports tend to be higher than bootstrap values, so 0.95 is a strict threshold. Below it, the family is still the anchored group, but it is reported as weakly supported, and members joined to it only through branches below the threshold are marked uncertain. Steps 4–5 keep UFBoot ≥ 95 and SH-aLRT ≥ 80.
- **Step 9 queue.** Everything the genome search must check is listed with a reason:
  - absent, with no member in a dataset;
  - an extra-domain or repeated-domain member;
  - a RefSeq-only locus, in a shared assembly;
  - RefSeq members when RefSeq has more than GAGA, in a different assembly;
  - a GAGA fragment beside a complete RefSeq copy.
- **Names vs homology.** GAGA and RefSeq names are tabulated against the families, as the proposal asks, to show that names do not track homology.

## Alignment and gene-tree rules (report step 6; pipeline s04, s05)

Decided 20 November 2026. Steps 4–5 ([#15](https://github.com/rafaelmdc/ant/issues/15)) align each family's gene set and build its gene trees.

- **Safe names.** Tools see `t0001`, `t0002`… instead of the gene-set names, whose `-` and `.` are punctuation in NEXUS. Every output maps them back.
- **Alignments.** MAFFT L-INS-i on each family's gene set, then three versions: untrimmed, trimAl `-gappyout` and trimAl `-automated1`, as the proposal asks. Columns where at least half the sequences have a residue and at least 90% of those residues are cysteines are listed, with the sequences that lack them; the check reports and removes nothing.
- **ML trees.** IQ-TREE on all three versions with ModelFinder, 1000 ultrafast bootstraps and 1000 SH-aLRT replicates. ModelFinder is limited to models MrBayes can also run (LG, WAG, JTT, Dayhoff, VT, Blosum62, cpREV, rtREV; no FreeRate, no empirical frequencies), so that both methods use the same model.
- **Bayesian trees** (decided by the user, 20 November 2026, to keep MrBayes within a few hours per family). The strict criterion, ASDSF below 0.01, can take days for over 100 protein sequences on this machine (4 cores). The choices, each trading some rigour for time:
  - **One alignment.** MrBayes runs on the `gappyout` alignment only; the trimming comparison uses the ML trees of all three.
  - **Fixed model.** The model is ModelFinder's best for that alignment, fixed, instead of averaging over MrBayes's ten matrices (which excludes LG). Model uncertainty is therefore not in the posterior.
  - **Starting trees.** Every chain starts from the ML tree with 5 random perturbations, so the two runs start apart but skip most of the burn-in. The risk, two runs agreeing because they started close, is limited by the perturbations and is stated in the report.
  - **Stopping.** The runs stop when ASDSF falls below 0.01 or at a generation cap set from a timed pilot for 3 hours per family, whichever comes first. The report gives the ASDSF, ESS and PSRF reached. A run stopped by the cap is not called converged, and its posterior probabilities are secondary support to the ML tree.
  - **Agreement on the robust nodes** (decided by the user, 21 November 2026, after both runs had missed the ASDSF target). Because ASDSF averages over weak splits too, the report also checks each robust node: its split-frequency standard deviation between the two runs should be at most 0.01 (`max_split_sd`). Nodes above it are listed, not dropped; no conclusion rests on a Bayesian posterior alone.
  - **Speed without loss:** the 8 chains run in parallel (MrBayes with MPI) and the likelihood uses BEAGLE.
- **Neighbour-joining** baseline: phangorn distances with ModelFinder's matrix, ape `nj`, 1000 bootstraps.
- **Support.** A node is unresolved below UFBoot 95 or SH-aLRT 80. A node is robust when it is resolved in the `gappyout` ML tree and present in the MrBayes consensus and in the NJ tree. Nodes of the `gappyout` ML tree missing from the untrimmed or `automated1` ML tree are alignment-sensitive; the three ML trees are compared by Robinson–Foulds distance.
- **AU tests** of hypotheses listed in `config/au_hypotheses.tsv`, each against its constrained ML tree, 10,000 RELL replicates; rejected at p < 0.05. Each tip's role and subfamily are those of its own annotation (dataset and source). The hypotheses (decided by the user, 21 November 2026):
  - all ant copies form one clade;
  - for each subfamily with copies from at least 3 species in the family (`au_min_species`), its copies form one clade (`cli.py subfamilies` lists them);
  - a venom hypothesis, chosen from Fig. 2 (decided by the user, 21 November 2026; post hoc: chosen after seeing the trees and tested on the same data, so its p-value is read descriptively): for Ag5, the 12 myrmicine copies outside the main myrmicine clade, which hold the Sol i 3 model, form one clade (`sol_i_3_lineage_monophyletic`, listed in a file of `config/au_clades/`). The alternative, that the Sol i 3 and Ves v 5 models group apart from the *Nasonia* copies, was not chosen, because it rests on Ag5's uncertain root. For PLA1, the Ves v 1 model forms one clade with lineage A, the ant copies that hold the Sol i 1 model (`ves_v_1_in_sol_i_1_lineage`; its root is stable). Both are reported whatever their result (decided by the user, 21 November 2026).
- **Rooting.** The proposal roots on the *Apis*/*Nasonia* copies, but *Apis* has neither family and *Nasonia* has no PLA1 (Step 3). The outgroup copies are therefore all members from the four outgroup species (Ag5: *Vespula* and *Nasonia*; PLA1: *Vespula* and *Polistes*). The tree is rooted on them when they form one side of a split, and compared with the midpoint root; if the two differ, or the outgroup copies are split, both roots go to Step 8. When the ML tree splits them and the AU test does not reject "all ant copies form one clade" (`rooting_constraint`), that constrained tree is also rooted on the outgroup copies and goes to Step 8 (decided by the user, 21 November 2026, after the run had shown Ag5's outgroup copies split: post hoc). As run: a split outgroup gives the ML tree no outgroup root, so Ag5's two roots are the ML tree's midpoint and the constrained tree's outgroup root. Where each outgroup species' copies sit is tabulated (`outgroup_placement.tsv`).

## Protein-or-nucleotide rules (report step 7; pipeline s06)

Decided 22 November 2026. Step 6 ([#24](https://github.com/rafaelmdc/ant/issues/24)) asks whether amino acids or nucleotides suit the Ag5 and PLA1 gene trees, sized like Step 7 to the 4-core laptop.

- **Codon alignment** (decided by the user, 22 November 2026). PAL2NAL back-translates Step 4's alignment onto each protein's own CDS, and the codons of the `gappyout` columns are kept, so the protein tree compared is Step 5's main tree, not rerun.
- **CDS that do not encode their protein** (decided by the user, 22 November 2026). Five RefSeq models differ from their genomic CDS. A codon that encodes another residue becomes a gap. A CDS that is not three times the protein length (frameshift-corrected: *Polistes canadensis* `XP_014608407.1`, PLA1) is left out of the nucleotide analysis, and the protein tree is pruned to the same copies for the comparison.
- **Saturation.** Uncorrected p-distance against TN93 distance for every pair of sequences, separately for codon positions 1+2 and position 3 (ape), as the proposal asks.
- **Nucleotide trees** (decided by the user, 22 November 2026). All positions, and positions 1+2, each partitioned by codon position, with Step 5's settings: ModelFinder per partition, 1,000 ultrafast bootstraps and 1,000 SH-aLRT, so their support is comparable with the protein tree's.
- **Agreement with the species tree** (decided by the user, 22 November 2026). Each gene tree is reconciled with each Step 7 species tree by mapping every node to the smallest species clade holding its copies (LCA), rooted where it implies the fewest duplications. A gene tree that conflicts with the species tree needs extra duplications. Duplications are counted at supported nodes (both child branches resolved: UFBoot ≥ 95 and SH-aLRT ≥ 80), separately for deep nodes (mapped to a species clade spanning more than one subfamily) and shallow nodes (within one subfamily).
- **Decision rule** (agreed by the user, 22 November 2026). Amino acids stay unless a nucleotide tree has a lower share of duplications among its supported nodes than the protein tree, under both species trees. A share, not a count: the nucleotide trees have three times the sites and resolve more nodes.

## Species-tree rules (report step 5; pipeline s07)

Decided 22 November 2026. The only machine is a 4-core laptop (Ryzen 7 3700U, 8 hardware threads, about 9 GB of memory); the group has no 16-core PCs for this project. The user asked for the analysis that is scientifically acceptable and nothing more, with run time as the deciding factor, and stopped the timing pilot of 21 November 2026 once its partial results showed that the full design would take days to weeks. The measurements behind each rule are in the Step 7 report (`checks/pilot.md`).

- **Genes** (decided by the user, 22 November 2026). The BUSCO genes single-copy in all 60 taxa: 1,202 of the 5,776 present in at least 90%. No missing data; still more than the proposal's "several hundred".
- **Gene trees** (decided by the user, 22 November 2026). IQ-TREE with one fixed model (LG+G4), the fast search and no support values: 4–15 s per gene, against 5–28 min with model selection or the full search. On weak genes the fast search reaches worse trees; ASTRAL is consistent under such error, and 1,202 fast trees are preferred to about 100 careful ones in the same time.
- **Concatenation** (decided by the user, 22 November 2026). A seeded sample of 200 of the genes, one LG+F+G4 model without partitions, the fast search, and SH-aLRT support. UFBoot needs the full search (about 16 h at 200 genes); all 1,202 genes would need about 18 GB of memory. On 25 genes the fast search found the same tree, with the same likelihood, as the full search.
- **ASTRAL** (decided by the user, 22 November 2026). ASTRAL-III on all gene trees, with its local posterior probabilities as support.
- **Concordance factors** (decided by the user, 22 November 2026). gCF from all gene trees and the parsimony sCF (100 quartets) on the 200-gene supermatrix, for both species trees.
- **Threads.** 4: IQ-TREE on the 8 hardware threads was 10× slower than on the 4 cores.
- **Not done**, each a stated limitation: the genes present in 90–99% of taxa, partitioned or mixture models, UFBoot, gene-tree support and collapsing weak gene-tree branches, dating.

## Reconciliation rules (report step 8; pipeline s08)

Decided 23 November 2026, before any run on the real families. Step 8 ([#26](https://github.com/rafaelmdc/ant/issues/26)) reconciles the gene trees with the species trees.

- **Gene trees** (decided by the user, 23 November 2026). Step 6's all-nucleotide trees only, as its rule chose; not the protein trees.
- **Species trees.** Both Step 7 trees, concatenated and ASTRAL (#18).
- **Notung** (parsimony, duplication 1.5 and loss 1, its default costs), on the tree as it is and with rearrangement. A branch is weak, and may be rearranged, when it fails UFBoot ≥ 95 or SH-aLRT ≥ 80. Notung reads one value per branch, so strong branches get weight 100 and weak ones 0, with threshold 50. The run stops if Notung reports more optimal rearrangements than are kept (1,000). The root's own branch always gets weight 100: on a toy tree, Notung moved a weakly supported root to reduce events, and the roots are chosen independently of events (found and decided while the code was written, before any run on the real families).
- **Roots for Notung** (decided by the user, 23 November 2026). Step 5's rule, applied to the nucleotide trees: the outgroup root when the outgroup copies form one side of a split; the midpoint root when it differs or the outgroup copies are split; and, when they are split and the AU test does not reject "all ant copies form one clade", that constrained tree rooted on the outgroup copies. The constrained tree and the AU test use the partitioned models Step 6 chose. A root that minimises events was not used, since the events counted would have chosen it.
- **GeneRax** (likelihood, UndatedDL), one run per family and species tree, starting from the Step 6 tree, without reconciliation sampling. One GTR+G model for all sites (decided by the user, 23 November 2026), because GeneRax does not honour partitions: of a partition file it uses only the first model ([check](docs/reports/s08_reconciliation/checks/generax_build.md)). The saturated third positions therefore have no model of their own. GeneRax chooses its own root, so the root comparison is Notung's alone.
- **Robust events** (decided by the user, 23 November 2026). Duplications and losses are counted per species-tree branch, and a branch is identified by the species below it. The robust count is the lowest over Notung with rearrangement (every root, every optimal rearrangement) and GeneRax, under both species trees. A branch found in only one species tree is never robust. What exceeds the robust count is labelled by what it depends on: the method, the species tree, the root, or only the choice among tied rearrangements. Equal counts on a branch do not prove that both methods mean the same event.
- **Losses for Step 9.** Every loss inferred by Notung with rearrangement or by GeneRax, robust or not, goes to Step 9 with the species below its branch. Losses seen only on the trees before rearrangement do not.
- **Figure** (decided by the user, 23 November 2026). The events are drawn as a supplementary figure marked unverified (Fig. S3, redrawn on 23 November 2026 with the same numbers; its key now reads "loss inferred, not yet checked"). Fig. 3 waited for Step 9 (done on 24 November 2026) and is drawn in Step 10b (26 November 2026).

## Genome-check rules (report step 9; pipeline s09)

Decided 23 November 2026, before any search result was read. While planning, the tools were timed on one genome with the output discarded. Step 9 ([#27](https://github.com/rafaelmdc/ant/issues/27)) checks the losses of Step 8 in the genomes.

- **Feedback** (decided by the user, 23 November 2026). The main result is a map of verified, refuted and unresolved losses. Gene sets, trees and Step 8's counts are not changed. Missed copies are listed. Refuted losses make the duplications and losses of the corrected map no longer add up to the copy numbers of the tips, so ancestral copy numbers stay Step 8's.
- **One triggered rerun** (decided by the user, 23 November 2026). If at least one intact missed copy is found in the 60 sample genomes, the alignment (Step 4's settings), the codon alignment and all-nucleotide tree (Step 6's) and Step 8 are rerun once with all of them, by those steps' own rules. It is reported beside the main result whatever it shows, and replaces nothing. Steps 3 and 5, and Step 6's choice of data, are not repeated.
- **Search.** The 63 genomes are the 60 sample genomes and the RefSeq assemblies of *S. invicta*, *L. humile* and *P. barbatus*, which differ from GAGA's. All 236 gene-set proteins are searched with tblastn (E ≤ 1e-5). Hits within 20 kb form a region, and miniprot models every locus in it with 5 kb on each side. Models whose coding sequences overlap on one strand are one locus, the best-scoring.
- **Family test** (decided by the user, 23 November 2026). A locus belongs to the family when its protein's best BLASTp hit is a gene-set member and not a candidate Step 3 placed outside the clade or an out-anchor. A best hit among the candidates Step 3 left out as not secreted or without the domain, or a tie with a rejected one, leaves it undetermined.
- **Classes.** A locus with no annotated gene on it is *intact* (no frameshift, no in-frame stop, at least 80% of its query), *broken* (any frameshift or in-frame stop) or *unresolved* (incomplete, without a defect, or incomplete within 1 kb of a scaffold end or of 10 or more N). A locus that covers 80% of its query is intact or broken wherever it lies. A locus on a gene that Step 3 excluded, or on another gene, is not a missed copy; it leaves a loss unresolved when its best hit is a member.
- **Loss test** (decided by the user, 23 November 2026). Each loss is tested by its lineage: the copies sister to the lost one in the gene tree it was inferred from. A locus bears on the loss only if its nearest copy is among them. A locus whose nearest copies are tied between the lineage and others leaves the loss unresolved, and so does an undetermined locus, or one on an annotated gene outside the family whose best hit is a member, when its nearest copy is in the lineage. A species is an *annotation miss* (an intact locus of the lineage), else a *pseudogene* (broken), else *unresolved*, else *deleted*. A loss is *refuted* when any species below its branch is an annotation miss, else *unresolved* when any is unresolved, else *verified*. The verified count of a branch is the lowest over the analyses of Step 8's robust rule, and at most its robust count. Where analyses disagree, the branch is ambiguous.
- **Corrections to the code** (24 November 2026, after the first results were read; approved by the user before the corrected run). The final review found that the code departed from what was set before the run, in two ways. No rule changed, and one set of numbers is reported.
  - *Undetermined loci.* The code ignored an undetermined locus on an annotated gene. It now leaves a loss unresolved when its nearest copy is in the lineage, as the loss test says. The absence of a whole family is classed the same way. The sentence of the loss test on ties, undetermined loci and loci on annotated genes is the executor's, written before any result and within the approved plan (a species is "unresolved (incomplete, undetermined or excluded)"); the rest of the loss test is the user's.
  - *Merged models.* The plan expects neighbouring copies to be separate loci, but a model spanning two genes was the best-scoring and stood for both. A model is now set aside when two or more other models with separate spans lie inside it, each covering at least 80% of its own query. The criterion was fixed before its results were seen; every model set aside is listed. A real gene with two copies of the domain would be split too.
  - *Kept as written:* a broken model that outscores intact ones stands for its locus, and a best hit on a rejected isoform of an accepted gene leaves a locus undetermined. A post hoc check reports both.
  - *The triggered rerun* is redone, once, only if the set of intact missed copies changes, since it was to hold all of them.
- **Comparison ants.** They are evidence only. Each GAGA/RefSeq disagreement gets a genome verdict, and no count changes. RefSeq's pseudogene and "LOW QUALITY PROTEIN" labels are recorded.
- **Sensitivity control.** Every annotated copy must be found in its own genome by queries of other species only. If a family's recovery is below 90%, its deleted calls are low confidence. Reported whatever it shows.
- **Gene positions** (decided by the user, 23 November 2026). All genomes, by scaffold: copies with at most 5 annotated genes between neighbours are a tandem cluster. N50 is reported and copies near scaffold ends are marked. Only two ants are recorded as chromosome-level, both formicines, which have no Ag5.

## Sting and venom coding rules (report step 10; pipeline s10)

Decided 21 November 2026. Step 10 reconstructs the evolution of the sting and of venom chemistry on the species tree. The tip states come from the literature, in `config/sting_traits.tsv`, and are never inferred from our own data.

- **Sting** (decided by the user, 21 November 2026; definitions confirmed by the user after the draft, 21 November 2026). `functional`: the sting is present and used to pierce and inject. `reduced`: the sting is present but vestigial, or cannot pierce, or is used only to smear or daub. `lost`: there is no sting (for example an acidopore in its place).
- **Chemistry** (decided by the user, 21 November 2026; definitions confirmed by the user after the draft, 21 November 2026). `protein`: venom mainly peptides and proteins. `alkaloid`: venom dominated by alkaloids (piperidines, pyrrolidines, indolizidines, and others). `formic_acid`: venom dominated by formic acid. `non_venom_defence`: the venom gland is reduced, and the main chemical defence comes from another gland (for example pygidial-gland iridoids). The fourth state was added by user decision on 21 November 2026, so that these ants are not forced into a venom state they do not have.
- **Evidence levels** (decided by the user, 21 November 2026). A state comes from a study of the species (`species`) or of a congener (`genus`). The first rule asked for a congener's state only "when the literature describes the genus as uniform". The draft coded 20 of 23 genus-level states from a congener without such a statement, and the user decided to keep them (21 November 2026): congeners are usually alike, every such state is labelled `genus`, and the species-only matrices leave all of them out, so the reconstruction is run with and without them.
- **The dolichoderine sting is the one subfamily exception** (decided by the user, 21 November 2026, after the draft had found no species- or genus-level source: post hoc). No species- or genus-level source calls the dolichoderine sting vestigial, while the subfamily-wide statement that it is reduced is standard. Without it, sting reduction, half of question Q3, has almost no tips. So for the sting of Dolichoderinae only, a subfamily-wide statement may code a state, labelled `subfamily` (`SUBFAMILY_EXCEPTIONS` in `scripts/s10_trait_evolution/traits.py`). A species-level source that disagrees is kept, which makes the tip two-state. The species-only matrices leave these states out. Everywhere else, subfamily-level evidence is never used. Because these tips are coded from the subfamily-wide statement of reduction, a reduced state that the reconstruction infers for the dolichoderine ancestor with the full matrix restates that statement; what the species-level evidence alone supports is shown by the species-only matrix.
- **Uncertain states** (decided by the user, 21 November 2026). A tip is `unknown`, one state, or two states `a|b`, written in the order of the state list and never together with `unknown`. Evidence that does not settle between two states is recorded as both; it is not decided by hand.
- **Sources and status** (decided by the user, 21 November 2026). A known state needs at least one source and a short evidence text. Every source is in `config/trait_sources.tsv` with a DOI or URL. A row is `draft` until a second person checks it, then `reviewed`.
- **Review** (the user, 24–25 November 2026). Every state was checked against its sources; all 56 rows are `reviewed`. A proposed source is opened before it is coded, and only its own text is quoted. The rules above were applied as written, with these decisions of the user (25 November 2026):
  - A trail pheromone made by the poison gland does not code venom chemistry.
  - Chemicals of another gland code `non_venom_defence` only where a source also shows the venom gland reduced; no new chemistry state.
  - Subfamily-wide venom statements, and a venom gene in a genome, do not code a tip (the subfamily exception stays the dolichoderine sting's alone).
  - A venom gland described as "short, bulbous" is not a reduced gland (*Tapinoma* chemistry becomes `unknown`).
  - A taxonomic description of the worker's sting as well developed, large or relatively large is read as `functional`. Post hoc: decided after the evidence was seen. It is not extended to a sting a source only measures (*Stictoponera* stays `unknown`, user decision, 26 November 2026).
- **No fabrication.** A state with no source stays `unknown`. A state is never filled in from memory or from a model's guess, nor from a subfamily-wide statement outside the dolichoderine-sting exception.

## Ancestral-state rules (report step 11; pipeline s10b)

Decided 26 November 2026, before any reconstruction was run. Step 10b (`scripts/s10b_ancestral_states/`, `make s10b`; [#30](https://github.com/rafaelmdc/ant/issues/30)) reconstructs the ancestral states of the sting and of venom chemistry from the Step 10 tip states. It is part 2 of proposal Step 10, in a folder of its own (decided by the user). Rules marked *executor's call* were proposed by Claude and accepted with the rest.

- **Tree.** The concatenated tree (Step 7), rooted as Step 7 rooted it, with its substitution branch lengths, and the four outgroups pruned: they have no sourced state (executor's call). ASTRAL gives its terminal branches no lengths, so it is used only in a check, its topology with substitution lengths that IQ-TREE estimates on Step 7's 200-gene supermatrix under Step 7's `LG+F+G4` (executor's call).
- **Sting models** (decided by the user). Three Mk models compete: equal rates (ER), all rates different (ARD), and an ordered model, functional ↔ reduced ↔ lost with one shared rate and no direct functional ↔ lost change, because that is how the literature describes sting loss. The lowest AIC wins. Models within 2 AIC units of the lowest go to the one with fewest parameters, then to the lowest AIC (executor's call).
- **Chemistry** (decided by the user). Reconstructed too, as a supplementary figure, with ER against ARD (no order among its four states), chosen by the same rule.
- **Root** (decided by the user). In the main runs every state starts equally likely at the root of the ants. A check fixes the sting root as `functional`, because ants descend from stinging wasps; chemistry has no root check, since no sourced state exists for it.
- **Tips.** Each tip row is rescaled to the usual ambiguity coding (1 for every possible state) before fitting (executor's call); estimates are unchanged.
- **Stochastic maps.** 500 per run, drawn from the selected model's own fit and root (executor's call).
- **Tiers** (decided by the user; renamed by the user on 29 November 2026, thresholds unchanged). A node's state is *strongly supported* when its exact marginal probability is at least 0.95, *most likely* from 0.70 to below 0.95, and the node is *equivocal* below 0.70. The probabilities of every node are reported. A most likely state is not a strongly supported one, and the report says so. The tiers were first named *called*, *favoured* and *unresolved*; they were renamed to the words evolutionary biologists use for ancestral states ("equivocal" as in parsimony reconstructions), and so that an ancestral state no longer shares "unresolved" with Step 9's loss verdicts. The marginal probabilities, not the share of maps, set the tier, so that the tier does not depend on the random seed (decided by the user after a check of the design).
- **Counts** (decided by the user after a check of the design). Each kind of change is counted in every map and reported as the median and 95% interval. A *loss* is any change into `lost`; a *reduction* is a change from `functional` to `reduced`. A reduction followed by a loss on the same branch is also counted as a stepping stone, since under the ordered model every loss goes through `reduced`. Changes on the branch to a tip without one known state (unknown or two-state) are not counted with the rest: the map's state at that tip is the model's guess. They are reported on a line of their own. Figures show the coded tip states.
- **Parsimony.** As a comparison, a Sankoff reconstruction with the same ordering for the sting (functional ↔ lost costs 2) and equal costs for chemistry (executor's call).
- **Checks** (decided by the user, except the ASTRAL check: executor's call). Each main run is compared with: the root fixed as `functional` (sting only); the species-level tips only; the ASTRAL topology. Each check refits all models and selects by the same rule. A node agrees when the same state is strongly supported or most likely in the check (a change of tier is reported); a node equivocal in the main run is not tested; a clade missing from the check's tree is "not in this tree". A count agrees when the main median lies inside the check's 95% interval.
- **Not done.** No correlation test between the sting and gene events (the comparison stays descriptive), no dated tree, no hidden-rates model, no Bayesian sampling of the rates.

## Interpretation limits

- A retained gene is not proof that its protein is present or active in venom.
- An initial missing hit is not proof of gene loss; annotation and assembly gaps must be considered (Step 9).
- A disagreement between trees does not by itself demonstrate functional change or duplication/loss. Weak phylogenetic signal and other explanations must be assessed.
- Multiple species sharing a trait do not necessarily represent independent evolutionary transitions. The proposal (Step 10) assumed that sting loss (Formicinae) and sting reduction (Dolichoderinae) each occur once in the sample. That was a subfamily-level picture. The species-level coding of Step 10 also codes reduction in *Dorylus*, *Atta* and *Cyphomyrmex* ([report](docs/reports/s10_trait_evolution/README.md)). How many independent losses and reductions the sample holds is a result of the ancestral-state reconstruction, not an assumption (revised 21 November 2026). With few events, the comparison stays descriptive.
- Existing expression evidence can support a venom association. Claims of activation, deactivation or altered activity need expression or functional evidence.

The project remains informative if Ag5 is retained in stingless lineages.

## Computing and feasibility

- All computing is on one 4-core laptop (Ryzen 7 3700U, 8 hardware threads, about 9 GB of memory); there are no 16-core PCs for this project (22 November 2026). Step 7 is sized to it ([Step 7 rules](#species-tree-rules-report-step-5-pipeline-s07)). Step 2 gives the first runtime figure: BUSCO took 13–15 minutes per proteome with 8 threads, about 16 hours for all 73.
- The 73 downloaded datasets take 16.3 GB on disk, 13.7 GB of it the 50 GAGA datasets with their unpacked bundles (Step 1).
- With 56 ants and 4 outgroups, the Ag5 and PLA1 alignments might have exceeded the roughly 200 sequences for which the proposal chose MAFFT L-INS-i. Step 3 gives 128 Ag5 and 108 PLA1 sequences, so L-INS-i stands. MrBayes takes 0.0154 s (Ag5) and 0.0202 s (PLA1) per generation, which set its 3-hour caps in Step 5 ([pilot](docs/reports/s05_gene_trees/checks/mrbayes_pilot.md)).
- Step 3's exploratory trees had 342 (Ag5) and 1,035 (PLA1) sequences, both annotations of the 13 comparison ants included. IQ-TREE with 1000 ultrafast bootstraps took 12 h 16 min for Ag5 on 8 threads, which is why PLA1's exploratory tree is FastTree; it took seconds ([report](docs/reports/s03_homologs/checks/exploratory_tree_method.md)).

## Project history (as planned in November 2026)

These sections record how the work was planned and tracked while it ran; they are kept as written. Their step numbers are the pipeline's, mapped to the report's steps in the [guide to the repository](docs/README.md#the-twelve-steps).

### Implementation phases

- Each proposal step is a scripted folder `scripts/sNN_<name>/` with a methods-style README, run with `make sNN` and recorded by a provenance log. The rules are in the [design system](docs/design_system.md).
- A small subset of ants can be used to test each step before the full run.
- After the steps and file formats work, implement the **modular Nextflow workflow** in the [migration plan](workflow/README.md). Its modules wrap the existing `scripts/sNN_*/run.sh` steps and keep the manual curation provenance.

### Work tracking

The issue tree follows the proposal's steps; the root is the project tracker [#1](https://github.com/rafaelmdc/ant/issues/1). Weeks are the proposal's timeline.

| Proposal step | Strand | Week | Issue |
| --- | --- | --- | --- |
| Steps 1–2: download and BUSCO | data | 1 | stage [#4](https://github.com/rafaelmdc/ant/issues/4): Step 1 [#13](https://github.com/rafaelmdc/ant/issues/13), Step 2 [#31](https://github.com/rafaelmdc/ant/issues/31) |
| Steps 3–6: Ag5 and PLA1 gene trees | gene trees | 2–3 | stage [#23](https://github.com/rafaelmdc/ant/issues/23): Step 3 [#14](https://github.com/rafaelmdc/ant/issues/14), Steps 4–5 [#15](https://github.com/rafaelmdc/ant/issues/15), Step 6 [#24](https://github.com/rafaelmdc/ant/issues/24) |
| Step 7: BUSCO species tree | species tree | 4 | stage [#5](https://github.com/rafaelmdc/ant/issues/5): [#16](https://github.com/rafaelmdc/ant/issues/16), [#17](https://github.com/rafaelmdc/ant/issues/17), [#18](https://github.com/rafaelmdc/ant/issues/18) |
| Steps 8–9: reconciliation and genome checks | integration, genome checks | 5 | stage [#25](https://github.com/rafaelmdc/ant/issues/25): Step 8 [#26](https://github.com/rafaelmdc/ant/issues/26), Step 9 [#27](https://github.com/rafaelmdc/ant/issues/27) |
| Steps 10–11: sting evolution and synthesis | integration | 6 | stage [#28](https://github.com/rafaelmdc/ant/issues/28): sting coding [#29](https://github.com/rafaelmdc/ant/issues/29) (`s10`), ancestral states and synthesis [#30](https://github.com/rafaelmdc/ant/issues/30) (`s10b`, `s11`) |
| Figures, report and presentation | all | 7–8 | [#32](https://github.com/rafaelmdc/ant/issues/32) |
| Extension: hyaluronidase and DPP-IV | gene trees | after core | [#33](https://github.com/rafaelmdc/ant/issues/33) |

Completed preparation: inventory [#2](https://github.com/rafaelmdc/ant/issues/2), references [#3](https://github.com/rafaelmdc/ant/issues/3) and archive access [#19](https://github.com/rafaelmdc/ant/issues/19).

### Next steps

1. Confirm the revised scope with the professor.
2. Step 1 ([#13](https://github.com/rafaelmdc/ant/issues/13)) is done: all 73 datasets are in `data/raw/`, verified, read-only and pinned in `data/checksums/raw.sha256`, and pass the ID consistency checks (`s01_download/20261117T212152Z`; [report](docs/reports/s01_download/README.md)).
3. Step 2 ([#31](https://github.com/rafaelmdc/ant/issues/31)) is done: BUSCO 6.1.0 protein mode with `hymenoptera_odb10` (release 2024-01-08, downloaded by Step 1) on all 73 proteomes, longest protein per gene (`s02_busco_qc/20261118T201132Z`; [report](docs/reports/s02_busco_qc/README.md)). Two datasets are flagged below 90%, and single-copy BUSCO sequences are kept for Step 7.
4. Step 3 ([#14](https://github.com/rafaelmdc/ant/issues/14)) is done (`s03_homologs/20261120T150035Z`; [report](docs/reports/s03_homologs/README.md)). The gene sets are 128 Ag5 and 108 PLA1 members in the 60 sample datasets; all checks pass. Fig. S1 shows the trees that define the families.
   - In the 13 comparison ants, GAGA and RefSeq disagree on 15 of 41 loci in shared assemblies, which bounds how far copy-number differences can be read.
   - No formicine annotation has an Ag5 member.
   - 51 items go to Step 9 ([#27](https://github.com/rafaelmdc/ant/issues/27)).
5. Steps 4–5 ([#15](https://github.com/rafaelmdc/ant/issues/15)) are done: alignments (`s04_alignment/20261120T191238Z`; [report](docs/reports/s04_alignment/README.md)) and gene trees (`s05_gene_trees/20261121T151041Z`; [report](docs/reports/s05_gene_trees/README.md)).
   - Ag5's trees are fragile: its `gappyout` alignment has 120 columns, and only 40 of 125 splits are robust. PLA1's are stable, with 53 of 105 robust.
   - MrBayes did not converge in its 3-hour caps, but its two runs agree on 84 of the 93 robust nodes. Its posteriors are secondary support.
   - Ag5 has two rooted trees for Step 8: the midpoint-rooted ML tree, and the outgroup-rooted tree under the ant-clade constraint, which the AU test does not reject (`s05_gene_trees/20261121T040218Z`).
   - Of 11 subfamily AU hypotheses, only Ag5 Dorylinae is rejected (p = 0.013): two Ag5 lineages each carry a copy of all three doryline species.
   - The Ag5 venom hypothesis, a separate myrmicine lineage of 12 copies holding the Sol i 3 model, is not rejected (p = 0.18), but no robust node supports it (`s05_gene_trees/20261121T131849Z`). Step 8 treats it as open.
   - The PLA1 venom hypothesis, the Ves v 1 model in the ant lineage that holds Sol i 1, is rejected (p = 3 × 10⁻³⁸): all ant PLA1 copies form one robust clade apart from the *Vespula* copies (`s05_gene_trees/20261121T151041Z`).
   - Fig. 2 (Ag5) and Fig. S2 (PLA1) are drawn, with tips labelled by species and copy number ([figures](docs/reports/s05_gene_trees/figures/fig_2/)).
6. SignalP 6.0h is installed into `ant-signalp` and checked against UniProt (`make check-signalp`; [environments](docs/environments.md)). Each user must install it under the DTU licence before running Step 3.
7. Sting and venom coding ([#29](https://github.com/rafaelmdc/ant/issues/29)) is reviewed by the user (24–26 November 2026): all 56 rows are `reviewed` (`s10_trait_evolution/20261126T010413Z`; [report](docs/reports/s10_trait_evolution/README.md)). The rows are coded from 69 sources.
   - Sting: 24 species-level, 22 genus-level, 3 subfamily-level and 7 `unknown`; three two-state tips (*Linepithema humile* and *Tapinoma melanocephalum*, `reduced|lost`; *Acromyrmex*, `functional|reduced`). Chemistry: 17 species-level, 8 genus-level and 31 `unknown`.
   - The review coded a `functional` sting in *Leptanilla*, *Proceratium*, *Probolomyrmex*, *Mystrium*, *Cerapachys*, *Cardiocondyla* and *Typhlomyrmex*, a `reduced` sting in *Monomorium pharaonis* (species level), `functional|reduced` in *Acromyrmex*, `lost` in *Polyergus*, a `protein` venom in *Leptanilla*, and made *Tapinoma* chemistry `unknown`.
   - Formicinae are well coded (11 of 11 `lost`, 10 of 11 `formic_acid`). No species- or genus-level source calls a dolichoderine sting vestigial, so three dolichoderine stings are coded from the subfamily-wide statement; `reduced` is also coded in *Dorylus*, *Atta*, *Cyphomyrmex* (genus level) and *M. pharaonis*.
   - The ancestral-state reconstruction ([#30](https://github.com/rafaelmdc/ant/issues/30)) is done as Step 10b (`s10b_ancestral_states/20261126T213417Z`; [report](docs/reports/s10b_ancestral_states/README.md)), by the rules set on 26 November 2026 before it was run ([Step 10b rules](#ancestral-state-rules-report-step-11-pipeline-s10b)).
     - ER is selected in every run; for the sting, the ordered model fits almost as well (ΔAIC 0.08).
     - The ancestral ant had a functional sting (probability 0.993). The sting was lost once, on the formicine stem, and reduced about four times (median 4, 95% interval 3–5): Dolichoderinae, the attines, *Dorylus* and *M. pharaonis*.
     - The root and the species tree change nothing. With species-level tips only, the dolichoderine and attine reductions are no longer supported (reductions 2, 1–3): three of the four rest on genus- or subfamily-level evidence.
     - Fig. 3 (the sting on the species tree), Fig. S5 (venom chemistry) Fig. S6 (the sting with the Ag5 and PLA1 events, side by side; the user's layout) and Fig. S7 (the same for venom chemistry) are drawn. On the formicine stem, where the sting was lost and formic acid arose, Ag5 has 3 robust losses (2 supported) and PLA1 none; the two trait changes share the branch, so the sample cannot separate them.
   - Step 11 ([#30](https://github.com/rafaelmdc/ant/issues/30)) is done (`s11_synthesis/20261126T230732Z`; [report](docs/reports/s11_synthesis/README.md)). Ag5 and PLA1 differ: Ag5 is lost in Formicinae and PLA1 kept, and Ag5 has verified losses on the three stems where the sting changes (Formicinae, Dolichoderinae, the attines). Table 2: five of eight conclusions hold under every method choice. Three depend on a choice: that most losses are supported by the genomes (the gene set: the rerun's added losses were not checked; PLA1 is 10 of 19), and the number of sting reductions and the attine link (the evidence level of the trait codes). Next: the report and presentation ([#32](https://github.com/rafaelmdc/ant/issues/32)).
8. Step 7 ([#16](https://github.com/rafaelmdc/ant/issues/16)–[#18](https://github.com/rafaelmdc/ant/issues/18)) is done (`s07_species_tree/20261122T172112Z`; [report](docs/reports/s07_species_tree/README.md)). It used 1,202 BUSCO genes single-copy in all 60 taxa and took 3 h 17 min on the laptop.
   - The concatenated tree (200 genes) and the ASTRAL tree (1,202 gene trees) differ by 4 of 57 branches (RF 8), in the poneroids and at the base of Myrmicinae. Each differs from the GAGA tree by 2 branches on the 50 shared ants.
   - The disputed branches have gCF 12–27%. Their sites split about equally in the poneroids; at the base of Myrmicinae, genes and sites prefer different arrangements. These data do not resolve them.
   - Pseudomyrmecinae is a clade, sister to Myrmeciinae, in both trees.
   - Following #18, Step 8 reconciles the gene trees with both species trees; inferences that depend on the disputed branches are reported as uncertain.
9. Step 6 ([#24](https://github.com/rafaelmdc/ant/issues/24)) is done (`s06_codon_signal/20261122T234812Z`; [report](docs/reports/s06_codon_signal/README.md)). It took 7 minutes on the laptop.
   - Third codon positions are saturated between subfamilies, not within them; positions 1+2 are not saturated.
   - By the Step 6 rule, both families use the all-nucleotide trees downstream: PLA1 clearly, Ag5 by a margin of less than one duplication.
   - Step 5's robust nodes, AU tests and Ag5 roots were computed on the protein trees. Step 8 reconciles the nucleotide trees only (user decision, 23 November 2026; [reconciliation rules](#reconciliation-rules-report-step-8-pipeline-s08)).
10. Step 8 ([#26](https://github.com/rafaelmdc/ant/issues/26)) is done (`s08_reconciliation/20261123T193704Z`; [report](docs/reports/s08_reconciliation/README.md)). It took 7 minutes on the laptop. Its losses are checked by Step 9 (item 11).
   - Robust counts (reached by both methods, under both species trees and every root; not necessarily the same events): 48 duplications and 31 losses in Ag5, 24 and 19 in PLA1. Most robust duplications are on terminal branches.
   - Post hoc, 38 of Ag5's 48 and all 24 of PLA1's robust duplications have the same copies in every analysis. Ag5's two deepest do not, so they are not established ([check](docs/reports/s08_reconciliation/checks/duplication_identity.md)).
   - No formicine has an Ag5 copy; three copies are lost on the branch leading to them after rearrangement and in GeneRax (four at the midpoint root). PLA1 keeps one copy there.
   - Ag5's root stays unresolved: the ant-clade tree is not rejected (AU p = 0.498).
   - 87 branches with a loss go to Step 9 ([#27](https://github.com/rafaelmdc/ant/issues/27)), in `losses_to_verify.tsv`.
11. Step 9 ([#27](https://github.com/rafaelmdc/ant/issues/27)) is done (`s09_loss_verification/20261124T002121Z`; [report](docs/reports/s09_loss_verification/README.md)).
   - Of Step 8's 50 robust losses, the genomes support 35 (25 of 31 in Ag5, 10 of 19 in PLA1) and leave 15 unresolved; by the rules none is refuted. Queries of other species find 127 of 128 annotated Ag5 copies and all 108 of PLA1.
   - Three losses are doubtful on other evidence: a supported Ag5 loss in *Tetraponera*, contradicted by the rerun's tree, and two unresolved PLA1 losses, contradicted by intact models hidden behind a broken one (post hoc, [check](docs/reports/s09_loss_verification/checks/hidden_models.md)).
   - Formicines: nine genomes are Ag5 deletions and two unresolved; two of the three robust losses on their branch are supported.
   - Four intact missed copies triggered the one rerun (`s09_loss_verification_rerun/20261124T003520Z`): robust Ag5 losses 31 → 38 and duplications 48 → 54, PLA1 19 → 21 and 24 → 30. Most changes are not on the branches of the new copies, so the event counts depend on the gene trees. The rerun replaces nothing.
   - Corrected after results were read, without changing a rule: the sensitivity control; undetermined loci on annotated genes; models over two genes ([Step 9 rules](#genome-check-rules-report-step-9-pipeline-s09)). The first rerun, with three copies, was replaced.
   - Post hoc, the rule "broken = any in-frame stop" being kept: 3 of 56 unannotated broken loci owe their stop to an intron boundary ([check](docs/reports/s09_loss_verification/checks/splice_stops.md)).
   - Still to do: a later pass over all figures.

## Sources

- [Project proposal v2](docs/proposals/Ag5_ants_proposal_v2.pdf).
- Literature for the [Step 3 rules](#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03):
  - Aoki J, Inoue A, Makide K, Saiki N, Arai H (2007). Structure and function of extracellular phospholipase A1 belonging to the pancreatic lipase gene family. *Biochimie* 89:197–204. [doi:10.1016/j.biochi.2006.09.021](https://doi.org/10.1016/j.biochi.2006.09.021)
  - Baumann K, Dashevsky D, Sunagar K, Fry BG (2018). Scratching the surface of an itch: molecular evolution of Aculeata venom allergens. *J Mol Evol* 86:484–500. [doi:10.1007/s00239-018-9860-x](https://doi.org/10.1007/s00239-018-9860-x)
  - Blank S, Bazon ML, Grosch J, Schmidt-Weber CB, Brochetto-Braga MR, Bilò MB, Jakob T (2020). Antigen 5 allergens of Hymenoptera venoms and their role in diagnosis and therapy of venom allergy. *Curr Allergy Asthma Rep* 20:58. [doi:10.1007/s11882-020-00954-0](https://doi.org/10.1007/s11882-020-00954-0)
  - Capella-Gutiérrez S, Silla-Martínez JM, Gabaldón T (2009). trimAl: a tool for automated alignment trimming in large-scale phylogenetic analyses. *Bioinformatics* 25:1972–1973. [doi:10.1093/bioinformatics/btp348](https://doi.org/10.1093/bioinformatics/btp348)
  - Camacho C et al. (2009). BLAST+: architecture and applications. *BMC Bioinformatics* 10:421. [doi:10.1186/1471-2105-10-421](https://doi.org/10.1186/1471-2105-10-421)
  - Eddy SR (2011). Accelerated profile HMM searches. *PLoS Comput Biol* 7:e1002195. [doi:10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195)
  - Gibbs GM, Roelants K, O'Bryan MK (2008). The CAP superfamily: cysteine-rich secretory proteins, antigen 5, and pathogenesis-related 1 proteins — roles in reproduction, cancer, and immune defense. *Endocr Rev* 29:865–897. [doi:10.1210/er.2008-0032](https://doi.org/10.1210/er.2008-0032)
  - von Heijne G (1990). The signal peptide. *J Membr Biol* 115:195–201. [doi:10.1007/BF01868635](https://doi.org/10.1007/BF01868635)
  - Hoang DT, Chernomor O, von Haeseler A, Minh BQ, Vinh LS (2018). UFBoot2: improving the ultrafast bootstrap approximation. *Mol Biol Evol* 35:518–522. [doi:10.1093/molbev/msx281](https://doi.org/10.1093/molbev/msx281)
  - Jones DT, Taylor WR, Thornton JM (1992). The rapid generation of mutation data matrices from protein sequences. *Comput Appl Biosci* 8:275–282. [doi:10.1093/bioinformatics/8.3.275](https://doi.org/10.1093/bioinformatics/8.3.275)
  - Kalyaanamoorthy S, Minh BQ, Wong TKF, von Haeseler A, Jermiin LS (2017). ModelFinder: fast model selection for accurate phylogenetic estimates. *Nat Methods* 14:587–589. [doi:10.1038/nmeth.4285](https://doi.org/10.1038/nmeth.4285)
  - Le SQ, Gascuel O (2008). An improved general amino acid replacement matrix. *Mol Biol Evol* 25:1307–1320. [doi:10.1093/molbev/msn067](https://doi.org/10.1093/molbev/msn067)
  - Minh BQ et al. (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Mol Biol Evol* 37:1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
  - Mistry J et al. (2021). Pfam: the protein families database in 2021. *Nucleic Acids Res* 49:D412–D419. [doi:10.1093/nar/gkaa913](https://doi.org/10.1093/nar/gkaa913)
  - Tan G, Muffato M, Ledergerber C, Herrero J, Goldman N, Gil M, Dessimoz C (2015). Current methods for automated filtering of multiple sequence alignments frequently worsen single-gene phylogenetic inference. *Syst Biol* 64:778–791. [doi:10.1093/sysbio/syv033](https://doi.org/10.1093/sysbio/syv033)
  - Price MN, Dehal PS, Arkin AP (2010). FastTree 2 – approximately maximum-likelihood trees for large alignments. *PLoS ONE* 5:e9490. [doi:10.1371/journal.pone.0009490](https://doi.org/10.1371/journal.pone.0009490)
  - Teufel F et al. (2022). SignalP 6.0 predicts all five types of signal peptides using protein language models. *Nat Biotechnol* 40:1023–1025. [doi:10.1038/s41587-021-01156-3](https://doi.org/10.1038/s41587-021-01156-3)
  - Whelan S, Goldman N (2001). A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach. *Mol Biol Evol* 18:691–699. [doi:10.1093/oxfordjournals.molbev.a003851](https://doi.org/10.1093/oxfordjournals.molbev.a003851)
  - Zhou X, Shen X-X, Hittinger CT, Rokas A (2018). Evaluating fast maximum likelihood-based phylogenetic programs using empirical phylogenomic data sets. *Mol Biol Evol* 35:486–503. [doi:10.1093/molbev/msx302](https://doi.org/10.1093/molbev/msx302)
- [Vizueta et al. (2025), Adaptive radiation and social evolution of the ants](https://pubmed.ncbi.nlm.nih.gov/40527318/), and its [code repository](https://github.com/schraderL/GAGA) and [data archive](https://doi.org/10.17894/ucph.79f0417a-4e15-44de-91db-3f150e59a5fc).
- [NCBI annotated eukaryotic genomes](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/all/).
- [AntWeb Formicidae classification](https://www.antweb.org/description.do?family=formicidae&museumCode=AFRC&rank=family).
- [Bottom-Up Proteomic Analysis of Polypeptide Venom Components of the Giant Ant Dinoponera quadriceps (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6722740/).
- [Peptide toxins that target vertebrate voltage-gated sodium channels underly the painful stings of harvester ants (2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10821600/).
