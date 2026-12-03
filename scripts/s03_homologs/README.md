# s03_homologs: Homologue search and family delimitation (report steps 3–4)

## Purpose
Builds the Ag5 and PLA1 gene sets that the later steps analyse, defined by sequence, Pfam domain and tree rather than by gene names. It also measures how much the annotation method changes the counts, using the 13 ants annotated by both GAGA and RefSeq. Implements the proposal's homologue search ([#14](https://github.com/rafaelmdc/ant/issues/14)) under the rules in [PDR § rules for the homologue search](../../docs/decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03). Every decision is made by a written rule: no case is judged by hand.

## Inputs
- `data/raw/` (from `s01_download`), verified against `data/checksums/raw.sha256` before use:
  - the full gene sets (all isoforms) of the 73 proteomes, with their GFF, CDS and genome files;
  - Pfam 39.0 (`Pfam-A.hmm.gz`, `Pfam-A.clans.tsv.gz`).
- `config/families.tsv` and `data/references/` (from `s00_preparation`): each family's default query (Sol i 3 P35778, Sol i 1 Q68KK0) and its in- and out-anchors.
- `data/inventory/download_manifest.tsv`: the datasets and their roles.
- `results/s02_busco_qc/busco_summary.tsv`: BUSCO completeness, shown beside each count.
- `results/s01_download/genome_comparison.tsv`: which comparison ants share the RefSeq assembly.

## Method
For each family in `s03_homologs.families`:

1. **Search.** The family's default query was searched with BLASTp 2.17.0 against each proteome (E ≤ `blastp_evalue`, 1e-5; no low-complexity filter; no limit on the number of hits; one thread, so ties never depend on threading). Every hit protein became a candidate, named `<dataset>__<source>__<protein>`.
2. **Domains.** Candidates were scanned with HMMER 3.4 `hmmscan --cut_ga` against the full Pfam 39.0 library.
   - A candidate without the family's domain (CAP PF00188, Lipase PF00151) was excluded.
   - Domain hits covering the same part of the model, overlapping by at least `domain_copy_overlap` (0.5) of the shorter range, were counted as two copies, a *repeated domain*.
   - Hits covering different parts were joined as pieces of one domain. A domain was complete when its best copy covered at least `min_domain_coverage` (0.8) times the lowest coverage among the family's in-anchors. The in-anchors are complete proteins scanned with the same call, so the plain 0.8 holds where they cover the whole model (Ag5: 1.0, giving 0.8). For PLA1, Sol i 1 covers only 0.53 of the Lipase model, so the bar is 0.424 ([check](../../docs/reports/s03_homologs/checks/domain_coverage.md)).
   - Another Pfam family counted as an *extra domain* only if it overlapped no family-domain hit and lay outside the family's Pfam clan (CAP CL0659, AB_hydrolase CL0028).
3. **Secretion.** SignalP 6.0 (`--organism eukarya`, `signalp_mode` fast, no plots) was run on all candidates. A candidate without a signal peptide was excluded, unless its gene model was truncated at the N-terminus: it did not start with M, or its BLAST match started after query position `n_terminus_window` (30) while the protein had no more than 30 residues before the match. Such a candidate lacks the region where a signal peptide would be; it was kept and flagged. A full-length homolog matching only over the domain keeps its N-terminal region and was judged by SignalP.
4. **One protein per gene.** A GAGA gene is the `Parent` of its mRNAs, and a RefSeq gene is its NCBI GeneID. A protein with neither is its own gene, and this is recorded. Of each gene's proteins, the one kept had a complete domain, then no extra domain, then the highest bitscore, then the greatest length, then the earliest place in the file.
5. **Exploratory tree,** by the family's `exploratory_method`. The kept proteins of all 73 proteomes and the family's anchors were aligned with MAFFT 7.525 (`--auto`, one thread). Both annotations of the 13 comparison ants are in the same tree.
   - **Ag5 (`iqtree`):** IQ-TREE 2.4.0 on the untrimmed alignment, with ModelFinder limited to `exploratory_mset` (LG, WAG, JTT) and `exploratory_mrate` (gamma). It ran with `exploratory_ufboot` (1000) ultrafast bootstraps, `exploratory_threads` (8) threads, seed `global.seed` and an 8 GB cap. Supports are UFBoot. The tree is the 2026-11-19 run's, reused from the cache.
   - **PLA1 (`fasttree`):** columns with residues in fewer than `exploratory_trim_gap` (10%) of the sequences were removed with trimAl 1.5.1 (`-gt`). The tree was then built with FastTree 2.2.0 (single-threaded, from `ant-busco`) with `exploratory_fasttree_args` (LG, gamma) and seed `global.seed`. Supports are SH-like local supports (1000 resamples).
6. **Family.** The family is the smallest group of the tree that contains every in-anchor and no out-anchor; equivalently, the in-anchors' clade when the tree is rooted on the out-anchors.
   - If an out-anchor fell among the in-anchors, the step stopped and named it.
   - The support of the defining split was recorded, and flagged as weak below the method's threshold: `min_ufboot` (95) for IQ-TREE, `min_sh_support` (0.95) for FastTree. A member was *uncertain* when it lay in no clade at or above that threshold that sits within the family and holds an in-anchor.
7. **After the tree.**
   - A member with an extra domain was left out of the analysed set (the proposal's single-domain rule), but counted separately and listed for the genome check.
   - A member with a repeated domain stayed in, counted once, and was listed for the genome check.
   - A member with an incomplete domain stayed in as a fragment.
8. **Comparison and tables.** Members were counted per dataset. For the ants with both annotations, counts were compared, and in those sharing an assembly (≥ `shared_assembly_min_pct`, 90%, of the GAGA genome in identical RefSeq sequences, from `s01`), loci were compared.
   - Scaffolds were paired by identical sequence digest.
   - Two genes were linked when on paired scaffolds, on the same strand and overlapping.
   - Each linked group was classed as a match, a split or merge in GAGA, complex, GAGA-only, RefSeq-only or not comparable.
   - No count was changed: GAGA's is the one analysed, and RefSeq-only loci go to the genome check.
   - In the ants with a different RefSeq assembly, loci cannot be paired. When RefSeq had more members than GAGA, every RefSeq member was listed for the genome check, and in every comparison ant a GAGA fragment beside a complete RefSeq copy was listed too (PDR: a copy absent or fragmented in GAGA but intact in RefSeq goes to the genome check).

Tool jobs (BLAST per proteome, Pfam pressing, hmmscan, SignalP, the tree) were cached in `data/cache/s03_homologs/` and reused only when every result-affecting input was unchanged (design system §3). The rules ran in `ant-py` (Python 3.13, standard library only), the tools in `ant-phylo` and `ant-signalp`.

## Decisions
- **Rules only** (decided 19 November 2026): every keep or drop follows a rule written in advance, so the gene sets are reproducible; nobody in the group has the expertise to judge odd cases.
- **Anchored clade, not midpoint rooting or score cut-offs** (decided 19 November 2026): a root-free definition that one odd sequence cannot move. The anchors and their literature are in [data/references](../../data/references/README.md#anchors-for-step-3).
- **Extra domains judged after the tree** (decided 19 November 2026): a possibly fused gene model is placed before it is judged, so a gene copy is never dropped without a record of where it fell.
- **SignalP on every candidate:** one run gives a complete column in the decision log; the rule still applies only after the domain check.
- **The step stops without SignalP:** it never runs without the secretion rule. SignalP's licence means each user installs it ([environments](../../docs/environments.md)).
- **Truncated gene models** (decided 19 November 2026, after review): judged by how much protein lies before the match, not by where the match starts in the query. Signal peptides share a structure but little sequence, so full-length homologs often match only over the domain; the first version would have exempted most of them from the secretion filter.
- **Exploratory tree per family: IQ-TREE for Ag5, FastTree for PLA1** (decided by the user, 20 November 2026). [Evidence and literature](../../docs/reports/s03_homologs/checks/exploratory_tree_method.md).
  - IQ-TREE 2 with LG/WAG/JTT + G and 1000 ultrafast bootstraps took 12 h 16 min for Ag5's 342 sequences (975 iterations; UFBoot never converged). Even after trimming, PLA1's 1,035 sequences projected to 12–21 h.
  - Six faster trees of Ag5 were checked against the IQ-TREE family, and all failed. Five put the out-anchor GAPR-1 just inside the in-anchors' group, and the sixth left the defining split at SH-like 0.127, although they kept the family's members together (the sixth lost six of the 151). Ag5 therefore keeps its IQ-TREE tree.
  - PLA1 uses FastTree, and has no full IQ-TREE reference, a stated limitation. Four other fast trees give the same 138 members: FastTree on the untrimmed alignment, FastTree's slower search on both alignments, and IQ-TREE's fast search. On Ag5, every fast tree disagreed. PLA1's boundary has no out-anchor or named PLA1 nearby ([check](../../docs/reports/s03_homologs/checks/family_boundary.md)), and an out-anchor inside the family would stop the step. This tree only decides membership: the alignment and gene trees build the analysed trees with IQ-TREE and MrBayes.
  - Only near-empty columns are removed for FastTree (Ag5: 2,262 to 359 columns, keeping 94% of residues), because aggressive filtering often worsens single-gene trees. SH-like supports run higher than bootstraps, so the 0.95 threshold is strict.
- **Pinned threads:** MAFFT and FastTree run on one thread, and IQ-TREE on a fixed 8 (`exploratory_threads`), because their results can depend on the thread count.
- **BLAST and RefSeq genes:** BLAST is single-threaded (ties broken in a fixed order). RefSeq genes are grouped by NCBI GeneID, as the proposal says, not by gene symbol.
- **Missing SignalP rows are an error:** a candidate with no SignalP row stops the step rather than being read as "no signal peptide".

## Outputs
- `results/s03_homologs/<family>/candidates.tsv`: the decision log. Every BLAST hit with its scores, domain calls, signal peptide, gene, family membership, flags, status and the rule that set it.
- `results/s03_homologs/<family>/<family>.faa`: the analysed gene set. Included members of the 60 sample datasets, one protein per gene.
- `results/s03_homologs/<family>/family.tsv`: members, support measure, defining support, the completeness bar (`complete_domain_coverage`) and anchors.
- `results/s03_homologs/<family>/`: also the exploratory tree, its log and the alignment (`tree_input.aln`); for IQ-TREE, its report (`exploratory.iqtree`); for FastTree, the trimmed alignment (`tree_input.trimmed.aln`).
- `results/s03_homologs/copy_number.tsv`: members per dataset and family, with fragments, uncertain, repeated-domain and extra-domain counts, and BUSCO completeness.
- `results/s03_homologs/names_vs_homology.tsv`: RefSeq product names against family status.
- `results/s03_homologs/annotation_comparison.tsv` and `locus_comparison.tsv`: the GAGA vs RefSeq comparison.
- `results/s03_homologs/step9_queue.tsv`: what the genome search of the genome check must check, with a reason: `absent`, `extra_domain_in_family`, `repeated_domain`, `refseq_only_locus` (shared assembly), `refseq_surplus` (different assembly, RefSeq has more members) or `fragment_in_gaga` (a GAGA fragment beside a complete RefSeq copy).
- `data/cache/s03_homologs/<key>/`: the tool jobs (ignored by Git).

## Run
`make s03`. It needs SignalP 6.0 installed into `ant-signalp` ([environments](../../docs/environments.md)). Tool jobs are cached, so `FORCE=1 make s03` reruns only what changed; reused jobs are listed in `logs/s03_homologs/<run_id>/cache_hits.tsv`.

After a run, from the repository root:

- `make checks-s03` (the run in `results/`, by its `.done`) checks the outputs: anchors, support, the decision log, the FASTA, the copy-number table and the *S. invicta* reference models. It exits 1 on any failure.
- `make fig-s1` (`figure.sh` into `docs/reports/s03_homologs/figures/fig_s1`) draws supplementary Figs. A1–A2 (pipeline Fig. S1): one PNG per family and a PDF with one panel per page (`figure_tips.py`, then `figure_trees.R` in `ant-r`).

Checks of method choices, each with its report:

- [Exploratory trees](../../docs/reports/s03_homologs/checks/exploratory_tree_method.md): `tree_runtime.py` summarises the runtimes, `tree_variants.sh` builds the tree variants (`make tree-variants-s03 FAMILY= ALIGNMENTS= REFERENCE=`), and `compare_trees.py` compares them with the reference family.
- [Domain coverage](../../docs/reports/s03_homologs/checks/domain_coverage.md): `domain_coverage.sh` and `domain_coverage.py` (`make domain-coverage-s03`), and `compare_family_genes.py` for the family before and after the rule change.
- [Family boundary](../../docs/reports/s03_homologs/checks/family_boundary.md): `boundary_margin.py`.

Results of the run used: [report of the homologue search](../../docs/reports/s03_homologs/README.md) (`s03_homologs/20261120T150035Z`).
