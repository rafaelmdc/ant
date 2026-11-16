# Changelog

Project-level record of decisions, data work and documentation changes. Newest entries first. Commit hashes link each entry to the Git history; the [decision record](PDR.md) and [issue tree](https://github.com/rafaelmdc/ant/issues/1) hold the detail.

## Under discussion

**Combine Rafael's GAGA sample with the proposal's RefSeq ants (full union).** Not adopted, and no repository data has been changed. The idea:

- Keep the v2 proposal's 31 RefSeq ants and 4 hymenopteran outgroups as the core, unchanged.
- Add the 25 ants from the 38-ant GAGA sample that the proposal does not include. The other 13 GAGA-sample ants are already among the 31, so the union has **56 ants**.
- None of the 25 added ants has a RefSeq annotation. Since 16 Nov their **GAGA annotations can be downloaded from ERDA**: proteins, CDS, gene annotation and genome (see 2026-11-16 below). They can therefore go through the plan's annotation-based steps like the RefSeq ants. A miniprot fallback is not needed.

To decide: whether to adopt the union in full or only a subset. Also how to handle the two annotation sources. RefSeq gene models (31 ants) and GAGA gene models (25 ants) were built with different pipelines, so an absent gene may partly reflect the pipeline. One way to measure this: the 13 shared ants have both annotations, so their copy counts can be compared directly.

## 2026-11-16

### Decided: changes to the agreed plan
- **The plan now covers four gene families: Ag5, PLA1, hyaluronidase and DPP-IV**, the four with validated references in [data/references](data/references/README.md). This changes the v2 proposal, which had Ag5 plus PLA1 as an optional second family; the PDF itself has not been edited. Steps 3–9 run separately for each family, and Step 11 compares all four families instead of only Ag5 and PLA1. Search queries: Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169 and Ves v 3 B1A4F7 ([queries/all_queries.faa](data/references/queries/all_queries.faa)). The optional supporting references (P49369, P49370, *Dinoponera* XP_014469499.1 and XP_014479089.1) are also available. Domains to confirm in Step 3: CAP PF00188 for Ag5; Lipase PF00151 for PLA1; Glyco_hydro_56 PF01630 for hyaluronidase; DPPIV_N PF00930 plus Peptidase_S9 PF00326 for DPP-IV.

### Decided
- **The v2 proposal ([Ag5_ants_proposal_v2.pdf](docs/proposals/Ag5_ants_proposal_v2.pdf)) is the agreed project plan.** All three group members agree. It replaces the working scope in [PDR.md](PDR.md):
  - RefSeq-annotated genomes only: 31 ants plus *Vespula vulgaris*, *Polistes canadensis*, *Apis mellifera* and *Nasonia vitripennis* as outgroups. *Drosophila* is no longer the outgroup.
  - Gene families: see the four-family change above, which replaces the proposal's Ag5 plus optional PLA1.
  - Steps 1–11 and their methods are fixed as written in the proposal. That includes reconciliation (Notung and GeneRax), genome checks of inferred losses, and ancestral-state reconstruction, which are now core work rather than optional extensions.

### Checked
- The proposal's seed proteins match the references already validated in [data/references](data/references/README.md) exactly:
  - Sol i 3, `NP_001291520.1` = UniProt P35778 (234 aa), recorded earlier as an alias.
  - *S. invicta* PLA1 precursor, `NP_001291510.1` = UniProt Q68KK0, Sol i 1 (346 aa); confirmed identical on 16 Nov.
- **13 ants appear in both the 38-ant GAGA sample and the proposal's 31 RefSeq ants.** Download links for these were already verified (see [download_manifest.tsv](data/inventory/download_manifest.tsv)).
- **25 of the proposal's 31 ants are in GAGA's 163-genome inventory**, so they appear on the published dated tree used for the Step 7 comparison. GAGA lists *Mycetomoellerius zeteki* as NCBI-0015 under its older name, *Trachymyrmex zeteki*. The 6 that are not in the inventory: *Temnothorax curvispinosus*, *Camponotus vicinus*, *Cataglyphis hispanica*, *Polyergus mexicanus*, *Prenolepis imparis* and *Pseudomyrmex gracilis*.
- None of the 25 GAGA-only ants in the 38-ant sample has a RefSeq-annotated genome. Checked with the NCBI Datasets API on 16 Nov, filtering for RefSeq genomes with annotation; positive controls returned the expected *Pseudomyrmex*, *Cataglyphis* and *Camponotus* records.
- **The GAGA archive on ERDA is reachable again (#19).** On 16 Nov the share link, archive page and DOI all returned HTTP 200 in under 3 s; they had timed out on 5 Nov.
  - The archive's `01_Genome_and_annotations/` folder has one bundle per dataset (`<ID>_<species>.tar.gz`).
  - **All 38 proposed ants have a bundle**, and each returned HTTP 200 to a HEAD request; together about 5.2 GB.
  - Streaming and listing the *Myrmecia pilosula* bundle (GAGA-0517) showed: protein, CDS and gene annotation files, both in full and with one representative isoform per gene (`*_noparpse_representative.*`); the soft-masked genome; and the repeat annotation.
  - Nothing was downloaded into the repository.
  - Reran `scripts/inventory/check_inventory_urls.py`: **all 85 links in [url_checks.tsv](data/inventory/url_checks.tsv) now work**, up from 83 on 5 Nov, and all 38 proposed ants have a genome download. The two ERDA rows changed from timed out to available; every other row changed only its check timestamp. The per-species bundles are not yet in the download manifest, so the script does not check them.
  - The archive also contains GAGA's orthogroups, species trees, BUSCO alignments and an orthology set that includes eight Apoidea outgroups (folders `04_Orthology` and `05_Phylogeny`).

### Still to update
- [PDR.md](PDR.md), [README.md](README.md), the [proposal review note](docs/proposals/README.md) and open issues #4, #5 and #13–#19 still describe the earlier *Drosophila* outgroup, GAGA-first sampling and optional reconciliation. Their four-family scope and [config/families.tsv](config/families.tsv) already match the plan. Update them once the open question above is settled.
- [download_manifest.tsv](data/inventory/download_manifest.tsv) still has blank original-annotation fields, and the generated `study_protein_cds_gff_download_status` column still reads "direct file paths unverified". Add the bundle paths and record checksums when the bundles are downloaded (pilot retrieval, #13).

### Updated
- Documentation now says the GAGA archive is reachable: [README.md](README.md), [docs/gaga_inventory.md](docs/gaga_inventory.md) (new section on the ERDA bundles, with the download URL pattern and contents), [data/README.md](data/README.md), [data/inventory/README.md](data/inventory/README.md) and [analysis/test_run/README.md](analysis/test_run/README.md). [PDR.md](PDR.md) gets a dated 16 Nov note; its 5 Nov entries are left as history.
- Analysis status: no genomes downloaded, BUSCO not run, no environment set up, no searches run. In the proposal's timeline, Steps 1–2 (week 1) are outstanding.

## 2026-11-05

### Added
- Project decision record, archived initial 14-ant RefSeq candidate shortlist with wasp/bee outgroups (`38d1f98`, Rafael).
- **GAGA inventory.** All 163 study datasets, matched to the dated reference tree and the orthology species list. Includes assembly statistics, the authors' protein BUSCO values and links to the NCBI projects. Proposed a 38-ant sample covering all 12 available subfamilies and a 6-ant pilot (`b088349`, `79b49c7`, `1a38a63`, Rafael). See [docs/gaga_inventory.md](docs/gaga_inventory.md).
- **Download-link checks.** 83 of 85 links work. Every proposed ant has a working genome download, and 13 ants plus *Drosophila* have full protein, CDS, annotation and genome downloads. The two failures are the ERDA archive links (#19).
- **Reference proteins.** Four default search queries, one per family (Sol i 3 P35778, Sol i 1 Q68KK0, Api m 2 Q08169, Ves v 3 B1A4F7), plus four optional supporting references, with checksums and quality checks. Two incomplete or conflicting *Dinoponera* models are excluded and kept for audit (`132aa73`, Rafael). See [data/references/README.md](data/references/README.md).
- Ad hoc pilot guide and run template; plan for a later modular Nextflow workflow (`3ed1718`, Rafael).
- Updated proposal v2, replacing v1 (still in Git history) (`9f99cdb`, João).

### Fixed
- Some genome fields had picked up CDS files, because `_cds_from_genomic.fna.gz` also ends in `_genomic.fna.gz`. Corrected the manifests, and the inventory script now rejects CDS or transcript files in genome fields (`1a38a63`).

### Changed
- Recorded how proposal v2 differs from the working decision record and left them for group review (`d1d798d`). Moved the documentation under `docs/` (`5edc6eb`, `1965b5b`).
