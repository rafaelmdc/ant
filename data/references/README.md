# Validated protein references

> **Scope update, 16 November 2026:** the project now follows proposal v2 with 56 ants (GAGA annotations where available), hymenopteran outgroups (*Drosophila* dropped), and Ag5 and PLA1 as the core families. See the [decision record](../../docs/decision-record.md). The 38-ant sample, six-ant pilot and *Drosophila* records below are kept as the 5 November working record.

Issue #3 covers reference retrieval and validation only. No BLAST search, new domain search, signal-peptide prediction, alignment or proteomics analysis was run.

The default set contains **four protein queries: one per gene family**. Four additional validated references are kept separately as optional support. These are extra examples of the same four families, not four additional target genes.

## Default queries and optional supporting references

| Family | Default query | Species | Length | Optional supporting reference | Length |
| --- | --- | --- | ---: | --- | ---: |
| Ag5 | [P35778, Sol i 3](https://www.uniprot.org/uniprotkb/P35778/entry) | Solenopsis invicta | 234 aa | XP_014469499.1, Dinoponera quadriceps | 231 aa |
| PLA1 | [Q68KK0, Sol i 1](https://www.uniprot.org/uniprotkb/Q68KK0/entry) | Solenopsis invicta | 346 aa | P49369, Vespula vulgaris | 336 aa |
| Hyaluronidase | [Q08169, Api m 2](https://www.uniprot.org/uniprotkb/Q08169/entry) | Apis mellifera | 382 aa | P49370, Vespula vulgaris | 331 aa |
| DPP-IV | [B1A4F7, Ves v 3](https://www.uniprot.org/uniprotkb/B1A4F7/entry) | Vespula vulgaris | 776 aa | XP_014479089.1, Dinoponera quadriceps | 773 aa |

The four defaults are reviewed UniProt proteins supported by published venom evidence. Their protein-existence status is evidence at protein level. The two retained Dinoponera references are full-length **predicted genomic models** associated with the published venom study; they are labelled accordingly rather than treated as independently characterised allergens or enzymes.

The bee and wasp sequences are reference queries, not additions to the selected ant sample. *Apis* and *Vespula* are also outgroup genomes in the agreed plan, so their venom references help with rooting.

## Anchors for Step 3

Added 19 November 2026 for the Step 3 family definition ([PDR, Step 3 rules](../../docs/decision-record.md#homologue-search-and-family-delimitation-rules-report-steps-34-pipeline-s03)). In the exploratory tree, a family is the smallest group containing all its in-anchors and none of its out-anchors. Sol i 3 and Sol i 1 are also the default BLAST queries; the other anchors are used only in that tree. They are listed in [config/families.tsv](../../config/families.tsv) and written to [anchors/](anchors/).

| Family | Role | Accession | Protein | Species | Length |
| --- | --- | --- | --- | --- | ---: |
| Ag5 | in | P35778 | Sol i 3 (default query) | *Solenopsis invicta* | 234 aa |
| Ag5 | in | Q05110 | Ves v 5 | *Vespula vulgaris* | 227 aa |
| Ag5 | out | P48060 | GLIPR1 | *Homo sapiens* | 266 aa |
| Ag5 | out | Q9H4G4 | GAPR-1 (GLIPR2) | *Homo sapiens* | 154 aa |
| PLA1 | in | Q68KK0 | Sol i 1 (default query) | *Solenopsis invicta* | 346 aa |
| PLA1 | in | P49369 | Ves v 1 (supporting reference) | *Vespula vulgaris* | 336 aa |
| PLA1 | out | P16233 | Pancreatic triacylglycerol lipase | *Homo sapiens* | 465 aa |
| PLA1 | out | P06858 | Lipoprotein lipase | *Homo sapiens* | 475 aa |

- **In-anchors:** one ant and one wasp protein per family, because ant and vespid allergens form separate clades (Baumann et al. 2018).
- **Out-anchors:** vertebrate proteins of the same domain family but outside the venom family. The CAP proteins are from subfamilies separate from Ag5 (Gibbs et al. 2008). The lipases are vertebrate members of the pancreatic lipase gene family, to which venom PLA1s belong (Aoki et al. 2007).
- **Validation:** the five new records (all but the existing Sol i 3, Sol i 1 and Ves v 1) are reviewed UniProt entries saved on 19 November 2026 by `fetch_reference_sources.py`, since replaced by `make fetch-uniprot` (`scripts/s00_preparation/fetch/uniprot.py`), which reproduced the same files byte for byte, and checked like the other references (decisions `in_anchor` / `out_anchor`).
- **Extra domains:** the two human lipases also carry a PLAT domain (PF01477). That does not matter for an anchor.

## Files to use

- [queries/all_queries.faa](queries/all_queries.faa): the four default queries, as four separate FASTA records.
- [queries/ag5.faa](queries/ag5.faa), [queries/pla1.faa](queries/pla1.faa), [queries/hyaluronidase.faa](queries/hyaluronidase.faa), [queries/dpp_iv.faa](queries/dpp_iv.faa): one default reference per family.
- [supporting/all_supporting_queries.faa](supporting/all_supporting_queries.faa): the four optional supporting queries; also available separately by family in that directory.
- [reference_catalog.tsv](reference_catalog.tsv): all 16 retrieved accession records (11 on 5 November 2026, and the five new anchors on 19 November), including versions, sequence hashes, provenance, existing domain annotations and acceptance/exclusion decisions.
- [existing_domain_annotations.tsv](existing_domain_annotations.tsv): annotations already present in NCBI/UniProt records, with coordinates or database cross-references where supplied.
- [sequence_qc.tsv](sequence_qc.tsv): sequence integrity and annotation checks.
- [reference_decisions.tsv](reference_decisions.tsv): reviewable reference-selection decisions used by the preparation script.
- [audit/flagged_candidates.faa](audit/flagged_candidates.faa): the two problematic Dinoponera candidates, excluded from default and supporting queries.
- [audit/duplicate_aliases.faa](audit/duplicate_aliases.faa): the redundant RefSeq Sol i 3 accession.
- [audit/all_retrieved_records.faa](audit/all_retrieved_records.faa): all 16 accession records, including that duplicate alias. [audit/validated_references.faa](audit/validated_references.faa) contains the eight distinct validated references.

The combined files are multi-FASTA collections, not concatenated proteins or alignments. Retain separate family identity during the pilot. Sequences are saved as recorded; no signal peptides, propeptides or uncertain regions have been trimmed or repaired.

## Validation findings

| Candidate | Finding | Decision |
| --- | --- | --- |
| NP_001291520.1 | Exactly identical to reviewed Sol i 3 P35778, including its 234-aa precursor. | Record as an alias; do not duplicate the query. |
| XP_014477282.1 | The 353-aa Dinoponera PLA1 model is explicitly N-terminally incomplete. Its existing domain annotation is a broad alpha/beta-hydrolase assignment. | Preserve for audit. Use complete Sol i 1 as the default PLA1 query. |
| XP_014477391.1 | The retrieved Dinoponera model has 688 aa, a GH56 region and an additional DAN domain. The venom paper describes a 368-aa precursor. | Hold out of query sets pending model/transcript reconciliation. This is not proof of a biological fusion or functional change. |

The paper's accession-to-transcript associations are not enough to establish that the retrieved hyaluronidase model is the described complete venom precursor. No sequence was cropped to manufacture a 368-aa match. These two model questions should be considered during pilot curation (#14).

P49370 is a recorded **mature chain**, so its 331-aa sequence does not start with methionine. It is not rejected for lacking a precursor signal peptide. The other approved references are recorded or predicted precursors.

UniProt also records historical sequence conflicts for P35778 and an erroneous-initiation warning for an alternative genomic translation linked to P49369. The saved canonical sequences are unchanged, and those cautions remain in the catalog.

## What was checked

- Source snapshots match their recorded SHA-256 hashes.
- Requested accession, species and recorded sequence length match the downloaded records.
- UniProt FASTA and JSON sequences agree exactly; the supplied sequence MD5 values match.
- All 16 sequences contain standard amino acids only, without gaps or stop characters.
- The required existing annotations are present: CAP/SCP for Ag5; lipase PF00151 for the complete PLA1 references; GH56 PF01630 for hyaluronidase; DPPIV_N PF00930 and Peptidase_S9 PF00326 for the reviewed DPP-IV reference, with corresponding named regions in the ant model.
- Annotated catalytic positions in the reviewed enzyme references contain the expected residue types. This is a sequence sanity check, not a new enzyme-activity experiment.
- The four default references cover all four families once; the eight validated references are distinct; the alias and two flagged models do not enter query files.

These checks validate suitability as search references. Shared domains alone do not establish venom function, precise substrate specificity, allergenicity or orthology of future hits. In particular, a broad lipase or S9 peptidase hit will require further curation. Some function and active-site annotations in the reviewed entries are inferred by similarity; their evidence codes are retained in the snapshots.

NCBI returned the exact requested accession versions. The catalog does not claim an independently verified live/suppressed status where the retrieved summary did not provide such a field.

## Reproduction and provenance

Run from the repository root:

```sh
make s00   # runs scripts/s00_preparation/prepare_reference_sequences.py
```

The script uses Python's standard library and the committed snapshots, with no network access. It recreates the query, audit, catalog and QC files. Source retrieval URLs, date and hashes are in [../sources/references/sources.json](../sources/references/sources.json). Sequence versions and UniProt entry versions are recorded separately in the catalog. Retrieved: 5 November 2026; the five new anchors, 19 November 2026.

Sources are provided by NCBI RefSeq and the UniProt Consortium; domain annotations and their underlying database attributions are retained in the source records. Literature/registry evidence includes:

- [WHO/IUIS Sol i 3 entry](https://www.allergen.org/viewallergen.php?aid=601).
- [Dinoponera venom study, 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6722740/), especially sections 2.2.1 and 2.2.4–2.2.6.
- [Sol i 1 characterisation](https://pubmed.ncbi.nlm.nih.gov/15753912/).
- [Vespula phospholipase and hyaluronidase sequence study](https://pubmed.ncbi.nlm.nih.gov/8828537/).
- [Bee hyaluronidase sequence and expression study](https://pubmed.ncbi.nlm.nih.gov/7682712/).
- [Api m 5 and Ves v 3 characterisation](https://pubmed.ncbi.nlm.nih.gov/20348419/).

An attempt to retrieve the Dinoponera supplement returned an HTML challenge rather than a valid PDF. It was not used as sequence evidence or stored as a PDF in this repository.
