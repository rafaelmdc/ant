# Sting and venom (report step 10): sting and venom tip states

Pipeline step `s10_trait_evolution` · In the report: Table S8 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s10_trait_evolution/20261126T010413Z` (commit `9a27e28`, clean working tree, status success), from the coding table `config/sting_traits.tsv` and its sources `config/trait_sources.tsv` after the user's review. Its provenance record is [logs/s10_trait_evolution/20261126T010413Z/provenance.json](../../../logs/s10_trait_evolution/20261126T010413Z/provenance.json). In the proposal this was part 1 of its trait-evolution step: the tip states. The report treats it as step 10, and the ancestral-state reconstruction as step 11 ([report](../s10b_ancestral_states/README.md)).

**Earlier runs.**
- `20261126T004940Z` (commit `23ce89a`, status success) produced the five tables with 2 rows still `draft`; its [provenance record](../../../logs/s10_trait_evolution/20261126T004940Z/provenance.json) stays committed.
- `20261126T001754Z` (commit `a29ce23`, status success) produced the five tables after the first part of the review, with 9 rows still `draft`; its [provenance record](../../../logs/s10_trait_evolution/20261126T001754Z/provenance.json) stays committed.
- `20261121T201742Z` (commit `1b962bd`, status success) produced the five tables from the table before the user's review, with all 56 rows `draft`; its [provenance record](../../../logs/s10_trait_evolution/20261121T201742Z/provenance.json) stays committed.
- `20261121T194252Z` (commit `0f4276e`, status success) produced the five tables from the table before the user's review decisions of 21 November (no dolichoderine sting state, 19 uniform sting tips); its [provenance record](../../../logs/s10_trait_evolution/20261121T194252Z/provenance.json) stays committed.
- `20261121T192557Z` (commit `c3560ae`, status success) produced the same five tables from the table before the final-review fixes; its [provenance record](../../../logs/s10_trait_evolution/20261121T192557Z/provenance.json) stays committed.

**Method and decisions:** [PDR, rules for trait coding](../../decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10) and the [s10 README](../../../scripts/s10_trait_evolution/README.md).

**Status: 56 rows reviewed, 0 draft.** The user checked every state against its sources (24–25 November 2026; see Review below). Every row is `reviewed`.

## Summary

- **Coverage.** The 56 ants are coded for both characters from 69 sources. The sting is known for 49 ants and venom chemistry for 25.
- **Evidence level.**
  - Sting: 24 species-level, 22 genus-level, 3 subfamily-level, 7 `unknown`.
  - Chemistry: 17 species-level, 8 genus-level, 31 `unknown`.
- **Two-state codes.** Three, all in the sting: `reduced|lost` in *Linepithema humile* (species-level) and *Tapinoma melanocephalum* (subfamily-level), and `functional|reduced` in *Acromyrmex echinatior* (genus-level). No chemistry tip has two states.
- **Sting by subfamily.**
  - `lost`: all 11 Formicinae (6 species-level).
  - `reduced`: 7 ants. One is at species level: *Monomorium pharaonis* (Myrmicinae). Four are at genus level: *Dorylus orientalis* (Dorylinae), the two *Atta* and *Cyphomyrmex costatus* (Myrmicinae). Two are at subfamily level: *Iridomyrmex anceps* and *Liometopum microcephalum* (Dolichoderinae).
  - `functional`: 28 ants in 10 subfamilies: all known Paraponerinae, Ponerinae, Pseudomyrmecinae and Myrmeciinae (11), *Leptanilla* (Leptanillinae), *Proceratium* and *Probolomyrmex* (Proceratiinae), *Stigmatomma* and *Mystrium* (Amblyoponinae), *Cerapachys* and *Ooceraea biroi* (Dorylinae), *Typhlomyrmex* (Ectatomminae) and 9 Myrmicinae. *Acromyrmex* is `functional|reduced`.
  - Dolichoderinae: all four have a sting state. *Iridomyrmex* and *Liometopum* are `reduced` and *Tapinoma* is `reduced|lost`, all three from the subfamily statement of Wheeler (1910); *L. humile* is `reduced|lost` at species level.
- **Chemistry by subfamily.**
  - `formic_acid`: 10 of 11 Formicinae (6 species-level).
  - `protein`: 12 ants: Leptanillinae (1, genus level), Paraponerinae (1), Ponerinae (2), Pseudomyrmecinae (3), Myrmeciinae (2) and Myrmicinae (3).
  - `alkaloid`: *Solenopsis invicta* and *Monomorium pharaonis*, both at species level.
  - `non_venom_defence`: *L. humile* only (Dolichoderinae).
  - 15 of 20 Myrmicinae are `unknown`.
- **Whole subfamilies.** Every subfamily has a known state for at least one character. Paraponerinae, Pseudomyrmecinae and Myrmeciinae (6 ants) are known for both in every ant.
- **Matrices.** Each character has a tip-probability matrix (56 rows) and a species-only version, in which the genus-level tips and the subfamily-level tips are `unknown`. The species-only matrices have 32 uniform sting tips (7 in the full matrix) and 39 uniform chemistry tips (31).

## Methods

**Coding rules.** The rules were decided by the user on 21 November 2026 ([PDR, rules for trait coding](../../decision-record.md#sting-and-venom-coding-rules-report-step-10-pipeline-s10)).
- Sting: `functional`, the sting is present and used to pierce and inject; `reduced`, the sting is present but vestigial, or cannot pierce, or is used only to smear or daub; `lost`, there is no sting (for example an acidopore in its place).
- Chemistry: `protein`, venom mainly peptides and proteins; `alkaloid`, venom dominated by alkaloids (piperidines, pyrrolidines, indolizidines, and others); `formic_acid`, venom dominated by formic acid; `non_venom_defence`, the venom gland is reduced and the main chemical defence comes from another gland (for example pygidial-gland iridoids). The fourth chemistry state was added by user decision on 21 November 2026.
- Level: each state comes from evidence on the species (`species`) or on a congener (`genus`), and the level is recorded. The first rule asked for a congener's state only when the literature describes the genus as uniform. That uniformity condition was not applied to 24 of the 30 genus-level states; the user decided to keep them (21 November 2026), so all 30 are labelled `genus` and the species-only matrices leave them out.
- Subfamily exception: the sting of Dolichoderinae, and only that, may be coded from a subfamily-wide statement, labelled `subfamily` (user decision, 21 November 2026; `SUBFAMILY_EXCEPTIONS` in `traits.py`). No species- or genus-level source calls the dolichoderine sting vestigial, so without the exception sting reduction has almost no tips. A species-level source that disagrees is kept, which makes the tip two-state. The species-only matrices leave these states out. Elsewhere a subfamily-wide statement is never used.
- A tip is `unknown`, one state, or two states `a|b` when the evidence does not settle between them.
- A known state needs at least one source, with a DOI or URL, and a short evidence text, usually a quote. A state with no source stays `unknown`.

**Search procedure.** Each ant was searched in this order:
1. Species-level evidence: venom proteomics or chemistry, sting morphology or behaviour.
2. If none was found, the genus. The state is then coded at genus level, and the evidence cell names the congeners it comes from. For the dolichoderine sting only, a subfamily-wide statement was then accepted (level `subfamily`).
3. Every source was opened before it was cited (DOI landing page, full text, or abstract where only the abstract could be reached; the citation or evidence cell says so). The evidence cell quotes the passage used.
4. Split evidence gave a two-state code, explained in the evidence cell.
5. With nothing at these levels, the tip was coded `unknown`, with no level or source.

The table was coded in three batches (the three dolichoderine sting rows were recoded afterwards, after the user's decision on the subfamily exception): A, Formicinae and Dolichoderinae (15 ants); B, Myrmicinae (20); C, the other ten subfamilies (21). A separate reviewer checked each batch against its sources (that every source exists, that each quote is verbatim, and that each state and level follows the rules), and the batch was corrected before the next one. These checks are not the second-person review of the rules.

**Review.** The user checked the table one judgement at a time, a character of one ant (112 in all), against the evidence and its sources, and either agreed (70), asked for a fix (26) or was unsure (16). Most fixes and unsure judgements proposed a source for an `unknown` tip. Each proposed source was opened before it was coded, and only text found in it was quoted; the user supplied the papers that could not be reached online, and decided that *Liometopum* chemistry stays `unknown` (no source known). The rules were applied as written, with these decisions of the user (25 November 2026):
- A trail pheromone made by the poison gland (the attines, *Pheidole*, *Cardiocondyla*) says nothing about what the venom is, so those tips stay `unknown`.
- Chemicals of other glands (pygidial or anal gland, Dufour's gland) code `non_venom_defence` only where a source also shows the venom gland reduced; otherwise the tip stays `unknown`. No new chemistry state was added.
- Subfamily-wide evidence stays limited to the dolichoderine sting, so subfamily-wide venom statements (Ponerinae, Amblyoponinae, Ectatomminae, Dorylinae) and a venom gene in a genome do not code a tip.
- *Tapinoma* venom glands that are "short, bulbous" are not a reduced gland, so its chemistry is `unknown`.
- A taxonomic description of the worker's sting as well developed, large or relatively large is read as `functional` (*Proceratium*, *Probolomyrmex*, *Mystrium*, *Cardiocondyla*, *Typhlomyrmex*). It is not extended to a sting that a source only measures (*Stictoponera*). This reading was decided after the evidence was seen (post hoc).
- *M. pharaonis* chemistry moves from genus to species level, on the alkaloids of its own poison gland.

## Results

### States by subfamily

Counts of ants per state; the number of genus-level or subfamily-level tips is in parentheses. Subfamilies are in table order. The same counts, by level, are in [summary.tsv](tables/summary.tsv).

**Sting**

| Subfamily | Ants | `functional` | `reduced` | `lost` | `functional\|reduced` | `reduced\|lost` | `unknown` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Leptanillinae | 1 | 1 (1 genus) |  |  |  |  |  |
| Proceratiinae | 2 | 2 (1 genus) |  |  |  |  |  |
| Amblyoponinae | 2 | 2 (1 genus) |  |  |  |  |  |
| Paraponerinae | 1 | 1 |  |  |  |  |  |
| Ponerinae | 5 | 5 (2 genus) |  |  |  |  |  |
| Dorylinae | 3 | 2 (1 genus) | 1 (1 genus) |  |  |  |  |
| Pseudomyrmecinae | 3 | 3 |  |  |  |  |  |
| Myrmeciinae | 2 | 2 |  |  |  |  |  |
| Dolichoderinae | 4 |  | 2 (2 subfamily) |  |  | 2 (1 subfamily) |  |
| Formicinae | 11 |  |  | 11 (5 genus) |  |  |  |
| Ectatomminae | 2 | 1 (1 genus) |  |  |  |  | 1 |
| Myrmicinae | 20 | 9 (5 genus) | 4 (3 genus) |  | 1 (1 genus) |  | 6 |
| **All** | **56** | **28** (12 genus) | **7** (4 genus, 2 subfamily) | **11** (5 genus) | **1** (1 genus) | **2** (1 subfamily) | **7** |

**Chemistry**

| Subfamily | Ants | `protein` | `alkaloid` | `formic_acid` | `non_venom_defence` | `unknown` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Leptanillinae | 1 | 1 (1 genus) |  |  |  |  |
| Proceratiinae | 2 |  |  |  |  | 2 |
| Amblyoponinae | 2 |  |  |  |  | 2 |
| Paraponerinae | 1 | 1 |  |  |  |  |
| Ponerinae | 5 | 2 (1 genus) |  |  |  | 3 |
| Dorylinae | 3 |  |  |  |  | 3 |
| Pseudomyrmecinae | 3 | 3 (1 genus) |  |  |  |  |
| Myrmeciinae | 2 | 2 (1 genus) |  |  |  |  |
| Dolichoderinae | 4 |  |  |  | 1 | 3 |
| Formicinae | 11 |  |  | 10 (4 genus) |  | 1 |
| Ectatomminae | 2 |  |  |  |  | 2 |
| Myrmicinae | 20 | 3 | 2 |  |  | 15 |
| **All** | **56** | **12** (4 genus) | **2** | **10** (4 genus) | **1** | **31** |

### The 56 ants

In table order, which is the order of the matrix rows. A dash is an empty cell: an `unknown` state has no level and no source. The evidence text and review status of each row are in [config/sting_traits.tsv](../../../config/sting_traits.tsv), and each source key is cited under Sources.

| Dataset | Species | Subfamily | Sting | Level | Chemistry | Level | Sources (sting; chemistry) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GAGA-0392 | *Leptanilla sp.* | Leptanillinae | `functional` | genus | `protein` | genus | `masuko_1990`; `billen_2022` |
| GAGA-0537 | *Proceratium cf. bruelheidei* | Proceratiinae | `functional` | species | `unknown` | – | `staab_2018`; – |
| GAGA-0580 | *Probolomyrmex sp.* | Proceratiinae | `functional` | genus | `unknown` | – | `hitagarcia_2014`; – |
| GAGA-0391 | *Stigmatomma sp.* | Amblyoponinae | `functional` | genus | `unknown` | – | `traniello_1982`, `esteves_2016`; – |
| GAGA-0404 | *Mystrium camillae* | Amblyoponinae | `functional` | species | `unknown` | – | `eguchi_2014`; – |
| GAGA-0552 | *Paraponera clavata* | Paraponerinae | `functional` | species | `protein` | species | `schmidt_2019`, `aili_2020`; `aili_2020`, `touchard_2024b` |
| NCBI-0007 | *Dinoponera quadriceps* | Ponerinae | `functional` | species | `protein` | species | `torres_2014`; `ceolinmariano_2019`, `torres_2014` |
| NCBI-0009 | *Harpegnathos saltator* | Ponerinae | `functional` | species | `unknown` | – | `dejean_2025`, `nie_2021`; – |
| NCBI-0011 | *Odontomachus brunneus* | Ponerinae | `functional` | genus | `protein` | genus | `larabee_2015`, `kazuma_2017`, `schmidt_2019`; `kazuma_2017`, `touchard_2024b` |
| GAGA-0025 | *Megaponera analis* | Ponerinae | `functional` | species | `unknown` | – | `schmidt_2019`, `dejean_2025`; – |
| GAGA-0352 | *Leptogenys diminuta* | Ponerinae | `functional` | genus | `unknown` | – | `schmidt_2019`, `dejean_2025`; – |
| GAGA-0379 | *Cerapachys sulcinodis* | Dorylinae | `functional` | genus | `unknown` | – | `general_2012`; – |
| GAGA-0534 | *Dorylus orientalis* | Dorylinae | `reduced` | genus | `unknown` | – | `touchard_2016`, `borowiec_2016`; – |
| NCBI-0001 | *Ooceraea biroi* | Dorylinae | `functional` | species | `unknown` | – | `li_2025`; – |
| GAGA-0343 | *Pseudomyrmex spinicola* | Pseudomyrmecinae | `functional` | species | `protein` | genus | `whitehead_2014`; `touchard_2014`, `touchard_2024b` |
| GAGA-0365 | *Tetraponera rufonigra* | Pseudomyrmecinae | `functional` | species | `protein` | species | `potiwat_2015`, `naephrai_2026`; `naephrai_2026`, `naephrai_2021`, `touchard_2016` |
| GAGA-0517 | *Myrmecia pilosula* | Myrmeciinae | `functional` | species | `protein` | species | `nixon_2020`, `schmidt_2019`, `taylor_2015`; `nixon_2020`, `touchard_2016` |
| GAGA-0522 | *Myrmecia croslandi 2n=4* | Myrmeciinae | `functional` | species | `protein` | genus | `taylor_2015`, `schmidt_2019`; `nixon_2020`, `dejean_2025` |
| NCBI-0010 | *Linepithema humile* | Dolichoderinae | `reduced\|lost` | species | `non_venom_defence` | species | `salado_2021`, `llopart_2023`; `welzel_2018`, `salado_2021` |
| GAGA-0337 | *Tapinoma melanocephalum* | Dolichoderinae | `reduced\|lost` | subfamily | `unknown` | – | `wheeler_1910`, `macgown_2016`; – |
| GAGA-0363 | *Iridomyrmex anceps* | Dolichoderinae | `reduced` | subfamily | `unknown` | – | `wheeler_1910`; – |
| GAGA-0528 | *Liometopum microcephalum* | Dolichoderinae | `reduced` | subfamily | `unknown` | – | `wheeler_1910`; – |
| NCBI-0005 | *Camponotus floridanus* | Formicinae | `lost` | species | `formic_acid` | species | `tragust_2020`, `hermann_1968`; `tragust_2020`, `koch_2026`, `koch_2025` |
| GAGA-0024 | *Lasius flavus s1* | Formicinae | `lost` | species | `formic_acid` | species | `wang_2023`; `koch_2025`, `pull_2018`, `wang_2023` |
| NCBI-0008 | *Formica exsecta* | Formicinae | `lost` | genus | `formic_acid` | species | `tragust_2020`; `koch_2025` |
| GAGA-0341 | *Nylanderia fulva* | Formicinae | `lost` | species | `formic_acid` | species | `horn_2013`; `chen_2013` |
| GAGA-0336 | *Oecophylla smaragdina* | Formicinae | `lost` | species | `formic_acid` | species | `koch_2025`; `koch_2025`, `kempraj_2020`, `mekonnen_2021` |
| GAGA-0354 | *Cataglyphis aenescens* | Formicinae | `lost` | genus | `formic_acid` | genus | `amor_2014`; `nowbahari_2009`, `koch_2025` |
| GAGA-0306 | *Stictoponera bicolor* | Ectatomminae | `unknown` | – | `unknown` | – | –; – |
| GAGA-0234 | *Typhlomyrmex rogenhoferi* | Ectatomminae | `functional` | genus | `unknown` | – | `lacau_2008`; – |
| NCBI-0002 | *Solenopsis invicta* | Myrmicinae | `functional` | species | `alkaloid` | species | `chen_2023`, `schmidt_2019`; `chen_2023` |
| NCBI-0012 | *Pogonomyrmex barbatus* | Myrmicinae | `functional` | species | `protein` | species | `williams_1965`, `schmidt_2019`; `williams_1965`, `robinson_2024` |
| GAGA-0028 | *Myrmica rubra* | Myrmicinae | `functional` | species | `protein` | species | `hurka_2022`, `schmidt_2019`; `hurka_2022`, `heep_2019` |
| GAGA-0333 | *Tetramorium bicarinatum* | Myrmicinae | `functional` | genus | `protein` | species | `robinson_2023`, `ascoet_2023`; `touchard_2024`, `touchard_2018` |
| GAGA-0245 | *Monomorium pharaonis* | Myrmicinae | `reduced` | species | `alkaloid` | species | `legakis_1979`; `legakis_1979`, `wang_2015`, `jones_1984`, `jones_2003` |
| NCBI-0014 | *Wasmannia auropunctata* | Myrmicinae | `functional` | species | `unknown` | – | `rosselli_2017`; – |
| GAGA-0080 | *Pheidole pallidula* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| GAGA-0014 | *Acromyrmex echinatior* | Myrmicinae | `functional\|reduced` | genus | `unknown` | – | `camargo_2007`; – |
| NCBI-0003 | *Atta cephalotes* | Myrmicinae | `reduced` | genus | `unknown` | – | `hermann_1970`, `blum_1964`; – |
| NCBI-0004 | *Atta colombica* | Myrmicinae | `reduced` | genus | `unknown` | – | `hermann_1970`, `blum_1964`; – |
| NCBI-0017 | *Trachymyrmex cornetzi* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| NCBI-0016 | *Trachymyrmex septentrionalis* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| NCBI-0015 | *Trachymyrmex zeteki* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| NCBI-0006 | *Cyphomyrmex costatus* | Myrmicinae | `reduced` | genus | `unknown` | – | `blum_1964`; – |
| GAGA-0515 | *Cardiocondyla obscurior* | Myrmicinae | `functional` | genus | `unknown` | – | `macgown_2016b`; – |
| GAGA-0224 | *Temnothorax americanus* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| GAGA-0223 | *Temnothorax longispinosus* | Myrmicinae | `functional` | genus | `unknown` | – | `pamminger_2011`, `seifert_2014`; – |
| GAGA-0510 | *Temnothorax nylanderi* | Myrmicinae | `functional` | genus | `unknown` | – | `seifert_2014`, `pamminger_2011`; – |
| NCBI-0013 | *Vollenhovia emeryi* | Myrmicinae | `unknown` | – | `unknown` | – | –; – |
| GAGA-0199 | *Anoplolepis gracilipes* | Formicinae | `lost` | species | `formic_acid` | species | `ndaba_2023`; `lee_2021`, `koch_2025` |
| GCF_003070985.1 | *Temnothorax curvispinosus* | Myrmicinae | `functional` | genus | `unknown` | – | `pamminger_2011`, `seifert_2014`; – |
| GCF_025532165.1 | *Camponotus vicinus* | Formicinae | `lost` | genus | `formic_acid` | genus | `hermann_1968`, `tragust_2020`; `hermann_1968`, `koch_2026` |
| GCF_021464435.1 | *Cataglyphis hispanica* | Formicinae | `lost` | genus | `formic_acid` | genus | `amor_2014`; `nowbahari_2009`, `koch_2025` |
| GCF_030449975.1 | *Polyergus mexicanus* | Formicinae | `lost` | genus | `formic_acid` | genus | `trager_2013`; `koch_2025` |
| GCF_030444845.1 | *Prenolepis imparis* | Formicinae | `lost` | species | `unknown` | – | `sorrells_2011`; – |
| GCF_002006095.1 | *Pseudomyrmex gracilis* | Pseudomyrmecinae | `functional` | species | `protein` | species | `schmidt_2019`; `touchard_2014`, `touchard_2024b` |

### Matrices

| Matrix | Rows | Uniform tips | Two-state tips | One-state tips |
| --- | ---: | ---: | ---: | ---: |
| [sting_matrix.tsv](tables/sting_matrix.tsv) | 56 | 7 | 3 | 46 |
| [sting_matrix_species_only.tsv](tables/sting_matrix_species_only.tsv) | 56 | 32 | 1 | 23 |
| [chemistry_matrix.tsv](tables/chemistry_matrix.tsv) | 56 | 31 | 0 | 25 |
| [chemistry_matrix_species_only.tsv](tables/chemistry_matrix_species_only.tsv) | 56 | 39 | 0 | 17 |

In the species-only sting matrix, `reduced` is carried by two tips: *M. pharaonis* (`reduced`) and *L. humile* (0.5 `reduced`, 0.5 `lost`). The other 6 `reduced` tips are genus-level (4) or subfamily-level (2), and *Acromyrmex* (0.5 `functional`, 0.5 `reduced`) is genus-level.

## Interpretation

Each point is read from the evidence column of [config/sting_traits.tsv](../../../config/sting_traits.tsv).

**What the table can carry.**
- **The formicine sting loss and formic acid are well coded.** 10 of 11 Formicinae are `lost` and 10 of 11 `formic_acid`, 6 of each at species level, from acidopore descriptions, dissections and formic-acid measurements.
- **The stinging lineages are well coded.** All 11 known stings in Paraponerinae, Ponerinae, Pseudomyrmecinae and Myrmeciinae are `functional`, 9 at species level, and all 8 known venoms in these subfamilies are `protein`. The review added a `functional` sting in six cryptic lineages: *Leptanilla* (prey stung until paralysed, in *L. japonica*), *Proceratium*, *Probolomyrmex*, *Mystrium*, *Cerapachys* and *Typhlomyrmex*, and a `protein` venom in *Leptanilla*.
- **The dolichoderine sting rests on a 1910 subfamily statement** (below). All 4 Dolichoderinae have a sting state, but 3 of them come from that statement, and only 2 are `reduced` alone.
- **Three coding decisions were taken after the evidence was seen** (post hoc): keeping the genus-level states coded without a statement that the genus is uniform and the dolichoderine subfamily exception (user decisions of 21 November 2026), and reading a well-developed sting in a taxonomic description as `functional` (25 November 2026). The exception was made because, without it, sting reduction has almost no tips. A reduced state that the reconstruction infers for the dolichoderine ancestor with the full matrix therefore restates the subfamily statement rather than testing it; the species-only matrices, in which these tips are `unknown`, show what species-level evidence alone supports.

**Where genus-level evidence carries the coding.** 22 sting and 8 chemistry tips are genus-level. Six of them rest on a statement about the whole genus (*Dorylus orientalis*, the two *Atta*, *Cerapachys*, *Cardiocondyla* and *Typhlomyrmex*). The other 24 rest on one or more congeners named in the evidence cell, without a statement that the genus is uniform. The user decided to keep them, labelled `genus`; the species-only matrices test the effect.

**Caveats, by lineage.**
- **Dolichoderinae, the sting-reduction lineage of the proposal.**
  - The sting of *Iridomyrmex anceps*, *Liometopum microcephalum* and *Tapinoma melanocephalum* is coded under the user's subfamily exception (21 November 2026), from one sentence in the diagnosis of the subfamily in Wheeler (1910, p. 142): "Sting very small (except in Aneuretus), vestigial, but not transformed into an organ to support the orifice of the vesicle." This is a 1910 subfamily diagnosis, not an observation of these species. Modern diagnoses of the subfamily could not be opened, so the statement was not checked against them. A later subfamily account, Collingwood (1979, *Fauna Entomologica Scandinavica* 8: 32–33, [doi:10.5281/zenodo.6283721](https://doi.org/10.5281/zenodo.6283721)), says "The sting is vestigial or absent". It is looser than the 1910 wording, and under the rules it would code `reduced|lost`, so it was not used for coding. The two ants with no other source are `reduced`; *Tapinoma* is `reduced|lost` because MacGown & Whitehouse (2016) write "sting lacking" for the species, and that species-level source disagrees with the subfamily statement.
  - No genus- or species-level source calls a dolichoderine sting vestigial. *L. humile* is `reduced|lost` at species level because its two sources disagree: "lacks a functional sting" (Salado et al. 2021) against "does not have a stinger" (Llopart et al. 2023).
  - *Tapinoma* chemistry is `unknown` after the review. It had been `non_venom_defence`, from its pygidial-gland alarm-defence secretion (Tomalski et al. 1987) and from Billen & Taylor (1993) describing dolichoderine venom glands, *Tapinoma* among them, as "short, bulbous"; the user judged that a short, bulbous gland is not a reduced one.
  - Two points rest on subfamily-wide wording. The *L. humile* sting, coded at species level, rests partly on Salado et al. (2021) restating a subfamily generalisation: "like other Dolichoderinae, lacks a functional sting associated with poison gland (Billen 1986)". The reduced-gland half of *L. humile* chemistry is inferred from Salado et al.'s "instead" ("most defensive secretions come from the extremely large pygidial gland instead").
  - The proposal expected sting reduction once in the sample, in Dolichoderinae; the PDR now leaves the number of events to the reconstruction ([Interpretation limits](../../decision-record.md#interpretation-limits), revised 21 November 2026). With the exception, two dolichoderines are `reduced` alone and two more carry `reduced` as one of two states. The table also codes `reduced` in *Dorylus* and in the myrmicines *Atta*, *Cyphomyrmex* (genus level) and *Monomorium pharaonis* (species level), so the reduction is not confined to Dolichoderinae. `lost` is coded in Formicinae, and as one of two states in *Tapinoma* and *L. humile*.
- **Formicinae, the sting-loss lineage.**
  - All 11 stings are `lost`. The *Polyergus mexicanus* sting is coded indirectly, at genus level: Trager (2013) measures the gaster "to the tip of the acidopore". The *Prenolepis imparis* chemistry is `unknown`: the hydrocarbons reported for it are not shown to be the venom.
  - *Polyergus* `formic_acid` (genus) is a weak call: *P. rufescens* has 0.5% formic acid of body weight, and Koch et al. (2025) say mandible-fighting species have "only small amounts". It is the only venom constituent reported.
  - *Oecophylla smaragdina* `formic_acid` (species) rests on Koch et al. (2025) Tab. 1 (9.7–43.7% by caste), while the poison-gland GC-MS of Kempraj et al. (2020) reported mostly undecane and no formic acid. The evidence cell keeps `formic_acid` because hexane GC-MS is unlikely to recover formic acid and the scheme has no hydrocarbon state.
- **Myrmicinae.**
  - 6 of 20 stings are `unknown`: the three *Trachymyrmex*, *Pheidole pallidula*, *Temnothorax americanus* and *Vollenhovia emeryi*. *Acromyrmex* is `functional|reduced` at genus level: in *A. subterraneus brunneus* the sting apparatus is complete, but "its primary function is for pheromone deposition on the trail" (Camargo et al. 2007), and piercing was not studied. *Atta* (2) and *Cyphomyrmex* are `reduced` at genus level, from *A. texana* (Hermann et al. 1970) and *C. rimosus* (Blum et al. 1964). The *Pheidole* sources show the sting extruded while laying a trail, not piercing; the *T. americanus* source says it "uses the Dufour's gland secretion to divert host aggression".
  - *M. pharaonis* has a `reduced` sting at species level: Legakis (1979) found it "does not use its sting for stinging its enemies", with barbs that "have almost disappeared". Its chemistry is `alkaloid` at species level, because its own poison gland holds the monomorine alkaloids; whether they dominate the venom is shown only in the congener *M. minimum*, and the genus is not uniform (Jones et al. 2003 found no alkaloids in two African species).
  - 15 of 20 chemistry tips are `unknown`, so the myrmicine shift between `protein` and `alkaloid` rests on 5 tips. In the attines, *Pheidole* and *Cardiocondyla*, the poison-gland chemistry studied is a trail pheromone.
- **The other subfamilies.**
  - The *Myrmecia croslandi* sting is species-level from Taylor (2015), a taxonomic paper whose abstract names *M. croslandi* among the six jack-jumpers and says their sting-injected venom can cause anaphylaxis. It is a blanket statement, not an observation of *M. croslandi*.
  - The *Ooceraea biroi* sting is `functional` from scored stinging attempts (Li et al. 2025). Piercing was not measured.
  - *Myrmecia pilosula*: Taylor (2015) split the species complex, and older venom studies may include the split-off species. Whether the cited studies and the GAGA sample are *M. pilosula* in the strict sense was not checked.
  - `protein` dominance is inferred, not measured, for *Pseudomyrmex gracilis* (peptides identified, venom cytolytic), *P. spinicola* (genus, from congeners) and *Odontomachus brunneus* (genus, "ponericins are very prevalent" in congeners).
  - *Tetraponera rufonigra* is `protein` at species level, but its genus is not uniform: the evidence cites tetraponerine alkaloids in another *Tetraponera* (Touchard et al. 2016 Table 4).
  - Most of the new cryptic stings rest on morphology alone: "Sting large and extended" in *Proceratium bruelheidei* (Staab et al. 2018; the GAGA sample is *P.* cf. *bruelheidei*), "Sting well developed and very long" in three Malagasy *Probolomyrmex* (Hita Garcia & Fisher 2014), "sting well developed" in *Mystrium camillae* (Eguchi et al. 2014, read from a screenshot of the text that the user supplied) and the *Cerapachys* genus account (General & Alpert 2012), which describes prey that "they sting"; that account predates the division of *Cerapachys* by Borowiec (2016). *Typhlomyrmex* is `functional` at genus level from the genus diagnosis of Lacau et al. (2008), "aiguillon bien développé mais court", and their statement that females use the venom apparatus to paralyse prey. The *Leptanilla* venom is `protein` at genus level, inferred from the ultrastructure of the venom gland of *L. clypeata* (Billen et al. 2022), not from an analysis of the venom. The *Stictoponera* sting, and the chemistry of the other cryptic taxa, are `unknown`.

**Kept `unknown` by the user's decision.** *Stictoponera* sting: Kugler (1991) studied only Neotropical *Gnamptogenys*, with no *Stictoponera* species. Casadei-Ferreira et al. (2025) scanned the stingers of three *Stictoponera* species and class the genus among predatory lineages, but do not describe its sting as well developed or used. The user declined to extend the reading of morphology to it (no further post hoc decision).

**Proposed sources that did not code a state.** *Harpegnathos* chemistry stays `unknown`: Haight (2012) says the venom "has not yet been characterized chemically" and is "at least partly proteinaceous", which is not mainly protein. *Iridomyrmex* chemistry stays `unknown`: the paper supplied (Salado et al. 2023) is on the Argentine ant and does not mention *I. anceps*, and no source shows its venom gland reduced. *Liometopum* chemistry stays `unknown` by the user's decision. The *Pheidole* and *T. americanus* stings stay `unknown` (above). Leads the user noted but did not propose as changes: Kugler (1978) on the attine sting apparatus, and subfamily-wide venom accounts.

**What the unknowns mean for the reconstruction.**
- An `unknown` tip enters the phytools reconstruction with a uniform prior (1/3 per sting state, 1/4 per chemistry state). It adds no information on its own state; the model infers it from the tree and from rates estimated on the known tips. 7 sting tips and 31 chemistry tips are uniform.
- Nodes whose descendants in the sample are all `unknown` are reconstructed from the model and the root prior, not from data. This holds for Proceratiinae, Amblyoponinae, Dorylinae and Ectatomminae on chemistry.
- Chemistry has 4 states and few tips for two of them (2 `alkaloid`, 1 `non_venom_defence`), so rates into and out of those states will be poorly estimated.
- **The species-only matrices give a sensitivity check.** They turn the 22 genus-level and 3 subfamily-level sting tips and the 8 genus-level chemistry tips into uniform priors. A node whose reconstructed state changes between the full and the species-only matrix rests on genus- or subfamily-level evidence. On species-level evidence alone, `reduced` survives in *M. pharaonis* and as half of *L. humile*.

## Files

- [tables/sting_matrix.tsv](tables/sting_matrix.tsv) and [tables/chemistry_matrix.tsv](tables/chemistry_matrix.tsv): `dataset_id` and the probability of each state, one row per ant.
- [tables/sting_matrix_species_only.tsv](tables/sting_matrix_species_only.tsv) and [tables/chemistry_matrix_species_only.tsv](tables/chemistry_matrix_species_only.tsv): the same, with genus-level and subfamily-level states as `unknown`.
- [tables/summary.tsv](tables/summary.tsv): tips by `character`, `subfamily`, `state` and `level`.
- The coding table and its sources stay in `config/`: [sting_traits.tsv](../../../config/sting_traits.tsv) (states, levels, source keys, evidence text and status) and [trait_sources.tsv](../../../config/trait_sources.tsv) (DOI, URL and citation of each source).

## Sources

All 69 sources of [config/trait_sources.tsv](../../../config/trait_sources.tsv), with their source key. Tomalski et al. (1987) and Billen & Taylor (1993) are no longer cited, since the *Tapinoma* chemistry they supported is now `unknown`.

- Aili SR, Touchard A, Hayward R, Robinson SD, Pineda SS, Lalagüe H, Mrinalini, Vetter I, Undheim EAB, Kini RM, Escoubas P, Padula MP, Myers GSA, Nicholson GM (2020) An integrated proteomic and transcriptomic analysis reveals the venom complexity of the bullet ant Paraponera clavata. Toxins 12(5): 324. [doi:10.3390/toxins12050324](https://doi.org/10.3390/toxins12050324) (`aili_2020`)
- Amor F, Ortega P (2014) Cataglyphis tartessica sp.n., a new ant species (Hymenoptera: Formicidae) in south-western Spain. Myrmecological News 19: 125-132 (DOI is the Zenodo deposit; worker description read in the Plazi treatment). [doi:10.5281/zenodo.19105](https://doi.org/10.5281/zenodo.19105) · [full text](https://treatment.plazi.org/id/0381406C-3614-484C-FF67-032FE7A9FA82) (`amor_2014`)
- Ascoët S, Touchard A, Téné N, Lefranc B, Leprince J, Paquet F, Jouvensal L, Barassé V, Treilhou M, Billet A, Bonnafé E (2023) The mechanism underlying toxicity of a venom peptide against insects reveals how ants are master at disrupting membranes. iScience 26(3): 106157. [doi:10.1016/j.isci.2023.106157](https://doi.org/10.1016/j.isci.2023.106157) (`ascoet_2023`)
- Billen J, Vanelderen N, Ito F (2022) Survey of the exocrine glands in workers of the ant Leptanilla clypeata. Insectes Sociaux 69: 215-228. [doi:10.1007/s00040-022-00861-9](https://doi.org/10.1007/s00040-022-00861-9) (`billen_2022`)
- Blum MS, Moser JC, Cordero AD (1964) Chemical releasers of social behavior. II. Source and specificity of the odor trail substances in four attine genera (Hymenoptera: Formicidae). Psyche 71(1): 1-7. [doi:10.1155/1964/82896](https://doi.org/10.1155/1964/82896) · [full text](https://archive.org/download/biostor-174661/biostor-174661.pdf) (`blum_1964`)
- Borowiec M (2016) Generic revision of the ant subfamily Dorylinae (Hymenoptera, Formicidae). ZooKeys 608: 1-280. [doi:10.3897/zookeys.608.9427](https://doi.org/10.3897/zookeys.608.9427) (`borowiec_2016`)
- Camargo RS, Forti LC, de Matos CAO, Verza SS (2007) Description and morphometry of the sting apparatus in the three worker casts of Acromyrmex subterraneus brunneus (Formicidae, Attini). Sociobiology 50(3): 1097-1105 (read in the copy supplied by the user; the repository record is restricted). [URL](https://acervodigital.unesp.br/handle/11449/69979) (`camargo_2007`)
- Ceolin Mariano DO, de Oliveira ÚC, Zaharenko AJ, Pimenta DC, Rádis-Baptista G, Prieto-da-Silva ÁRB (2019) Bottom-up proteomic analysis of polypeptide venom components of the giant ant Dinoponera quadriceps. Toxins 11(8): 448. [doi:10.3390/toxins11080448](https://doi.org/10.3390/toxins11080448) (`ceolinmariano_2019`)
- Chen J (2023) Chemistry and functions of imported fire ant venom. Toxins 15(8): 489. [doi:10.3390/toxins15080489](https://doi.org/10.3390/toxins15080489) (`chen_2023`)
- Chen J, Rashid T, Feng G, Zhao L, Oi D, Drees BM (2013) Defensive chemicals of tawny crazy ants, Nylanderia fulva (Hymenoptera: Formicidae) and their toxicity to red imported fire ants, Solenopsis invicta (Hymenoptera: Formicidae). Toxicon 76: 160-166. [doi:10.1016/j.toxicon.2013.09.018](https://doi.org/10.1016/j.toxicon.2013.09.018) (`chen_2013`)
- Dejean A, Cerdá X, Orivel J, Azémar F, Wild AL, Corbara B, Touchard A (2025) The predatory behavior of ants: an impressive panoply of morphological adaptations. Insect Science 33(4): 1256-1284 (published online 24 June 2025). [doi:10.1111/1744-7917.70088](https://doi.org/10.1111/1744-7917.70088) (`dejean_2025`)
- Eguchi K, Bui TV, Yamane S (2014) Generic synopsis of the Formicidae of Vietnam (Insecta: Hymenoptera), Part II: Cerapachyinae, Aenictinae, Dorylinae, Leptanillinae, Amblyoponinae, Ponerinae, Ectatomminae and Proceratiinae. Zootaxa 3860(1). [doi:10.11646/zootaxa.3860.1.1](https://doi.org/10.11646/zootaxa.3860.1.1) (`eguchi_2014`)
- Esteves F, Fisher B (2016) Taxonomic revision of Stigmatomma Roger (Hymenoptera: Formicidae) in the Malagasy region. Biodiversity Data Journal 4: e8032. [doi:10.3897/bdj.4.e8032](https://doi.org/10.3897/bdj.4.e8032) (`esteves_2016`)
- General DM, Alpert GD (2012) A synoptic review of the ant genera (Hymenoptera, Formicidae) of the Philippines. ZooKeys 200: 1-111. [doi:10.3897/zookeys.200.2447](https://doi.org/10.3897/zookeys.200.2447) (`general_2012`)
- Heep J, Klaus A, Kessel T, Seip M, Vilcinskas A, Skaljac M (2019) Proteomic analysis of the venom from the ruby ant Myrmica rubra and the isolation of a novel insecticidal decapeptide. Insects 10(2): 42 (abstract only read). [doi:10.3390/insects10020042](https://doi.org/10.3390/insects10020042) (`heep_2019`)
- Hermann HR, Blum MS (1968) The hymenopterous poison apparatus. VI. Camponotus pennsylvanicus (Hymenoptera: Formicidae). Psyche 75(3): 216-227. [doi:10.1155/1968/70198](https://doi.org/10.1155/1968/70198) · [full text](http://psyche.entclub.org/75/75-216.html) (`hermann_1968`)
- Hermann HR, Moser JC, Hunt AN (1970) The hymenopterous poison apparatus. X. Morphological and behavioral changes in Atta texana (Hymenoptera: Formicidae). Annals of the Entomological Society of America 63(6): 1552-1558 (read in the USDA Treesearch scan). [doi:10.1093/aesa/63.6.1552](https://doi.org/10.1093/aesa/63.6.1552) · [full text](https://research.fs.usda.gov/treesearch/22402) (`hermann_1970`)
- Hita Garcia F, Fisher BL (2014) Taxonomic revision of the cryptic ant genus Probolomyrmex Mayr (Hymenoptera, Formicidae, Proceratiinae) in Madagascar. Deutsche Entomologische Zeitschrift 61(1): 65-76. [doi:10.3897/dez.61.7634](https://doi.org/10.3897/dez.61.7634) (`hitagarcia_2014`)
- Horn KC, Eubanks MD, Siemann E (2013) The effect of diet and opponent size on aggressive interactions involving Caribbean crazy ants (Nylanderia fulva). PLoS ONE 8(6): e66912. [doi:10.1371/journal.pone.0066912](https://doi.org/10.1371/journal.pone.0066912) (`horn_2013`)
- Hurka S, Brinkrolf K, Özbek R, Förster F, Billion A, Heep J, Timm T, Lochnit G, Vilcinskas A, Lüddecke T (2022) Venomics of the Central European myrmicine ants Myrmica rubra and Myrmica ruginodis. Toxins 14(5): 358. [doi:10.3390/toxins14050358](https://doi.org/10.3390/toxins14050358) (`hurka_2022`)
- Jones TH, Highet RJ, Blum MS, Fales HM (1984) (5Z,9Z)-3-alkyl-5-methylindolizidines from Solenopsis (Diplorhoptrum) species. Journal of Chemical Ecology 10(8): 1233-1249 (abstract only read). [doi:10.1007/BF00988551](https://doi.org/10.1007/BF00988551) (`jones_1984`)
- Jones TH, Zottig VE, Robertson HG, Snelling RR (2003) The venom alkaloids from some African Monomorium species. Journal of Chemical Ecology 29(12): 2721-2727 (abstract only read). [doi:10.1023/B:JOEC.0000008015.42254.c3](https://doi.org/10.1023/B:JOEC.0000008015.42254.c3) (`jones_2003`)
- Kazuma K, Masuko K, Konno K, Inagaki H (2017) Combined venom gland transcriptomic and venom peptidomic analysis of the predatory ant Odontomachus monticola. Toxins 9(10): 323. [doi:10.3390/toxins9100323](https://doi.org/10.3390/toxins9100323) (`kazuma_2017`)
- Kempraj V, Park SJ, De Faveri S, Taylor PW (2020) Overlooked scents: chemical profile of soma, volatile emissions and trails of the green tree ant, Oecophylla smaragdina. Molecules 25(9): 2112. [doi:10.3390/molecules25092112](https://doi.org/10.3390/molecules25092112) (`kempraj_2020`)
- Koch L, Andreotti S, Schubert M, Liebhart E, Zürbig AM, Gatzki J, et al., Niedermeyer THJ, Tragust S (2026) Beyond formic acid: peptides in carpenter ant venoms aid in disease protection. Science Advances 12(20): eaed4078. [doi:10.1126/sciadv.aed4078](https://doi.org/10.1126/sciadv.aed4078) (`koch_2026`)
- Koch L, Niedermeyer THJ, Tragust S (2025) Acid reign: formicine ants and their venoms. Myrmecological News 35: 1-27. [doi:10.25849/myrmecol.news_035:001](https://doi.org/10.25849/myrmecol.news_035:001) (`koch_2025`)
- Lacau S, Villemant C, Jahyny B, Delabie JHC (2008) Typhlomyrmex Mayr, 1862: un genre méconnu de petites fourmis cryptiques et prédatrices (Ectatomminae: Typhlomyrmecini). In: Jiménez E, Fernández F, Arias TM, Lozano-Zambrano FH (eds) Sistemática, biogeografía y conservación de las hormigas cazadoras de Colombia. Instituto de Investigación de Recursos Biológicos Alexander von Humboldt, Bogotá. ISBN 978-958-8343-18-1 (no DOI; read in the copy supplied by the user). [URL](https://search.worldcat.org/search?q=bn:9789588343181) (`lacau_2008`)
- Larabee FJ, Suarez AV (2015) Mandible-powered escape jumps in trap-jaw ants increase survival rates during predator-prey encounters. PLOS ONE 10(5): e0124871. [doi:10.1371/journal.pone.0124871](https://doi.org/10.1371/journal.pone.0124871) (`larabee_2015`)
- Lee CC, Chiu MC, Shih CH, Yang CCS, Liu HC, Lin CC (2021) The role of anthropogenic disturbance and invasion of yellow crazy ant in a recent decline of land crab population. Scientific Reports 11: 12234. [doi:10.1038/s41598-021-91732-z](https://doi.org/10.1038/s41598-021-91732-z) (`lee_2021`)
- Legakis A (1979) Aspects of chemical communication in Pharaoh's ant, Monomorium pharaonis (L.). PhD thesis, University of Southampton. [URL](https://eprints.soton.ac.uk/id/eprint/402371/1/79154655.pdf) (`legakis_1979`)
- Li Z, Wang Q, Knebel D, Veit D, Ulrich Y (2025) Division of labour in colony defence in a clonal ant. Philosophical Transactions of the Royal Society B 380(1922): 20230270. [doi:10.1098/rstb.2023.0270](https://doi.org/10.1098/rstb.2023.0270) (`li_2025`)
- Llopart JP, Alvarez-Blanco P, Moreira-Demarco L, Bang A, Angulo E, Maneyro R (2023) Testing the novel weapons hypothesis of the Argentine ant venom on amphibians. Toxins 15(4): 235. [doi:10.3390/toxins15040235](https://doi.org/10.3390/toxins15040235) (`llopart_2023`)
- MacGown JA (2016) Cardiocondyla obscurior Wheeler, 1929. Ants (Formicidae) of the Southeastern United States, Mississippi Entomological Museum, Mississippi State University (uploaded 2009, last updated 17 August 2016). [URL](https://mississippientomologicalmuseum.org.msstate.edu/Researchtaxapages/Formicidaepages/genericpages/Cardiocondyla_obscurior.html) (`macgown_2016b`)
- MacGown JA, Whitehouse RJ (2016) Tapinoma melanocephalum (Fabricius, 1793). Ants (Formicidae) of the Southeastern United States, Mississippi Entomological Museum, Mississippi State University (uploaded 2009, last updated 25 April 2016). [URL](https://mississippientomologicalmuseum.org.msstate.edu/Researchtaxapages/Formicidaepages/genericpages/Tapinoma.melanocephalum.htm) (`macgown_2016`)
- Masuko K (1990) Behavior and ecology of the enigmatic ant Leptanilla japonica Baroni Urbani (Hymenoptera: Formicidae: Leptanillinae). Insectes Sociaux 37(1): 31-57. [doi:10.1007/BF02223813](https://doi.org/10.1007/BF02223813) (`masuko_1990`)
- Mekonnen B, Cheseto X, Pirk C, Yusuf A, Ekesi S, Deletre E, Torto B (2021) Re-analysis of abdominal gland volatilome secretions of the African weaver ant, Oecophylla longinoda (Hymenoptera: Formicidae). Molecules 26(4): 871. [doi:10.3390/molecules26040871](https://doi.org/10.3390/molecules26040871) (`mekonnen_2021`)
- Naephrai S, Khacha-ananda S, Pitchakarn P, Jaikang C (2021) Composition and acute inflammatory response from Tetraponera rufonigra venom on RAW 264.7 macrophage cells. Toxins 13(4): 257. [doi:10.3390/toxins13040257](https://doi.org/10.3390/toxins13040257) (`naephrai_2021`)
- Naephrai S, Tran HNT, Durek T, Touchard A, Schendel V, Atherton W, Vetter I, Prangkio P, Robinson SD (2026) Venom composition of the ant Tetraponera rufonigra reveals insights into the evolution of dimeric ant venom peptides. Cellular and Molecular Life Sciences 83: 311. [doi:10.1007/s00018-026-06293-z](https://doi.org/10.1007/s00018-026-06293-z) (`naephrai_2026`)
- Ndaba A, Munyai TC, Mbanyana N, van Noort S, Janion-Scheepers C (2023) Now you see me, now you don't: verifying the absence of alien invasive yellow crazy ant Anoplolepis gracilipes in South Africa. Frontiers in Insect Science 3: 1176810. [doi:10.3389/finsc.2023.1176810](https://doi.org/10.3389/finsc.2023.1176810) (`ndaba_2023`)
- Nie L, Zhao F, Chen Y, Xiao Q, Pan Z, Ran H, Xu Y (2021) Prey status affects paralysis investment in the ponerine ant Harpegnathos venator. Insects 13(1): 26. [doi:10.3390/insects13010026](https://doi.org/10.3390/insects13010026) (`nie_2021`)
- Nixon SA, Dekan Z, Robinson SD, Guo S, Vetter I, Kotze AC, Alewood PF, King GF, Herzig V (2020) It takes two: dimerization is essential for the broad-spectrum predatory and defensive activities of the venom peptide Mp1a from the jack jumper ant Myrmecia pilosula. Biomedicines 8(7): 185. [doi:10.3390/biomedicines8070185](https://doi.org/10.3390/biomedicines8070185) (`nixon_2020`)
- Nowbahari E, Scohier A, Durand JL, Hollis KL (2009) Ants, Cataglyphis cursor, use precisely directed rescue behavior to free entrapped relatives. PLoS ONE 4(8): e6573. [doi:10.1371/journal.pone.0006573](https://doi.org/10.1371/journal.pone.0006573) (`nowbahari_2009`)
- Pamminger T, Scharf I, Pennings PS, Foitzik S (2011) Increased host aggression as an induced defense against slave-making ants. Behavioral Ecology 22(2): 255-260. [doi:10.1093/beheco/arq191](https://doi.org/10.1093/beheco/arq191) (`pamminger_2011`)
- Potiwat R, Sitcharungsi R (2015) Ant allergens and hypersensitivity reactions in response to ant stings. Asian Pacific Journal of Allergy and Immunology 33(4): 267-275. PMID 26708389. [URL](https://apjai-journal.org/wp-content/uploads/2016/10/2AntallergensAPJAIVol33No4December2015P267-1.pdf) (`potiwat_2015`)
- Pull CD, Ugelvig LV, Wiesenhofer F, Grasse AV, Tragust S, Schmitt T, Brown MJF, Cremer S (2018) Destructive disinfection of infected brood prevents systemic disease spread in ant colonies. eLife 7: e32073. [doi:10.7554/eLife.32073](https://doi.org/10.7554/eLife.32073) (`pull_2018`)
- Robinson SD, Deuis JR, Niu P, Touchard A, Mueller A, Schendel V, Brinkwirth N, King GF, Vetter I, Schmidt JO (2024) Peptide toxins that target vertebrate voltage-gated sodium channels underly the painful stings of harvester ants. Journal of Biological Chemistry 300(1): 105577. [doi:10.1016/j.jbc.2023.105577](https://doi.org/10.1016/j.jbc.2023.105577) (`robinson_2024`)
- Robinson SD, Deuis JR, Touchard A, Keramidas A, Mueller A, Schroeder CI, Barassé V, Walker AA, Brinkwirth N, Jami S, Bonnafé E, Treilhou M, Undheim EAB, Schmidt JO, King GF, Vetter I (2023) Ant venoms contain vertebrate-selective pain-causing sodium channel toxins. Nature Communications 14: 2977. [doi:10.1038/s41467-023-38839-1](https://doi.org/10.1038/s41467-023-38839-1) (`robinson_2023`)
- Rosselli D, Wetterer JK (2017) Stings of the ant Wasmannia auropunctata (Hymenoptera: Formicidae) as cause of punctate corneal lesions in humans and other animals. Journal of Medical Entomology 54(6): 1783-1785 (abstract only read). [doi:10.1093/jme/tjx167](https://doi.org/10.1093/jme/tjx167) (`rosselli_2017`)
- Salado I, Álvarez-Blanco P, Boulay R, Blight O, Abril S, Cerdá X, Angulo E (2021) Do defensive compounds affect the success of invasion of the Argentine ant? Research Square preprint (published 2023 in Chemoecology 33: 17-27; only the preprint was read). [doi:10.21203/rs.3.rs-708420/v1](https://doi.org/10.21203/rs.3.rs-708420/v1) (`salado_2021`)
- Schmidt JO (2019) Pain and lethality induced by insect stings: an exploratory and correlational study. Toxins 11(7): 427. [doi:10.3390/toxins11070427](https://doi.org/10.3390/toxins11070427) (`schmidt_2019`)
- Seifert B, Kleeberg I, Feldmeyer B, Pamminger T, Jongepier E, Foitzik S (2014) Temnothorax pilagens sp. n. - a new slave-making species of the tribe Formicoxenini from North America (Hymenoptera, Formicidae). ZooKeys 368: 65-77. [doi:10.3897/zookeys.368.6423](https://doi.org/10.3897/zookeys.368.6423) (`seifert_2014`)
- Sorrells TR, Kuritzky LY, Kauhanen PG, Fitzgerald K, Sturgis SJ, Chen J, et al. (2011) Chemical defense by the native winter ant (Prenolepis imparis) against the invasive Argentine ant (Linepithema humile). PLoS ONE 6(4): e18717. [doi:10.1371/journal.pone.0018717](https://doi.org/10.1371/journal.pone.0018717) (`sorrells_2011`)
- Staab M, Hita Garcia F, Liu C, Xu Z-H, Economo EP (2018) Systematics of the ant genus Proceratium Roger (Hymenoptera, Formicidae, Proceratiinae) in China - with descriptions of three new species based on micro-CT enhanced next-generation-morphology. ZooKeys 770: 137-192. [doi:10.3897/zookeys.770.24908](https://doi.org/10.3897/zookeys.770.24908) (`staab_2018`)
- Taylor RW (2015) Ants with attitude: Australian jack-jumpers of the Myrmecia pilosula species complex, with descriptions of four new species (Hymenoptera: Formicidae: Myrmeciinae). Zootaxa 3911(4): 493-520. [doi:10.11646/zootaxa.3911.4.2](https://doi.org/10.11646/zootaxa.3911.4.2) (`taylor_2015`)
- Torres AFC, Huang C, Chong C-M, Leung SW, Prieto-da-Silva ÁRB, Havt A, Quinet YP, Martins AMC, Lee SMY, Rádis-Baptista G (2014) Transcriptome analysis in venom gland of the predatory giant ant Dinoponera quadriceps: insights into the polypeptide toxin arsenal of hymenopterans. PLoS ONE 9(1): e87556. [doi:10.1371/journal.pone.0087556](https://doi.org/10.1371/journal.pone.0087556) (`torres_2014`)
- Touchard A, Aili SR, Fox EGP, Escoubas P, Orivel J, Nicholson GM, Dejean A (2016) The biochemical toxin arsenal from ant venoms. Toxins 8(1): 30. [doi:10.3390/toxins8010030](https://doi.org/10.3390/toxins8010030) (`touchard_2016`)
- Touchard A, Barassé V, Malgouyre JM, Treilhou M, Klopp C, Bonnafé E (2024) The genome of the ant Tetramorium bicarinatum reveals a tandem organization of venom peptides genes allowing the prediction of their regulatory and evolutionary profiles. BMC Genomics 25: 84. [doi:10.1186/s12864-024-10012-y](https://doi.org/10.1186/s12864-024-10012-y) (`touchard_2024`)
- Touchard A, Labrière N, Roux O, Petitclerc F, Orivel J, Escoubas P, Koh JMS, Nicholson GM, Dejean A (2014) Venom toxicity and composition in three Pseudomyrmex ant species having different nesting modes. Toxicon 88: 67-76. [doi:10.1016/j.toxicon.2014.05.022](https://doi.org/10.1016/j.toxicon.2014.05.022) (`touchard_2014`)
- Touchard A, Robinson SD, Lalagüe H, Ascoët S, Billet A, Dejean A, Téné NJ, Petitclerc F, Troispoux V, Treilhou M, Bonnafé E, Vetter I, Vizueta J, Moreau CS, Orivel J, Tysklind N (2024) Adaptive trade-offs between vertebrate defence and insect predation drive Amazonian ant venom evolution. Proceedings of the Royal Society B 291(2035): 20242184. [doi:10.1098/rspb.2024.2184](https://doi.org/10.1098/rspb.2024.2184) · [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11576106/) (`touchard_2024b`)
- Touchard A, Téné N, Song PCT, Lefranc B, Leprince J, Treilhou M, Bonnafé E (2018) Deciphering the molecular diversity of an ant venom peptidome through a venomics approach. Journal of Proteome Research 17(10): 3503-3516 (abstract only read). [doi:10.1021/acs.jproteome.8b00452](https://doi.org/10.1021/acs.jproteome.8b00452) (`touchard_2018`)
- Trager JC (2013) Global revision of the dulotic ant genus Polyergus (Hymenoptera: Formicidae, Formicinae, Formicini). Zootaxa 3722(4): 501-548. [doi:10.11646/zootaxa.3722.4.5](https://doi.org/10.11646/zootaxa.3722.4.5) (`trager_2013`)
- Tragust S, Herrmann C, Häfner J, Braasch R, Tilgen C, Hoock M, Milidakis MA, Gross R, Feldhaar H (2020) Formicine ants swallow their highly acidic poison for gut microbial selection and control. eLife 9: e60287. [doi:10.7554/eLife.60287](https://doi.org/10.7554/eLife.60287) (`tragust_2020`)
- Traniello JFA (1982) Population structure and social organization in the primitive ant Amblyopone pallipes (Hymenoptera: Formicidae). Psyche 89(1-2): 65-80. [doi:10.1155/1982/79349](https://doi.org/10.1155/1982/79349) · [full text](https://groups.csail.mit.edu/mac/projects/psyche/89/89-065.html) (`traniello_1982`)
- Wang B, Xiao Q, Li X, Wang J, Zhu J (2023) Proteinaceous venom expression of the yellow meadow ant, Lasius flavus (Hymenoptera: Formicidae). Toxins 15(2): 106. [doi:10.3390/toxins15020106](https://doi.org/10.3390/toxins15020106) (`wang_2023`)
- Wang L, Chen J (2015) Fatty amines from little black ants, Monomorium minimum, and their biological activities against red imported fire ants, Solenopsis invicta. Journal of Chemical Ecology 41(8): 708-715 (abstract only read). [doi:10.1007/s10886-015-0609-3](https://doi.org/10.1007/s10886-015-0609-3) (`wang_2015`)
- Welzel KF, Lee SH, Dossey AT, Chauhan KR, Choe DH (2018) Verification of Argentine ant defensive compounds and their behavioral effects on heterospecific competitors and conspecific nestmates. Scientific Reports 8: 1477. [doi:10.1038/s41598-018-19435-6](https://doi.org/10.1038/s41598-018-19435-6) (`welzel_2018`)
- Wheeler WM (1910) Ants: their structure, development and behavior. New York: Columbia University Press. [doi:10.5962/bhl.title.1937](https://doi.org/10.5962/bhl.title.1937) · [full text](https://archive.org/details/antstheirstructu00whee) (`wheeler_1910`)
- Whitehead SR, Reid E, Sapp J, Poveda K, Royer AM, Posto AL, Kessler A (2014) A specialist herbivore uses chemical camouflage to overcome the defenses of an ant-plant mutualism. PLoS ONE 9(7): e102604. [doi:10.1371/journal.pone.0102604](https://doi.org/10.1371/journal.pone.0102604) (`whitehead_2014`)
- Williams MW, Williams CS (1965) Toxicity of ant venom, further studies of the venom from Pogonomyrmex barbatus. Proceedings of the Society for Experimental Biology and Medicine 119(2): 344-346. [doi:10.3181/00379727-119-30175](https://doi.org/10.3181/00379727-119-30175) (`williams_1965`)
