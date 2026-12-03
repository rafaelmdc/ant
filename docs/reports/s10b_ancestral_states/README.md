# Ancestral states (report step 11): ancestral states of the sting and venom chemistry

Pipeline step `s10b_ancestral_states` · In the report: Figs. 10, A15–A18 · [Guide and glossary](../../README.md#glossary)

**Run.** Produced by run `s10b_ancestral_states/20261129T163044Z` (commit `53bb1f4`, clean working tree, status success), from the reviewed tip states of the trait coding and the species trees. It took about 24 minutes on the laptop. Its provenance record is [logs/s10b_ancestral_states/20261129T163044Z/provenance.json](../../../logs/s10b_ancestral_states/20261129T163044Z/provenance.json).

**Earlier runs, not used.**
- `20261129T161505Z` (commit `199c197`, status failed, exit 143; [provenance record](../../../logs/s10b_ancestral_states/20261129T161505Z/provenance.json)) was stopped from outside during the chemistry fits, when the editor it was started from closed.
- `20261126T213417Z` (commit `d429e9c`, status success; [provenance record](../../../logs/s10b_ancestral_states/20261126T213417Z/provenance.json)) named the tiers *called*, *favoured* and *unresolved*. The user renamed them on 29 November 2026 (PDR, rules for ancestral-state reconstruction); thresholds, models, probabilities and counts are identical in the two runs, and only the tier labels differ.
- `20261126T195252Z` (commit `a111302`, status success; [provenance record](../../../logs/s10b_ancestral_states/20261126T195252Z/provenance.json)). The final review found that it did not record the fitted rates and did not seed the random starts of the fits. Both were corrected, and the node tables now call the state probability `probability`. No rule changed. The two runs give the same models, AICs, node probabilities and tiers. The map-based numbers differ within Monte Carlo error. The only one that crosses a reported value is the median number of losses with species-level tips only, 1 (1–3) in the earlier run and 2 (1–3) here.

**Method and decisions:** [PDR, rules for ancestral-state reconstruction](../../decision-record.md#ancestral-state-rules-report-step-11-pipeline-s10b), set on 26 November 2026 before the step was run, and the [s10b README](../../../scripts/s10b_ancestral_states/README.md). In the proposal this was part 2 of its trait-evolution step; part 1, the tip states, is [the sting and venom coding](../s10_trait_evolution/README.md).

## Summary

- **Model.** The equal-rates model (ER) was selected in all seven runs. For the sting, ER and the ordered model (functional ↔ reduced ↔ lost) fit almost equally well: AIC 44.45 against 44.53, a difference of 0.08. Both have one rate, so the rule took the lower AIC. The data do not distinguish the two.
- **The ancestral ant had a functional sting**: strongly supported, probability 0.993, with the root left open.
- **Every node is strongly supported** in the main sting run (55 of 55 inner nodes, each state at probability ≥ 0.95).
- **One loss.** The sting was lost once in the sample, on the stem of Formicinae (the formicine ancestor is `lost`, probability 0.998). Across the 500 maps, the median number of losses is 1 (95% interval 1–2).
- **Four reductions** (median 4, 95% interval 3–5):
  - on the stem of Dolichoderinae (ancestor `reduced`, probability 0.994);
  - on the stem of the fungus-growing ants sampled (the ancestor of *Cyphomyrmex* and *Acromyrmex*, `reduced`, probability 0.966);
  - in *Dorylus orientalis*;
  - in *Monomorium pharaonis*.
- **Stepping stones: rare.** The median is 0 (95% interval 0–0): under ER the formicine loss is drawn as a direct change in most maps. 12 of 500 maps pass through `reduced` on the way to `lost`.
- **Checks.**
  - With the root fixed as `functional`, and on the ASTRAL tree, every node and every count tested agrees with the main run.
  - With species-level tips only, 9 nodes and the reduction count disagree: the dolichoderine and attine nodes are no longer `reduced`, and reductions fall to 2 (1–3). Three of the four reductions (Dolichoderinae, the attines and *Dorylus*) rest on subfamily- or genus-level evidence.
- **Parsimony** needs 6 steps (one loss at cost 2, four reductions) and gives the same state at every strongly supported node.
- **Venom chemistry** (pipeline Fig. S5; drawn with the gene events as Figs. A17–A18).
  - The ancestral ant had a protein venom (strongly supported, probability 0.994), and formic acid arose on the formicine stem (strongly supported, probability 0.999).
  - The ancestor of *Monomorium* and *Solenopsis* most likely had an `alkaloid` venom (probability 0.928). Dolichoderinae is equivocal: `non_venom_defence`, probability 0.627.
  - 34 nodes are strongly supported, 19 most likely and 2 equivocal.
  - Every check agrees with the main run.

## Methods

**Trees.** The main tree was the species-tree step's concatenated species tree (200 BUSCO genes, LG+F+G4) with its substitution branch lengths. It was rooted on the four outgroups, which were then pruned. They have no sourced sting state, and coding one from memory would break the trait coding's rule against fabrication. ASTRAL gives its terminal branches no lengths. The ASTRAL check therefore used the ASTRAL topology with substitution lengths that IQ-TREE 2.4.0 (Minh et al. 2020) estimated on the same 200-gene supermatrix under the same model.

**Tip states.** The tips are the reviewed states of the trait coding. A tip with two possible states, or `unknown`, allows each of them equally.
- Sting: 28 `functional`, 7 `reduced`, 11 `lost`, two `reduced|lost`, one `functional|reduced` and 7 `unknown`.
- Chemistry: 31 tips are `unknown`.

**Models.** Continuous-time Markov (Mk) models (Lewis 2001) were fitted by maximum likelihood with phytools 2.5-2 (Revell 2024) in R 4.5.3.
- Sting: equal rates (ER, one rate), all rates different (ARD, six rates), and an ordered model in which the sting passes through `reduced` (one rate; no direct change between `functional` and `lost`), as the literature describes sting loss.
- Chemistry: ER and ARD (twelve rates).
- In the main runs, every state was equally likely at the root.
- The lowest AIC won. Among models within 2 units of it, the fewest parameters won, then the lowest AIC.

**Ancestral states.** Each node's exact marginal probabilities came from the selected model. These are probabilities of each state at a node, given the tree, the tip states and the model; they are not p-values, and nothing here is a hypothesis test. A node's state is *strongly supported* when its probability is at least 0.95 and *most likely* from 0.70 to below 0.95; below 0.70 the node is *equivocal*. A most likely state is the one the data lean to, not a strongly supported one. (These tiers were named *called*, *favoured* and *unresolved* until 29 November 2026.)

**Changes.** 500 stochastic maps (Huelsenbeck et al. 2003; Bollback 2006) were drawn from the selected model.
- A *loss* is any change into `lost`, and a *reduction* a change from `functional` to `reduced`.
- A *stepping stone* is a reduction followed by a loss on the same branch.
- Changes on the branch to a tip without one known state were counted apart ("excluded"), because the map's state at that tip is the model's guess.
- Each count is the median and 95% interval over the maps.

**Parsimony.** A Sankoff reconstruction (Sankoff 1975) in phangorn 2.12.1 (Schliep 2011) used the same ordering for the sting: functional ↔ lost costs 2. Chemistry costs were all equal.

**Checks.** Each main run was repeated:
- with the species-level tips only (genus- and subfamily-level tips become `unknown`);
- on the ASTRAL tree;
- for the sting, with the root fixed as `functional`, because ants descend from stinging wasps.

Each check refitted every model. A node *agrees* when the check gives the same state as strongly supported or most likely. A node equivocal in the main run is not tested. A clade missing from the ASTRAL tree is "not in this tree". A count agrees when the main median lies inside the check's 95% interval.

## Results

### Models

The model fits for every run, with each fitted rate, are in [fits.tsv](tables/fits.tsv). The selected ER rate for the sting is 0.825 and for chemistry 0.600, in changes per unit of branch length (substitutions per site). ARD set at least one rate to zero in every run, and in the species-only sting run also one at its upper bound.

| Run | ER (AIC) | ordered (AIC) | ARD (AIC) | Selected |
| --- | ---: | ---: | ---: | --- |
| Sting, main | 44.45 | 44.53 | 50.28 | ER |
| Sting, root `functional` | 42.27 | 42.36 | 48.08 | ER |
| Sting, species-level tips | 25.95 | 29.04 | 32.82 | ER |
| Sting, ASTRAL tree | 44.47 | 44.55 | 50.30 | ER |
| Chemistry, main | 31.45 | | 50.14 | ER |
| Chemistry, species-level tips | 29.98 | | 48.67 | ER |
| Chemistry, ASTRAL tree | 31.48 | | 50.17 | ER |

### Sting: ancestral states

Pipeline Fig. 3 (redrawn as Fig. 10) shows the main run on the species tree alone. Figs. A15–A16 (pipeline Fig. S6) draw the same reconstruction with the Ag5 (Fig. A15) and PLA1 (Fig. A16) duplications and losses of reconciliation and the genome check on the same branches, side by side; the gene trees enter only there, through the reconciliation with the species tree. In the main run all 55 inner nodes are strongly supported. The table gives the stems of the subfamilies and the nodes where the sting changed; every node is in [nodes_sting_main.tsv](tables/nodes_sting_main.tsv).

| Node | Main run | Species-level tips |
| --- | --- | --- |
| Formicidae (all ants) | functional, 0.993, strongly supported | functional, 0.955, strongly supported |
| Formicinae | lost, 0.998, strongly supported | lost, 0.998, strongly supported |
| Dolichoderinae | reduced, 0.994, strongly supported | functional, 0.346, equivocal |
| *Iridomyrmex* + *Linepithema* | reduced, 0.999, strongly supported | lost, 0.382, equivocal |
| *Cyphomyrmex* + *Acromyrmex* (attines) | reduced, 0.966, strongly supported | functional, 0.946, most likely |
| Dorylinae | functional, 0.991, strongly supported | functional, 0.993, strongly supported |
| *Monomorium* + *Solenopsis* | functional, 0.981, strongly supported | functional, 0.984, strongly supported |
| Myrmicinae | functional, 1.000, strongly supported | functional, 1.000, strongly supported |

### Sting: how many changes

Medians and 95% intervals over 500 maps ([counts.tsv](tables/counts.tsv)).

| Run | Losses | Reductions | Stepping stones | Excluded |
| --- | --- | --- | --- | --- |
| Main | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |
| Root `functional` | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |
| Species-level tips | 2 (1–3) | 2 (1–3) | 0 (0–1) | 2 (0–6) |
| ASTRAL tree | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |

Few changes run in the opposite direction. The medians of every change out of `lost`, and of `reduced` back to `functional`, are 0 in every run.

### Agreement with the main run

From [agreement.tsv](tables/agreement.tsv). The excluded line is not tested, because the uncertain tips differ between runs.

| Check | Nodes agree | Nodes disagree | Not in this tree | Not tested | Counts agree |
| --- | ---: | ---: | ---: | ---: | --- |
| Sting, root `functional` | 55 | 0 | 0 | 0 | 9 of 9 |
| Sting, species-level tips | 46 | 9 | 0 | 0 | 7 of 9 |
| Sting, ASTRAL tree | 51 | 0 | 4 | 0 | 9 of 9 |
| Chemistry, species-level tips | 53 | 0 | 0 | 2 | 12 of 12 |
| Chemistry, ASTRAL tree | 49 | 0 | 4 | 2 | 12 of 12 |

**Species-level tips.** The 9 sting nodes that disagree are the three dolichoderine nodes and the six attine nodes. In the main run they are all strongly supported `reduced`. With species-level tips only, the dolichoderine nodes are equivocal and the attine nodes are most likely `functional` (probability 0.896–0.946). The two counts that disagree are the reductions and the functional → reduced changes: 2 (1–3) against 4 (3–5).

These nodes rest on genus- or subfamily-level evidence:
- The dolichoderine states of *Iridomyrmex* and *Liometopum* (`reduced`) and *Tapinoma* (`reduced|lost`) come from the subfamily-wide statement (the one subfamily exception in the trait coding).
- The attine `reduced` states of *Atta* and *Cyphomyrmex* are genus-level.

### Parsimony

The sting needs 6 steps in the main, root and ASTRAL runs and 4 with species-level tips only ([parsimony_sting_main.tsv](tables/parsimony_sting_main.tsv)). In every sting run the most-parsimonious state equals the strongly supported or most likely state at every node tested. Chemistry needs 3 steps. At 10 chemistry nodes with only a most likely state, parsimony allows two states equally, the most likely one and one other: protein or alkaloid in Myrmicinae, protein or non-venom defence in Dolichoderinae.

### Venom chemistry (pipeline Fig. S5)

All nodes are in [nodes_chem_main.tsv](tables/nodes_chem_main.tsv).
- The ancestral ant had a protein venom (probability 0.994, strongly supported).
- Formic acid arose on the formicine stem (probability 0.999, strongly supported).
- The ancestor of *Monomorium* and *Solenopsis* most likely had an `alkaloid` venom (probability 0.928).
- The ancestor of *Iridomyrmex* and *Linepithema* most likely had `non_venom_defence` (probability 0.741). Dolichoderinae as a whole is equivocal (probability 0.627).
- The maps place one change from protein to each of the other three states: median 1 each, with intervals of 1–3, 0–3 and 0–3 in the main run.
- With 31 of 56 tips unknown, 19 nodes have only a most likely state. Every check agrees on every node and count it tests.

### Gene events where the sting and venom changed (Figs. A15–A18)

Figs. A15–A16 draw the sting reconstruction, and Figs. A17–A18 (pipeline Fig. S7) the venom-chemistry reconstruction, with the Ag5 and PLA1 duplications and losses that every analysis of reconciliation and the genome check infers.
- **The formicine stem.** On this branch the sting was lost and formic acid arose.
  - Ag5 has 3 robust losses there: 2 supported by the genomes, 1 unresolved. No formicine keeps an Ag5 copy.
  - PLA1 has no loss there, and every formicine keeps 1–3 copies.
  - The sting loss and the switch to formic acid fall on the same branch, so this sample cannot tell which of them, if either, goes with the loss of Ag5.
- **The ancestor of *Monomorium* and *Solenopsis*, most likely `alkaloid`.** Neither family has a robust loss on this branch. Ag5 has one robust loss on the *M. pharaonis* branch, unresolved by the genomes.

One coincidence on one branch is not a correlation (PDR, interpretation limits), and these figures are descriptive.

## Interpretation

- **The sting was lost once and reduced about four times in this sample.** This answers the PDR's open question, how many independent events the sample holds: more reductions than the proposal's one per subfamily. Each is a separate lineage: Dolichoderinae, the attines, *Dorylus* and *M. pharaonis*. With so few events, the comparison with the Ag5 and PLA1 events in pipeline Fig. 3 stays descriptive; a correlation test is not possible.
- **The loss and the ancestral state are robust.** They do not depend on the root, the species tree or the evidence level.
- **Three of the four reductions rest on indirect evidence.**
  - The dolichoderine reduction restates the subfamily-wide statement coded at its tips (PDR, rules for trait coding).
  - The attine reduction and the one in *Dorylus* rest on genus-level codes.
  - With species-level evidence alone, the dolichoderine and attine nodes are no longer `reduced`, and *Dorylus* becomes `unknown`, so its branch is counted apart.
  - What remains is the reduction in *M. pharaonis*, the one species-level `reduced` tip, and a change somewhere in Dolichoderinae, where *L. humile* is `reduced|lost` at species level.
- **Whether sting loss passes through reduction is not decided by these data.** The ordered model, in which every loss goes through `reduced`, fits as well as ER (ΔAIC 0.08), but ER has fewer constraints and the rule selected it. Under ER the formicine loss is drawn as a direct change in most maps, so the rarity of stepping stones reflects the model chosen, not evidence against an intermediate stage.
- **Venom chemistry is reconstructed only where it is known.** Protein venom is ancestral (strongly supported). Formic acid arose once, on the formicine stem (strongly supported). Most maps also place a single origin of alkaloids (median 1, 95% interval 1–3), but its node has only a most likely state. Dolichoderinae remains equivocal, and most myrmicine nodes have only a most likely state.

### Limitations

- The tree is not dated. Branch lengths are substitutions per site, so rates are per substitution, not per unit time.
- ARD fitted rates at zero in every run, a sign that the data are too few for six or twelve rates. AIC penalised it in every run.
- Changes on terminal branches to tips coded from a congener or from the subfamily count in the main run. The species-level check shows what they contribute.
- **Hemiplasy.** The reconstruction assumes that the sting evolved along the species tree. Where gene trees disagree with the species tree (incomplete lineage sorting), a trait can follow the history of the genes behind it instead, and one change can look like two, or two like one (hemiplasy; Avise & Robinson 2008). The risk is greatest on short branches with discordant genes. The species trees found such branches among the poneroids and at the base of Myrmicinae; no sting change falls on them. The changes inferred here lie on the formicine and dolichoderine stems, on the attine stem and on two terminal branches. The ASTRAL check, on the species tree estimated from gene trees under the coalescent, gives the same result.

## Files

| File | Contents |
| --- | --- |
| [figures/fig_3/](figures/fig_3/) | Pipeline Fig. 3: the sting reconstruction on the species tree, and the tables it was drawn from |
| [figures/fig_s5/](figures/fig_s5/) | Pipeline Fig. S5: the venom-chemistry reconstruction |
| [figures/fig_s7/](figures/fig_s7/) | Figs. A17–A18: the venom-chemistry reconstruction with the Ag5 (a) and PLA1 (b) duplications and losses, as separate panels and side by side (`fig_s7.png`) |
| [figures/fig_s6/](figures/fig_s6/) | Figs. A15–A16: the sting reconstruction with the Ag5 (a) and PLA1 (b) duplications and losses, as separate panels and side by side (`fig_s6.png`) |
| [tables/fits.tsv](tables/fits.tsv) | Every model fit: parameters, lnL, AIC, selection and warnings |
| [tables/counts.tsv](tables/counts.tsv) | Each kind of change and the totals: median and 95% interval over the maps |
| [tables/agreement.tsv](tables/agreement.tsv) | Each check against its main run, node by node and count by count |
| `tables/nodes_<run>.tsv` | Per run: each node's state, probability, tier, share of maps and reconciliation branch |
| `tables/parsimony_<run>.tsv` | Per run: the most-parsimonious states, total steps in the first line |
| [checks/run_checks.tsv](checks/run_checks.tsv) | The run checks (`make checks-s10b`) |

## Sources

- Bollback JP (2006). SIMMAP: stochastic character mapping of discrete traits on phylogenies. *BMC Bioinformatics* 7: 88. [doi:10.1186/1471-2105-7-88](https://doi.org/10.1186/1471-2105-7-88)
- Huelsenbeck JP, Nielsen R, Bollback JP (2003). Stochastic mapping of morphological characters. *Systematic Biology* 52: 131–158. [doi:10.1080/10635150390192780](https://doi.org/10.1080/10635150390192780)
- Lewis PO (2001). A likelihood approach to estimating phylogeny from discrete morphological character data. *Systematic Biology* 50: 913–925. [doi:10.1080/106351501753462876](https://doi.org/10.1080/106351501753462876)
- Minh BQ, Schmidt HA, Chernomor O, Schrempf D, Woodhams MD, von Haeseler A, Lanfear R (2020). IQ-TREE 2: new models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution* 37: 1530–1534. [doi:10.1093/molbev/msaa015](https://doi.org/10.1093/molbev/msaa015)
- Paradis E, Schliep K (2019). ape 5.0: an environment for modern phylogenetics and evolutionary analyses in R. *Bioinformatics* 35: 526–528. [doi:10.1093/bioinformatics/bty633](https://doi.org/10.1093/bioinformatics/bty633)
- Revell LJ (2024). phytools 2.0: an updated R ecosystem for phylogenetic comparative methods (and other things). *PeerJ* 12: e16505. [doi:10.7717/peerj.16505](https://doi.org/10.7717/peerj.16505)
- Sankoff D (1975). Minimal mutation trees of sequences. *SIAM Journal on Applied Mathematics* 28: 35–42. [doi:10.1137/0128004](https://doi.org/10.1137/0128004)
- Avise JC, Robinson TJ (2008). Hemiplasy: a new term in the lexicon of phylogenetics. *Systematic Biology* 57: 503–507. [doi:10.1080/10635150802164587](https://doi.org/10.1080/10635150802164587)
- Schliep KP (2011). phangorn: phylogenetic analysis in R. *Bioinformatics* 27: 592–593. [doi:10.1093/bioinformatics/btq706](https://doi.org/10.1093/bioinformatics/btq706)
