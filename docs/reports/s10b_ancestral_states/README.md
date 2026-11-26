# Step 10b: ancestral states of the sting and venom chemistry

**Run.** Produced by run `s10b_ancestral_states/20261126T195252Z` (commit `a111302`, clean working tree, status success), from the reviewed Step 10 tip states and the Step 7 species trees. It took 19 minutes on the laptop. Its provenance record is [logs/s10b_ancestral_states/20261126T195252Z/provenance.json](../../../logs/s10b_ancestral_states/20261126T195252Z/provenance.json).

**Method and decisions:** [PDR, Step 10b rules](../../../PDR.md#step-10b-rules), set on 26 November 2026 before the step was run, and the [s10b README](../../../scripts/s10b_ancestral_states/README.md). This is part 2 of proposal Step 10; part 1, the tip states, is [Step 10](../s10_trait_evolution/README.md).

## Summary

- **Model.** The equal-rates model (ER) was selected in all seven runs. For the sting, ER and the ordered model (functional ↔ reduced ↔ lost) fit almost equally well: AIC 44.45 against 44.53, a difference of 0.08. Both have one rate, so the rule took the lower AIC. The data do not distinguish the two.
- **The ancestral ant had a functional sting**: called, p = 0.993, with the root left open.
- **Every node is called** in the main sting run (55 of 55 inner nodes, each state at p ≥ 0.95).
- **One loss.** The sting was lost once in the sample, on the stem of Formicinae (the formicine ancestor is `lost`, p = 0.998). Across the 500 maps, the median number of losses is 1 (95% interval 1–2).
- **Four reductions** (median 4, 95% interval 3–5):
  - on the stem of Dolichoderinae (ancestor `reduced`, p = 0.994);
  - on the stem of the fungus-growing ants sampled (the ancestor of *Cyphomyrmex* and *Acromyrmex*, `reduced`, p = 0.966);
  - in *Dorylus orientalis*;
  - in *Monomorium pharaonis*.
- **Stepping stones: 0.** No map passes through `reduced` on its way to `lost`: under ER the formicine loss is a direct change.
- **Checks.**
  - With the root fixed as `functional`, and on the ASTRAL tree, every node and every count tested agrees with the main run.
  - With species-level tips only, 9 nodes and the reduction count disagree: the dolichoderine and attine nodes are no longer `reduced`, and reductions fall to 2 (1–3). Three of the four reductions (Dolichoderinae, the attines and *Dorylus*) rest on subfamily- or genus-level evidence.
- **Parsimony** needs 6 steps (one loss at cost 2, four reductions) and gives the same state at every called node.
- **Venom chemistry** (Fig. S5).
  - The ancestral ant had a protein venom (called, p = 0.994), and formic acid arose on the formicine stem (called, p = 0.999).
  - The ancestor of *Monomorium* and *Solenopsis* is favoured `alkaloid` (p = 0.928). Dolichoderinae is unresolved: `non_venom_defence`, p = 0.627.
  - 34 nodes are called, 19 favoured and 2 unresolved.
  - Every check agrees with the main run.

## Methods

**Trees.** The main tree was Step 7's concatenated species tree (200 BUSCO genes, LG+F+G4) with its substitution branch lengths. It was rooted on the four outgroups, which were then pruned. They have no sourced sting state, and coding one from memory would break the Step 10 rule against fabrication. ASTRAL gives its terminal branches no lengths. The ASTRAL check therefore used the ASTRAL topology with substitution lengths that IQ-TREE 2.4.0 (Minh et al. 2020) estimated on the same 200-gene supermatrix under the same model.

**Tip states.** The tips are the reviewed Step 10 states. A tip with two possible states, or `unknown`, allows each of them equally.
- Sting: 28 `functional`, 7 `reduced`, 11 `lost`, two `reduced|lost`, one `functional|reduced` and 7 `unknown`.
- Chemistry: 31 tips are `unknown`.

**Models.** Continuous-time Markov (Mk) models (Lewis 2001) were fitted by maximum likelihood with phytools 2.5-2 (Revell 2024) in R 4.5.3.
- Sting: equal rates (ER, one rate), all rates different (ARD, six rates), and an ordered model in which the sting passes through `reduced` (one rate; no direct change between `functional` and `lost`), as the literature describes sting loss.
- Chemistry: ER and ARD (twelve rates).
- In the main runs, every state was equally likely at the root.
- The lowest AIC won. Among models within 2 units of it, the fewest parameters won, then the lowest AIC.

**Ancestral states.** Each node's exact marginal probabilities came from the selected model. A node's state is *called* at p ≥ 0.95, *favoured* at 0.70 ≤ p < 0.95, and *unresolved* below 0.70. A favoured state is the one the data lean to, not a call.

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

Each check refitted every model. A node *agrees* when the check calls or favours the same state. A node unresolved in the main run is not tested. A clade missing from the ASTRAL tree is "not in this tree". A count agrees when the main median lies inside the check's 95% interval.

## Results

### Models

The model fits for every run are in [fits.tsv](tables/fits.tsv). ARD set at least one rate to zero in every run, and in the species-only sting run also one at its upper bound.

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

Fig. 3 shows the main run on the concatenated tree, with the Ag5 (Fig. 3a) and PLA1 (Fig. 3b) duplications and losses of Steps 8 and 9 on the same branches. In the main run all 55 inner nodes are called. The table gives the stems of the subfamilies and the nodes where the sting changed; every node is in [nodes_sting_main.tsv](tables/nodes_sting_main.tsv).

| Node | Main run | Species-level tips |
| --- | --- | --- |
| Formicidae (all ants) | functional, 0.993, called | functional, 0.955, called |
| Formicinae | lost, 0.998, called | lost, 0.998, called |
| Dolichoderinae | reduced, 0.994, called | functional, 0.346, unresolved |
| *Iridomyrmex* + *Linepithema* | reduced, 0.999, called | lost, 0.382, unresolved |
| *Cyphomyrmex* + *Acromyrmex* (attines) | reduced, 0.966, called | functional, 0.946, favoured |
| Dorylinae | functional, 0.991, called | functional, 0.993, called |
| *Monomorium* + *Solenopsis* | functional, 0.981, called | functional, 0.984, called |
| Myrmicinae | functional, 1.000, called | functional, 1.000, called |

### Sting: how many changes

Medians and 95% intervals over 500 maps ([counts.tsv](tables/counts.tsv)).

| Run | Losses | Reductions | Stepping stones | Excluded |
| --- | --- | --- | --- | --- |
| Main | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |
| Root `functional` | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |
| Species-level tips | 1 (1–3) | 2 (1–3) | 0 (0–1) | 2 (0–6) |
| ASTRAL tree | 1 (1–2) | 4 (3–5) | 0 (0–0) | 0 (0–2) |

Few changes run in the opposite direction. The medians of every change out of `lost`, and of `reduced` back to `functional`, are 0 in every run.

### Agreement with the main run

From [agreement.tsv](tables/agreement.tsv):

| Check | Nodes agree | Nodes disagree | Not in this tree | Not tested | Counts agree |
| --- | ---: | ---: | ---: | ---: | --- |
| Sting, root `functional` | 55 | 0 | 0 | 0 | 10 of 10 |
| Sting, species-level tips | 46 | 9 | 0 | 0 | 8 of 10 |
| Sting, ASTRAL tree | 51 | 0 | 4 | 0 | 10 of 10 |
| Chemistry, species-level tips | 53 | 0 | 0 | 2 | 13 of 13 |
| Chemistry, ASTRAL tree | 49 | 0 | 4 | 2 | 13 of 13 |

**Species-level tips.** The 9 sting nodes that disagree are the three dolichoderine nodes and the six attine nodes. In the main run they are all called `reduced`. With species-level tips only, the dolichoderine nodes are unresolved and the attine nodes favour `functional` (p = 0.90–0.95). The two counts that disagree are the reductions and the functional → reduced changes: 2 (1–3) against 4 (3–5).

These nodes rest on genus- or subfamily-level evidence:
- The dolichoderine `reduced` states of *Iridomyrmex*, *Liometopum* and *Tapinoma* come from the subfamily-wide statement (Step 10's one subfamily exception).
- The attine `reduced` states of *Atta* and *Cyphomyrmex* are genus-level.

### Parsimony

The sting needs 6 steps in the main, root and ASTRAL runs and 4 with species-level tips only ([parsimony_sting_main.tsv](tables/parsimony_sting_main.tsv)). In every sting run the most-parsimonious state equals the called or favoured state at every node tested. Chemistry needs 3 steps. At 10 favoured chemistry nodes, parsimony allows two states equally, the favoured one and one other: protein or alkaloid in Myrmicinae, protein or non-venom defence in Dolichoderinae.

### Venom chemistry (Fig. S5)

All nodes are in [nodes_chem_main.tsv](tables/nodes_chem_main.tsv).
- The ancestral ant had a protein venom (p = 0.994, called).
- Formic acid arose on the formicine stem (p = 0.999, called).
- The ancestor of *Monomorium* and *Solenopsis* is favoured `alkaloid` (p = 0.928).
- The ancestor of *Iridomyrmex* and *Linepithema* is favoured `non_venom_defence` (p = 0.741). Dolichoderinae as a whole is unresolved (p = 0.627).
- The maps place one change from protein to each of the other three states: median 1 each, with intervals of 1–3, 1–3 and 0–2 in the main run.
- With 31 of 56 tips unknown, 19 nodes are only favoured. Every check agrees on every node and count it tests.

## Interpretation

- **The sting was lost once and reduced about four times in this sample.** This answers the PDR's open question, how many independent events the sample holds: more reductions than the proposal's one per subfamily. Each is a separate lineage: Dolichoderinae, the attines, *Dorylus* and *M. pharaonis*. With so few events, the comparison with the Ag5 and PLA1 events in Fig. 3 stays descriptive; a correlation test is not possible.
- **The loss and the ancestral state are robust.** They do not depend on the root, the species tree or the evidence level.
- **Three of the four reductions rest on indirect evidence.**
  - The dolichoderine reduction restates the subfamily-wide statement coded at its tips (PDR, Step 10 rules).
  - The attine reduction and the one in *Dorylus* rest on genus-level codes.
  - With species-level evidence alone, the dolichoderine and attine nodes are no longer `reduced`, and *Dorylus* becomes `unknown`, so its branch is counted apart.
  - What remains is the reduction in *M. pharaonis*, the one species-level `reduced` tip, and a change somewhere in Dolichoderinae, where *L. humile* is `reduced|lost` at species level.
- **Whether sting loss passes through reduction is not decided by these data.** The ordered model, in which every loss goes through `reduced`, fits as well as ER (ΔAIC 0.08), but ER has fewer constraints and the rule selected it. Under ER the formicine loss is drawn as a direct change, so the absence of stepping stones reflects the model chosen, not evidence against an intermediate stage.
- **Venom chemistry is reconstructed only where it is known.** Protein venom is ancestral, and formic acid and alkaloids each arose once. Dolichoderinae remains open, and most myrmicine nodes are only favoured.

### Limitations

- The tree is not dated. Branch lengths are substitutions per site, so rates are per substitution, not per unit time.
- ARD fitted rates at zero in every run, a sign that the data are too few for six or twelve rates. AIC penalised it in every run.
- Changes on terminal branches to tips coded from a congener or from the subfamily count in the main run. The species-level check shows what they contribute.

## Files

| File | Contents |
| --- | --- |
| [figures/fig_3/](figures/fig_3/) | Fig. 3: the sting reconstruction with the Ag5 (a) and PLA1 (b) events, and the tables it was drawn from |
| [figures/fig_s5/](figures/fig_s5/) | Fig. S5: the venom-chemistry reconstruction |
| [tables/fits.tsv](tables/fits.tsv) | Every model fit: parameters, lnL, AIC, selection and warnings |
| [tables/counts.tsv](tables/counts.tsv) | Each kind of change and the totals: median and 95% interval over the maps |
| [tables/agreement.tsv](tables/agreement.tsv) | Each check against its main run, node by node and count by count |
| `tables/nodes_<run>.tsv` | Per run: each node's state, probability, tier, share of maps and Step 8 branch |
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
- Schliep KP (2011). phangorn: phylogenetic analysis in R. *Bioinformatics* 27: 592–593. [doi:10.1093/bioinformatics/btq706](https://doi.org/10.1093/bioinformatics/btq706)
