# Where the species trees differ

**Question.** Where do the concatenated tree, the ASTRAL tree and the published GAGA tree (Vizueta et al. 2025) disagree, and how well supported are the disputed clades?

**Answer.** The disagreements fall in two places only.
- **Poneroids.** These are the relationships among Ponerinae, *Paraponera*, Amblyoponinae and Proceratiinae. ASTRAL agrees with GAGA here; the concatenated tree does not.
- **Base of Myrmicinae.** These are the positions of *Myrmica*, *Pogonomyrmex*, *Cardiocondyla* and *Tetramorium*. The concatenated tree agrees with GAGA here; ASTRAL does not.

Every disputed clade is in under 27% of the gene trees, and its site concordance is 29–42%, close to the 33% expected with no signal. No region has both of our trees disagreeing with GAGA.

**Method.** `scripts/s07_species_tree/differences.py` (`make differences-s07`) reads the trees of run `s07_species_tree/20261122T172112Z` and `data/sources/gaga/reference_tree.tre`. It prunes each pair of trees to the taxa they share and compares them unrooted, like the Robinson–Foulds distances in [comparison.tsv](../tables/comparison.tsv). It then lists every clade found in one tree of the pair only, as the smaller side of its split, by species name. Clades of our two trees carry their support (SH-aLRT, or local posterior probability for ASTRAL), gCF and sCF. The GAGA tree has 50 of our 56 ants and none of the outgroups, so each comparison with it uses those 50 ants. As a result, the root of the ants is not compared with GAGA.

**Data.** [tree_differences/differences.tsv](tree_differences/differences.tsv) has the columns `a`, `b`, `shared_taxa`, `only_in`, `n`, `clade`, `support`, `gCF` and `sCF`.

| Pair (shared taxa) | Clade found only in | Clade | Support / gCF / sCF |
|---|---|---|---|
| concat vs ASTRAL (60) | concat | *Myrmica* + *Pogonomyrmex* | 96.5 / 27 / 36 |
| | concat | *Cardiocondyla* + *Tetramorium* | 100 / 16 / 29 |
| | concat | Proceratiinae + Amblyoponinae (4 species) | 100 / 15 / 35 |
| | concat | Ponerinae + *Paraponera* (6 species) | 81.2 / 14 / 34 |
| | ASTRAL | Amblyoponinae + *Paraponera* (3 species) | 0.88 / 18 / 35 |
| | ASTRAL | the same + Proceratiinae (5 species) | 0.85 / 12 / 35 |
| | ASTRAL | *Tetramorium* + *Vollenhovia* + *Temnothorax* (6 species) | 1 / 14 / 42 |
| | ASTRAL | Myrmicinae without *Pogonomyrmex* (19 species) | 0.55 / 23 / 37 |
| concat vs GAGA (50) | concat | the two concat-only poneroid clades above | as above |
| | GAGA | the two ASTRAL-only poneroid clades above | — |
| ASTRAL vs GAGA (50) | ASTRAL | the two ASTRAL-only myrmicine clades above | as above |
| | GAGA | *Myrmica* + *Pogonomyrmex*; *Cardiocondyla* + *Tetramorium* | — |
