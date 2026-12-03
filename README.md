<p align="center">
  <img src="docs/assets/ant-portrait.jpg" alt="Extreme close-up portrait of an ant in profile against a yellow background" width="720">
  <br>
  <sub>Portrait of an ant, by Retro Lenses, <a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>, via <a href="https://commons.wikimedia.org/wiki/File:Portrait_of_an_ant,_profile_view.jpg">Wikimedia Commons</a> (resized).</sub>
</p>

# Losing the sting, keeping the toxin?

**Duplication and loss of the venom allergen genes antigen 5 and phospholipase A1 across ants**

João Moutinho, Rafael Correia and Renata Costa

Some ant lineages have reduced or lost their sting. Did the venom allergen genes follow? We traced antigen 5 (Ag5) and phospholipase A1 (PLA1) across 56 ant genomes from 12 subfamilies, reconciled their gene trees with the species tree, and checked every inferred loss against the genome assemblies. Ag5 duplicated often, mostly within single species, and was lost on the branch leading to Formicinae, the only stingless lineage sampled, where formic acid replaced protein-based venom. PLA1 duplicated less and was kept in every formicine.

## Where to go next

- **Read the report:** [the report as submitted](https://github.com/rafaelmdc/ant/releases/tag/v1.0-submitted) (PDF, with the supplementary data).
- **Explore the analysis:** [the guide to this repository](docs/README.md). It follows the twelve steps of the report's Methods and links each one to its detailed results, code and run records.
- **Reproduce it:** on Linux with conda installed,

  ```bash
  make envs     # create the software environments
  make s00      # rebuild the sample and reference tables
  make help     # list every step and check
  ```

  Then follow [How the analysis is built](docs/README.md#how-the-analysis-is-built).

## Cite and licence

To cite this work, use [CITATION.cff](CITATION.cff); GitHub shows it as "Cite this repository". Code is under the [MIT License](LICENSE). Documentation and derived tables are under [CC BY 4.0](LICENSE-docs); the photograph above is by Retro Lenses, also CC BY 4.0. Third-party data snapshots in `data/sources/` keep their original terms, listed in `LICENSE-docs`.
