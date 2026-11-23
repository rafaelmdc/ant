# s08_reconciliation

## Purpose
Places the duplications and losses of Ag5 and PLA1 on the branches of the species trees by gene-tree/species-tree reconciliation, and lists every inferred loss for the genome check (proposal Step 8, [#26](https://github.com/rafaelmdc/ant/issues/26)).

## Inputs
Step 6's all-nucleotide gene trees, models and codon alignments; Step 7's rooted species trees and taxa.

## Method
Not written yet; the rules are in the [decision record](../../PDR.md#step-8-rules).

## Decisions
- GeneRax in its own environment, with a pinned build — the build in `ant-phylo` crashes ([check](../../docs/reports/s08_reconciliation/checks/generax_build.md)).

## Outputs
Not written yet.

## Run
`make s08`; `make generax-build-s08` checks the GeneRax builds.
