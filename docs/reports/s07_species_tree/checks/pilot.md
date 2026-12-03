# Species-tree timing: the stopped pilot and the follow-up measurement

This file holds the run times measured before the full run. They are the reason for each choice in the [PDR, rules for species trees](../../../decision-record.md#species-tree-rules-report-step-5-pipeline-s07).

All of them were measured on the only machine available: a laptop with a Ryzen 7 3700U (4 physical cores, 8 hardware threads), about 9 GB of memory, and the desktop running. Times are wall-clock.

## The pilot (21–22 November 2026, stopped)

The timing pilot (`scripts/s07_species_tree/pilot/pilot.sh`) was meant to time every method choice on samples of genes and extrapolate to the full gene set. It is in git history at commit 743c506 and was removed in the next commit. It drew genes present in at least 90% of taxa, seeded with 20261117. It ran:
- 8 genes for the gene-tree choices, 4 jobs at once with one thread each;
- concatenations of 10, 25 and 50 genes, one at a time on 4 threads.

The user stopped it on 22 November 2026, after the concatenation stage had reached 25 genes. The measurements so far had already shown that the planned design would take days to weeks on this laptop. The user then asked for the analysis that is scientifically acceptable and nothing more, with run time as the deciding factor.

A smoke test of the pilot, on 3 genes, had shown that IQ-TREE was 10× slower on 8 threads than on 4, because the hardware threads share the 4 cores. The pilot therefore used 4.

| Stage (pilot) | n | Time |
|---|---|---|
| Gene tree, full ModelFinder, UFBoot 1000 | 8 genes | 6.3–27.0 min (median 10.8) |
| Gene tree, full ModelFinder, no bootstrap | 8 genes | 7.8–27.5 min (median 11.3) |
| Gene tree, ModelFinder over LG, WAG, JTT and Q.insect, UFBoot 1000 | 8 genes | 4.9–13.2 min (median 7.3) |
| Gene tree, same four matrices, no bootstrap | 8 genes | 3.8–13.4 min (median 7.0) |
| Model selection only (`-m MF`, the four matrices) | 50 genes | 2.9 min on average |
| MAFFT L-INS-i / trimAl, per gene | 58 genes | 16 s / 1 s on average (MAFFT up to 103 s) |
| Concatenation, merged partitions (`MFP+MERGE`), UFBoot | 10 genes | 39.5 min, 0.35 GB |
| Concatenation, merged partitions, UFBoot | 25 genes | 2 h 27 min, 0.68 GB |
| Concatenation, merged partitions with `-rcluster 10`, UFBoot | 10 genes | 1 h 15 min, 0.35 GB |
| Concatenation, each gene's model fixed, UFBoot | 10 genes | 16.1 min, 0.23 GB |
| Concatenation, LG+F+G4 for all, UFBoot | 10 genes | 10.6 min, 0.18 GB |

At these rates, the gene trees of the 1,202 complete genes alone would take about 1.5 days with the cheapest of these settings (four matrices, no bootstrap, 4 jobs at once) and about 2.5 days with full ModelFinder. Merged partitions for the concatenation could not reach even 50 genes overnight.

## Follow-up measurement (22 November 2026)

This measurement used the pilot's trimmed alignments, so the MAFFT and trimAl settings are those of the full run. Each command ran in `ant-phylo` (IQ-TREE 2.4.0) and was timed with `/usr/bin/time -f "%e %M"`.

**Gene trees.** These are the pilot's 8 genes, 4 jobs at once:

```
iqtree2 -s <gene>.aln -m LG+G4 -fast -T 1 -seed 20261117            # fast search
iqtree2 -s <gene>.aln -m LG+G4 -T 1 -seed 20261117                  # default search
iqtree2 -s <gene>.aln -m LG+G4 -fast -alrt 1000 -T 1 -seed 20261117 # fast, with SH-aLRT
```

**Concatenation.** The first 25 or 50 of the pilot's seeded concatenation genes, unpartitioned:

```
iqtree2 -s super.faa -m LG+F+G4 -B 1000 -T 4 -seed 20261117               # 25 genes, full search
iqtree2 -s super.faa -m LG+F+G4 -fast -alrt 1000 -T 4 -seed 20261117      # 25 and 50 genes
iqtree2 -te <25-gene tree> -s super.faa -m LG+F+G4 --scf 100 -T 4 -seed 20261117   # parsimony sCF
```

| Stage | n | Time |
|---|---|---|
| Gene tree, LG+G4, default search | 8 genes | 4.5–16.8 min (median 8.0) |
| Gene tree, LG+G4, `-fast` | 8 genes | 4.5–13.8 s (mean 7.1) |
| Gene tree, LG+G4, `-fast`, SH-aLRT 1000 | 8 genes | 4.6–15.3 s (mean 7.5) |
| Concatenation, LG+F+G4, full search, UFBoot 1000 | 25 genes (12,789 sites) | 41.7 min, 0.42 GB |
| Concatenation, LG+F+G4, `-fast`, SH-aLRT 1000 | 25 genes | 55 s, 0.34 GB |
| Concatenation, LG+F+G4, `-fast`, SH-aLRT 1000 | 50 genes (29,199 sites) | 2.8 min, 0.74 GB |
| Parsimony sCF, 100 quartets | 25 genes | 1.3 s |

**How much the fast search loses.**
- *Concatenation, 25 genes.* The fast search and the full search found the same tree (Robinson–Foulds distance 0), with the same log-likelihood (−287,388.50).
- *Gene trees, 8 genes.* The fast and default searches differed by a normalised Robinson–Foulds distance of 0.02–0.64 (median 0.19). The fast tree's log-likelihood was 0 to 18 units lower. The two genes with the largest differences (0.50 and 0.64) are the ones whose likelihood changed most. They are likely genes with weak signal, where many trees fit almost equally well.

**Extrapolations used for the plan.**
- Per-gene jobs: 1,202 genes × about 28 s (alignment, trimming and the fast tree), ÷ 4 cores ≈ 2.3 h.
- The fast concatenation grew as N^1.6 between 25 and 50 genes, so 200 genes should take about 26 min and use about 3 GB of memory.
- The full search with UFBoot grew as N^1.5 between 10 and 25 genes, so it would take about 16 h at 200 genes.
- Memory grows in proportion to the number of genes, so all 1,202 genes would need about 18 GB.

## The full run against these extrapolations

Measured from run `20261122T134945Z` (`make s07`, 4 jobs at once): from its output timestamps, IQ-TREE's `concat.iqtree` and ASTRAL's log.

| Stage | Extrapolated | Measured |
|---|---|---|
| Per-gene jobs (MAFFT, trimAl, check, fast tree) | about 2.3 h for 1,202 genes | 3 h 04 min for 1,139 genes (63 more came from the cache of a stopped run), so about 3.2 h for 1,202 |
| Concatenation, 200 genes (148,363 sites), `-fast`, SH-aLRT | about 26 min | 9 min 24 s |
| ASTRAL-III, 1,202 gene trees | — | 44 s |
| gCF and sCF, both trees | — | 25 s |
| Whole run | about 3 h | 3 h 17 min |

The per-gene jobs took about 40% longer than extrapolated, for two reasons:
- **MAFFT L-INS-i on the longest genes.** The pilot's 58 genes took at most 103 s each, but some of the 1,202 took several minutes. The sample missed this long tail.
- **Environment look-ups.** A first full run (`20261122T132956Z`, stopped by the executor at 63 genes, its log deleted) managed one gene per 17.7 s. Each tool call asked conda for its base folder, which costs 1.8 s of CPU, about 5 times per gene. `scripts/lib/common.sh` now looks it up once per run (commit `95dfb09`). The run above was started after that fix.

The run reported, `20261122T172112Z`, is the same analysis rerun from commit `07ab68b`, entirely from the cache, so its trees are those of `20261122T134945Z`. A first such rerun took 4 min 32 s.

The provenance record of `20261122T134945Z` lists every file of the BUSCO folder of the BUSCO check, about 420,000 of them in 85 MB, so it is kept locally but not committed. The species-tree step now declares the BUSCO check's checksum manifest instead.
