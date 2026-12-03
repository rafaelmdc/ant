# Gene-tree check: the MrBayes pilot

**Question** (20 November 2026): how long does each stage of the agreed the alignment and gene trees method take per family, and how many MrBayes generations fit in the 3-hour budget per family ([PDR, rules for the alignment and gene trees](../../../decision-record.md#alignment-and-gene-tree-rules-report-step-6-pipeline-s04-s05))?

**Answer.** MrBayes ran at 0.0154 s per generation for Ag5 and 0.0202 s for PLA1, with 8 chains in parallel and BEAGLE. The 3-hour caps are therefore 700,000 generations for Ag5 and 530,000 for PLA1 (`mrbayes_ngen`). After 50,000 generations, ASDSF was 0.058 for Ag5, falling steadily, and 0.081 for PLA1, not yet falling. **Neither family is likely to reach ASDSF < 0.01 within its cap**, so the runs will probably stop at the cap and their posterior probabilities will be secondary support to the ML trees, as agreed. Two findings affect the method choice:

- **The `gappyout` alignments are short.** trimAl `-gappyout` kept 120 of Ag5's 1,125 columns and 258 of PLA1's 1,357. MrBayes runs on `gappyout`, so it sees 120 Ag5 sites for 128 sequences.
- The rest of the pipeline is fast: MAFFT L-INS-i took 11–17 s, and IQ-TREE with ModelFinder and both support measures took 4–16 minutes on `gappyout`.

**Script and data.** `scripts/s05_gene_trees/pilot/pilot.sh data/interim/s05_gene_trees_pilot 50000 75`, run from commit `c59ea87`'s tree with the pilot scripts not yet committed, on the gene sets of the homologue search (`s03_homologs/20261120T150035Z`). Data in [`mrbayes_pilot/`](mrbayes_pilot/): `pilot.tsv` (seconds per stage) and `<family>_asdsf.tsv` (ASDSF every 5,000 generations).

## Settings

As in the PDR rules, except where noted:

- MAFFT `--localpair --maxiterate 1000`, with `--thread 8` here; the step uses one thread, so its alignments can differ slightly.
- trimAl `-gappyout`.
- IQ-TREE `-m MFP --mset LG,WAG,JTT,Dayhoff,VT,Blosum62,cpREV,rtREV --mrate E,I,G,I+G -mfreq FU -B 1000 -alrt 1000 -T 8`.
- MrBayes 3.2.9, `mpirun -np 8 --use-hwthread-cpus --bind-to none mb-mpi`, BEAGLE CPU SSE double precision; model fixed to ModelFinder's; 2 runs × 4 chains from the ML tree with 5 perturbations per chain; sampling every 500 generations, diagnostics every 5,000, 25% burn-in; stop rule at ASDSF 0.01; 50,000 generations or 75 minutes, whichever came first (both reached 50,000).

## Results

| | Ag5 | PLA1 |
| --- | ---: | ---: |
| Sequences | 128 | 108 |
| Columns, untrimmed | 1,125 | 1,357 |
| Columns, `gappyout` | 120 | 258 |
| MAFFT L-INS-i | 11 s | 17 s |
| IQ-TREE on `gappyout` | 944 s | 232 s |
| Model (BIC) | WAG+I+G4 | cpREV+I+G4 |
| MrBayes, 50,000 generations (its own time) | 768 s | 1,011 s |
| Seconds per generation | 0.0154 | 0.0202 |
| Generations in 3 h (cap, multiple of 5,000) | 700,000 | 530,000 |

The MrBayes row is the time MrBayes reports (12 min 48 s and 16 min 51 s), on which the caps rest. `pilot.tsv` has the stage's 769 and 1,013 s of wall time.

ASDSF by generation:

| Generations | 5,000 | 10,000 | 20,000 | 30,000 | 40,000 | 50,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ag5 | 0.119 | 0.091 | 0.076 | 0.067 | 0.062 | 0.058 |
| PLA1 | 0.067 | 0.067 | 0.060 | 0.078 | 0.084 | 0.081 |

The Ag5 seconds per generation include about a minute when the test suite ran beside the pilot; the true speed is slightly faster, and the cap is therefore conservative.

## Reading

- **The caps follow the user's 3-hour budget.** Six hours of MrBayes in all, after about 1–2 hours of ML trees on the three alignments.
- **Convergence to 0.01 is unlikely within the caps.** Ag5's ASDSF fell by about 15% for each doubling of the run between 25,000 and 50,000 generations; at that rate it would be near 0.03 at 700,000. PLA1's has not started to fall, which is common early in a run whose two runs are still exploring different trees. The step reports the value reached and does not call a capped run converged.
- **`gappyout` removed most columns.** Gappyout keeps columns by the alignment's own gap distribution; with many fragments and divergent copies opening gaps, it kept little more than the conserved core of each domain. The ML trees of all three alignments and the trimming comparison will show how much this changes the trees. Whether MrBayes should run on another alignment is a method question for the user; the run goes ahead as agreed in the meantime. *Outcome ([the gene trees](../README.md)):* both runs stopped at their caps, with ASDSF 0.040 (Ag5) and 0.056 (PLA1). The trees of the three alignments were compared. MrBayes was not run on another alignment.

## Correction

The pilot as run wrote a wrong `mrbayes_generations` row (4): its pattern also matched MrBayes's chain-swap table. Both runs reached 50,000 generations (their `.mcmc` diagnostics end there), and the copy in `mrbayes_pilot/pilot.tsv` gives that value. The script now reads the last generation from the diagnostics.
