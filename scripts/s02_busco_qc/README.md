# s02_busco_qc: Annotation quality (report step 2)

## Purpose
Measures how complete each annotation's gene set is, so that later steps know which gene absences can be trusted, and keeps the single-copy BUSCO genes for the species tree. Implements the proposal's BUSCO check ([#31](https://github.com/rafaelmdc/ant/issues/31)).

## Inputs
- `data/raw/` (from `s01_download`): the 73 proteomes and their annotations, verified against `data/checksums/raw.sha256` before use, and the BUSCO gene set `data/raw/busco/hymenoptera_odb10.2024-01-08/`.
- `data/inventory/download_manifest.tsv` and `gaga_species_inventory.tsv` (from `s00_preparation`): the datasets, and GAGA's published protein BUSCO values.
- `data/sources/sample/ncbi_refseq_assemblies.json`: NCBI's published BUSCO values for the RefSeq annotations.

## Method
The step first verified every raw file against `raw.sha256`. `isoforms.py` then kept one protein per gene, the longest (ties: the first in the file), for the 60 sample proteomes and the 13 RefSeq comparison proteomes. GAGA proteins were assigned to genes through the `Parent` of their mRNA in the GFF, RefSeq proteins through the `gene` and `protein_id` fields of the CDS headers; a protein with no assignment was treated as its own gene. BUSCO 6.1.0 was run on each reduced proteome in `s02_busco_qc.mode` (proteins) against `s02_busco_qc.lineage` (`hymenoptera_odb10`, release 2024-01-08, 5,991 genes), offline and with BUSCO's run-statistics upload turned off (`--opt-out-run-stats`), with `global.threads` threads, one proteome at a time, from `data/interim/s02_busco_qc/` so BUSCO's own files stay out of the repository. Each finished run was kept in `data/cache/s02_busco_qc/`, keyed by the proteome's checksum, the gene set's file checksums, the BUSCO environment's lock file and version (which pin HMMER) and the result-affecting arguments, and reused only when all were unchanged. `summarise.py` read each run's summary, flagged datasets below `s02_busco_qc.min_complete_pct` (90%), and set each result beside its published value: GAGA's study table for GAGA annotations, NCBI's annotation report for RefSeq ones (whose BUSCO version is recorded). The difference is this step's complete % minus the published one, so a positive value means a higher score here. `compare.py` then set the GAGA and RefSeq results of each ant with both side by side (RefSeq minus GAGA), and grouped the differences from published values by source and by the BUSCO version NCBI used. All Python ran in `ant-py` (Python 3.13, standard library only).

## Decisions
- Longest protein per gene — scoring all isoforms would count alternative isoforms as duplicated BUSCOs; the Ag5/PLA1 isoform rule belongs to the homologue search.
- 73 proteomes, not 60 — the 13 RefSeq comparison sets are scored with the same BUSCO version and isoform rule as GAGA, so completeness differences reflect the annotations, not the tools (decided 17 November 2026).
- The gene set comes from `s01`, pinned in `raw.sha256`, and BUSCO runs offline — no silent update of the gene set.
- `--opt-out-run-stats` — without it BUSCO 6.1.0 uploads each run's statistics to its developers and looks up the machine's IP address, even with `--offline`.
- `datasets_version` (`odb10`) is recorded for reference; with a local gene set, BUSCO uses the given directory.
- The gene set is not declared as an input file by file — `raw.sha256`, which is declared, already pins its 11,993 files; listing them and the 420,000 kept BUSCO files made each provenance record 85 MB.
- Raw `hmmer_output/` tables are not kept in the cache — they are large and nothing downstream reads them.

## Outputs
- `results/s02_busco_qc/isoform_selection.tsv`: proteins, genes, selected and unassigned proteins per dataset.
- `results/s02_busco_qc/busco_summary.tsv`: complete, single-copy, duplicated, fragmented and missing (%), versions, flag, published value and difference per dataset.
- `results/s02_busco_qc/annotation_comparison.tsv`: GAGA and RefSeq complete, duplicated, fragmented and missing (%) for the 13 ants with both, and the RefSeq minus GAGA difference in complete %.
- `results/s02_busco_qc/published_agreement.tsv`: difference from published values per source and published BUSCO version (n, mean, range, number within 0.5 points).
- `results/s02_busco_qc/busco/<source>_<key>/`: BUSCO summaries, `full_table.tsv` and `single_copy_busco_sequences/` (read by the species trees).
- `results/s02_busco_qc/busco.sha256`: the checksum of every file in `busco/` (about 420,000), declared as the step's output in place of the files themselves so the provenance record stays small.
- `data/cache/s02_busco_qc/<key>/`: the BUSCO runs (ignored by Git).

## Run
`make s02` (about 16 hours the first time on the laptop, 4 cores and 8 hardware threads: 13–15 minutes per proteome; a few minutes when every BUSCO run is cached). It can be interrupted: finished BUSCO runs are kept in the cache, and `FORCE=1 make s02` reruns only what is missing. Cache hits are listed in `logs/s02_busco_qc/<run_id>/cache_hits.tsv`.
