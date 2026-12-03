# Software environments

The analysis tools are installed as six conda environments, split by purpose so that each solves and updates independently. The four analysis environments were installed and tested on Linux (linux-64) on 16 November 2026; `ant-py` was added and tested on 17 November 2026, and `ant-generax` on 23 November 2026. Other platforms are not supported: the group works on Linux.

| Environment | Used in pipeline steps | Tools (pinned versions) |
| --- | --- | --- |
| [ant-py](../envs/ant-py.yml) | all (step driver, Python logic, `make check`) | Python 3.13, pandas 3.1.1, Biopython 1.88, pytest 9.2.0, ruff 0.17.5, ShellCheck 0.11.0, pre-commit 4.7.0 |
| [ant-phylo](../envs/ant-phylo.yml) | 3–9 | NCBI Datasets CLI 18.41.1 and SeqKit 2.14.0 (installed; no step uses them), BLAST+ 2.17.0, HMMER 3.4, MAFFT 7.525, trimAl 1.5.1, IQ-TREE 2.4.0 (`iqtree2`), MrBayes 3.2.9 (`mb`), ASTRAL-III 5.7.8 (`astral`), PAL2NAL 14.1 (`pal2nal.pl`), GeneRax 2.1.3 (a build that crashes; use `ant-generax`), miniprot 0.18, OpenJDK (for Notung) |
| [ant-generax](../envs/ant-generax.yml) | `s08`, and the rerun of it in `s09` | GeneRax 2.1.3, build `h103dbdd_1` |
| [ant-busco](../envs/ant-busco.yml) | `s02`, `s03` | BUSCO 6.1.0; FastTree 2.2.0 (a BUSCO dependency, pinned in the lock; the PLA1 exploratory tree of `s03`) |
| [ant-r](../envs/ant-r.yml) | `s03` (pipeline Fig. S1), `s05` (neighbour-joining, pipeline Figs. 2 and S2), `s06` (saturation, pipeline Fig. 4), `s07` (pipeline Fig. 1), `s08` (pipeline Fig. S3), `s09` (pipeline Fig. S4), `s10b` | R 4.5.3, ape 5.8-1, phangorn 2.12.1, phytools 2.5-2 (for `s10`; not used yet) |
| [ant-signalp](../envs/ant-signalp.yml) | 3 | Python 3.10 and pip; SignalP 6.0 is installed by hand (below) |

Outside conda: **Notung 2.9.1.5** (reconciliation, `s08`), fetched by a script (below).

## Install

Use conda with the libmamba solver, which is the default in recent conda. Install from the repository root.

**One command:** `make envs` creates every missing environment from its lock file and fetches Notung. The loop below does the same by hand.

**Exact rebuild (recommended).** These are the package builds that were tested, so everyone gets identical versions:

```sh
for e in ant-py ant-phylo ant-generax ant-busco ant-r ant-signalp; do
  conda create -n "$e" --file "envs/$e.linux-64.lock.txt"
done
bash envs/fetch_notung.sh
```

**From the specification files.** The `.yml` files pin each tool's version. Dependencies may resolve differently over time.

```sh
for e in ant-py ant-phylo ant-generax ant-busco ant-r ant-signalp; do
  CONDA_CHANNEL_PRIORITY=strict conda env create -f "envs/$e.yml"
done
```

A fresh install took about 9 minutes on 16 November 2026. Together the environments use about 4.6 GB (BUSCO 2.5 GB, R 1.3 GB, phylo 0.8 GB, SignalP base 0.1 GB), plus conda's package cache.

Step scripts find environments under `$(conda info --base)/envs/`. If yours are installed elsewhere (for example `~/.conda/envs` or a micromamba root), set `ANT_CONDA_ENVS` to that folder before running `make`, for example `export ANT_CONDA_ENVS=~/.conda/envs`.

Activate an environment with `conda activate ant-phylo` (or another name) before running its tools. If the Python a tool finds belongs to a different environment, check `which python3`. VS Code can put a selected interpreter's environment ahead of the activated one, and BUSCO then fails with "There was a problem installing BUSCO". Use a plain terminal, or select the matching interpreter.

## Tool-specific notes

**IQ-TREE 2.4.0** matches the proposal's commands (`iqtree2`) and citation. IQ-TREE 3 exists but is not used.

**ASTRAL-III 5.7.8** (bioconda `astral-tree`) is the version the proposal cites (Zhang et al. 2018). The newer ASTRAL-IV (`aster`) is not used.

**BUSCO and the gene set.** BUSCO 6 defaults to the odb12 gene sets. We use **`hymenoptera_odb10`** (server version dated 2024-01-08). It matches the proposal, and GAGA's published completeness values also use odb10. Always pass the version explicitly:

```sh
busco -i protein.faa -m proteins -l hymenoptera_odb10 --datasets_version odb10 -o <species> -c <threads>
```

**Notung 2.9.1.5.** It is not on conda and is free for academic use. Run the script once:

```sh
bash envs/fetch_notung.sh
```

- It downloads the release zip from the [Durand lab](https://amberjack.compbio.cs.cmu.edu/Notung/download.html) and checks its SHA-256.
- It unpacks the zip into `tools/notung/`, which Git ignores.
- Run it with Java from `ant-phylo`: `java -jar tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar --help`.

**SignalP 6.0.** It needs an academic licence, so it cannot go in a conda file. Each user installs it into `ant-signalp`:

1. Register and download the **fast** model package from [DTU Health Tech](https://services.healthtech.dtu.dk/services/SignalP-6.0/). Unpack it outside the repository; the licence does not allow redistribution, so never commit it.
2. Install, following the [official installation instructions](https://github.com/fteufel/signalp-6.0/blob/main/installation_instructions.md):

   ```sh
   conda activate ant-signalp
   pip install "torch==1.13.1" --index-url https://download.pytorch.org/whl/cpu   # CPU build; SignalP needs torch < 2
   pip install signalp-6-package/
   pip install "numpy<2"        # required for version 6.0h
   SIGNALP_DIR=$(python3 -c "import signalp, os; print(os.path.dirname(signalp.__file__))")
   cp -r signalp-6-package/models/* "$SIGNALP_DIR/model_weights/"
   ```

3. Run with `signalp6 --fastafile candidates.faa --organism eukarya --output_dir signalp_out --format none --mode fast`.

4. Check it with `make check-signalp`: it predicts the eight anchor proteins of the homologue search (`s03`) and compares each call with the signal peptide UniProt records, writing [envs/signalp_check.tsv](../envs/signalp_check.tsv).

The SignalP version is not in the lock file: `s03_homologs` reads it from the installed package (`signalp6`) into its cache key, and its README records it. The CPU build of PyTorch avoids about 2 GB of GPU libraries that the default build bundles and this machine does not use.

## What was tested

On 16 November 2026, on Linux (4 cores, 8 hardware threads, 9 GB RAM):

- **Versions:** every tool in the table reported its pinned version.
- **Notung:** started and printed its usage, using the environment's Java.
- **BUSCO:** printed its version, accepted `--datasets_version odb10`, and `hymenoptera_odb10` is listed on the BUSCO data server.
- **R:** ape, phangorn and phytools loaded, and a Robinson–Foulds distance was computed between two random trees.
- **`ant-py` (17 November):** the pinned Python, pandas, Biopython, pytest, ruff, ShellCheck and pre-commit versions were reported in a clean shell, and the environment was rebuilt from its lock file.
- **Lock files:** all four analysis environments were rebuilt from their lock files, BUSCO and IQ-TREE were run from the rebuilt copies, and the test copies were removed. All packages come from conda-forge and bioconda.

- **SignalP 6.0 (19 November 2026):** version 6.0h (fast model, `signalp6` 6.0+h) installed into `ant-signalp` with PyTorch 1.13.1 (CPU build) and numpy 1.26.4. `make check-signalp` agreed with UniProt for all eight anchor proteins: a signal peptide for the seven UniProt annotates with one, none for GAPR-1, which UniProt annotates without one. The predicted cleavage site matched UniProt's exactly for four and was within two residues for the rest. Prediction took about 1 second per sequence on 4 cores.

- **GeneRax (23 November 2026):** the build in `ant-phylo` crashes on every input, so `ant-generax` pins one that works ([check](reports/s08_reconciliation/checks/generax_build.md), `make generax-build-s08`).

All analyses so far ran on one laptop (4 cores, 8 hardware threads, about 9 GB of memory). The concatenated species tree (`s07`) and MrBayes (`s05`), once expected to need 16-core PCs, were sized to it; there are no such PCs for the project ([PDR](decision-record.md#computing-and-feasibility)).

## Updating an environment

1. Edit the version in the `.yml` file.
2. Recreate the environment: `conda env remove -n <env>`, then create it from the `.yml` as above.
3. Rerun the checks in "What was tested".
4. Regenerate the lock file: `conda list -n <env> --explicit --md5 > envs/<env>.linux-64.lock.txt`. Keep its two header comment lines.
5. Record the change in [CHANGELOG.md](changelog.md).

Environment versions do not replace input-data provenance, which stays in `data/sources/`, `data/checksums/` and each run's `provenance.json`.
