# sNN_<name>

## Purpose
One or two sentences: the question this step answers and the proposal step it implements.

## Inputs
Files read, with their producing step or source, and their checksum manifest.

## Method
Materials-and-methods prose, past tense: tools with versions (see `envs/` locks) and the `config/params.toml` keys used.

## Decisions
- Choice — reason.

## Outputs
Files written under `results/sNN_<name>/` and `data/interim/sNN_<name>/`, with one line each.

## Run
`make sNN` (rerun with `FORCE=1 make sNN`).
