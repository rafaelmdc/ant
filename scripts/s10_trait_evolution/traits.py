#!/usr/bin/env python3
"""The sting and venom coding tables for the ancestral-state reconstruction (Step 10).

    traits.py          (command-line checks are added in the next task)

config/sting_traits.tsv has one row per ant of config/taxa_selection.tsv (`role = ant`), with
`dataset_id`, `species` and `subfamily` copied verbatim. Two characters are coded, each with a
state, an evidence level, source keys and an evidence text:

    sting      functional | reduced | lost
    chemistry  protein | alkaloid | formic_acid | non_venom_defence

A state is `unknown`, one state, or two uncertain states `a|b` in the order of the lists above
(never with `unknown`). A known state needs an evidence level (`species` or `genus`, never
subfamily), at least one source key (`;`-separated) and an evidence text; `unknown` leaves the
level, sources and text empty. `status` is `draft` or `reviewed`. Every source key is defined in
config/trait_sources.tsv (`key`, `doi`, `url`, `citation`; a DOI or URL is required) and is cited.
The last column of each table is never empty, because the pre-commit hook strips trailing tabs.
Standard library only.
"""

import csv
from pathlib import Path

STING = ("functional", "reduced", "lost")
CHEMISTRY = ("protein", "alkaloid", "formic_acid", "non_venom_defence")
CHARACTERS = {"sting": STING, "chemistry": CHEMISTRY}
UNKNOWN = "unknown"
LEVELS = ("species", "genus")
STATUSES = ("draft", "reviewed")
TRAIT_FIELDS = [
    "dataset_id", "species", "subfamily",
    "sting", "sting_level", "sting_sources", "sting_evidence",
    "chemistry", "chemistry_level", "chemistry_sources", "chemistry_evidence",
    "status",
]  # fmt: skip
SOURCE_FIELDS = ["key", "doi", "url", "citation"]


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_state(code: str, states: tuple[str, ...]) -> tuple[str, ...]:
    """`unknown` -> (), `a` -> (a,), `a|b` -> (a, b); ValueError for any other code."""
    if code == UNKNOWN:
        return ()
    tokens = code.split("|")
    if len(tokens) > 2:
        raise ValueError(f"{code!r}: more than two states")
    for token in tokens:
        if token not in states:
            raise ValueError(f"{code!r}: {token!r} is not one of {', '.join(states)}")
    if len(tokens) == 2:
        if tokens[0] == tokens[1]:
            raise ValueError(f"{code!r}: repeated state")
        if states.index(tokens[0]) > states.index(tokens[1]):
            raise ValueError(f"{code!r}: states are out of list order ({'|'.join(states)})")
    return tuple(tokens)


def _keys(cell: str) -> list[str]:
    return [key for key in cell.split(";") if key]


def _check_character(row: dict, name: str, source_keys: set[str], cited: set[str]) -> list[str]:
    who = row.get("dataset_id", "?")
    level, sources, evidence = (
        row.get(f"{name}_{f}", "") for f in ("level", "sources", "evidence")
    )
    cited.update(_keys(sources))
    try:
        known = parse_state(row.get(name, ""), CHARACTERS[name])
    except ValueError as error:
        return [f"{who}: {name} {error}"]
    errors = []
    if not known:
        if level or sources or evidence:
            errors.append(
                f"{who}: {name} is unknown, so its level, sources and evidence must be empty"
            )
        return errors
    if level not in LEVELS:
        errors.append(f"{who}: {name}_level {level!r} is not one of {', '.join(LEVELS)}")
    if not _keys(sources):
        errors.append(f"{who}: {name} is known and needs at least one source key")
    errors += [
        f"{who}: {name} cites {k!r}, not in trait_sources"
        for k in _keys(sources)
        if k not in source_keys
    ]
    if not evidence.strip():
        errors.append(f"{who}: {name} is known and needs an evidence text")
    return errors


def validate(traits: list[dict], sources: list[dict], sample: list[dict]) -> list[str]:
    """Every problem found, each starting with its dataset_id or source key; [] when valid."""
    errors: list[str] = []
    ants = {r["dataset_id"]: r for r in sample if r["role"] == "ant"}
    seen: set[str] = set()
    source_keys: set[str] = set()
    for source in sources:
        key = source["key"]
        if key in source_keys:
            errors.append(f"{key}: duplicate source key")
        source_keys.add(key)
        if not (source.get("doi") or source.get("url")):
            errors.append(f"{key}: source needs a doi or a url")
        if not source.get("citation", "").strip():
            errors.append(f"{key}: source needs a citation")
    cited: set[str] = set()
    for row in traits:
        who = row["dataset_id"]
        if who in seen:
            errors.append(f"{who}: duplicate row")
        seen.add(who)
        if who not in ants:
            errors.append(f"{who}: not an ant of the sample")
        else:
            for column in ("species", "subfamily"):
                if row[column] != ants[who][column]:
                    want = ants[who][column]
                    errors.append(
                        f"{who}: {column} {row[column]!r} differs from the sample's {want!r}"
                    )
        for name in CHARACTERS:
            errors += _check_character(row, name, source_keys, cited)
        if row.get("status") not in STATUSES:
            errors.append(
                f"{who}: status {row.get('status')!r} is not one of {', '.join(STATUSES)}"
            )
    errors += [
        f"{dataset_id}: missing from the traits table"
        for dataset_id in ants
        if dataset_id not in seen
    ]
    errors += [f"{key}: source is not cited by any row" for key in sorted(source_keys - cited)]
    return errors
