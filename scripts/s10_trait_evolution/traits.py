#!/usr/bin/env python3
"""The sting and venom coding tables for the ancestral-state reconstruction (Step 10).

    traits.py --traits T --sources S --sample X --out DIR

Validates the tables (one error per line on stderr, exit 1) and writes, to DIR, the tip-state
matrices `sting_matrix.tsv` and `chemistry_matrix.tsv` (one row per ant, one probability per
state; a tip with k known states gives 1/k to each, `unknown` gives 1/n to each of the n states),
their `_species_only` versions (a genus- or subfamily-level state counts as unknown) and
`summary.tsv`.

config/sting_traits.tsv has one row per ant of config/taxa_selection.tsv (`role = ant`), with
`dataset_id`, `species` and `subfamily` copied verbatim. Two characters are coded, each with a
state, an evidence level, source keys and an evidence text:

    sting      functional | reduced | lost
    chemistry  protein | alkaloid | formic_acid | non_venom_defence

A state is `unknown`, one state, or two uncertain states `a|b` in the order of the lists above
(never with `unknown`). A known state needs an evidence level (`species` or `genus`; `subfamily`
only for the dolichoderine sting, SUBFAMILY_EXCEPTIONS), at least one source key (`;`-separated)
and an evidence text; `unknown` leaves the level, sources and text empty. `status` is `draft` or
`reviewed`. Every source key is defined in config/trait_sources.tsv (`key`, `doi`, `url`,
`citation`; a DOI or URL is required) and is cited.
The last column of each table is never empty, because the pre-commit hook strips trailing tabs.
Standard library only.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

STING = ("functional", "reduced", "lost")
CHEMISTRY = ("protein", "alkaloid", "formic_acid", "non_venom_defence")
CHARACTERS = {"sting": STING, "chemistry": CHEMISTRY}
UNKNOWN = "unknown"
LEVELS = ("species", "genus", "subfamily")
# The only (subfamily, character) where a subfamily-wide statement may code a state: the reduced
# dolichoderine sting (PDR, Step 10 rules; decided by the user, 21 November 2026).
SUBFAMILY_EXCEPTIONS = {("Dolichoderinae", "sting")}
STATUSES = ("draft", "reviewed")
TRAIT_FIELDS = [
    "dataset_id", "species", "subfamily",
    "sting", "sting_level", "sting_sources", "sting_evidence",
    "chemistry", "chemistry_level", "chemistry_sources", "chemistry_evidence",
    "status",
]  # fmt: skip
SOURCE_FIELDS = ["key", "doi", "url", "citation"]


def read_tsv(path: Path) -> list[dict]:
    # QUOTE_NONE: evidence texts contain double quotes that are not field quoting.
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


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
    elif level == "subfamily" and (row.get("subfamily"), name) not in SUBFAMILY_EXCEPTIONS:
        errors.append(
            f"{who}: {name}_level 'subfamily' is allowed only for"
            f" {', '.join(f'{s} {c}' for s, c in sorted(SUBFAMILY_EXCEPTIONS))}"
        )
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


def _is_ragged(row: dict) -> bool:
    """A row from a short or long line: DictReader gives a None value or a None key."""
    return None in row or None in row.values()


def _ragged_error(who: str, row: dict, expected: int) -> str:
    n = sum(1 for k, v in row.items() if k is not None and v is not None) + len(row.get(None) or [])
    return f"{who}: row has {n} fields, expected {expected}"


def validate(traits: list[dict], sources: list[dict], sample: list[dict]) -> list[str]:
    """Every problem found, each starting with its dataset_id or source key; [] when valid."""
    errors: list[str] = []
    for name, rows, fields in (
        ("traits", traits, TRAIT_FIELDS),
        ("sources", sources, SOURCE_FIELDS),
    ):
        header = [k for k in rows[0] if k is not None] if rows else fields
        if header != fields:
            errors.append(
                f"{name} table header is {header}, expected {fields}"
                f" (missing: {sorted(set(fields) - set(header))})"
            )
    if errors:
        return errors
    ants = {r["dataset_id"]: r for r in sample if r["role"] == "ant"}
    seen: set[str] = set()
    source_keys: set[str] = set()
    for line, source in enumerate(sources, start=2):
        if _is_ragged(source):
            key = source["key"] or f"sources line {line}"
            errors.append(_ragged_error(key, source, len(SOURCE_FIELDS)))
            if source["key"]:
                source_keys.add(source["key"])
            continue
        key = source["key"]
        if key in source_keys:
            errors.append(f"{key}: duplicate source key")
        source_keys.add(key)
        if not (source.get("doi") or source.get("url")):
            errors.append(f"{key}: source needs a doi or a url")
        if not source.get("citation", "").strip():
            errors.append(f"{key}: source needs a citation")
    cited: set[str] = set()
    for line, row in enumerate(traits, start=2):
        if _is_ragged(row):
            who = row["dataset_id"] or f"traits line {line}"
            errors.append(_ragged_error(who, row, len(TRAIT_FIELDS)))
            if row["dataset_id"]:
                seen.add(row["dataset_id"])
            continue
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


def matrix(traits: list[dict], character: str, species_only: bool = False) -> list[dict]:
    """One row per tip: `dataset_id` and each state's probability, as strings ("1", "0.3333")."""
    states = CHARACTERS[character]
    rows = []
    for row in traits:
        known = parse_state(row[character], states)
        if species_only and row[f"{character}_level"] != "species":
            known = ()
        chosen = known or states
        rows.append(
            {"dataset_id": row["dataset_id"]}
            | {s: format(1 / len(chosen) if s in chosen else 0, ".4g") for s in states}
        )
    return rows


def summary(traits: list[dict]) -> list[dict]:
    """Tips per character, subfamily, state (`a|b` as written) and level."""
    counts = Counter(
        (name, row["subfamily"], row[name], row[f"{name}_level"])
        for row in traits
        for name in CHARACTERS
    )
    return [
        {"character": c, "subfamily": f, "state": s, "level": lv, "n": n}
        for (c, f, s, lv), n in sorted(counts.items())
    ]


def _write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n",
                                quoting=csv.QUOTE_NONE, escapechar="\\")  # fmt: skip
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for flag in ("traits", "sources", "sample", "out"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args(argv)
    rows = read_tsv(args.traits)
    errors = validate(rows, read_tsv(args.sources), read_tsv(args.sample))
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    args.out.mkdir(parents=True, exist_ok=True)
    for name, states in CHARACTERS.items():
        for suffix, only in (("", False), ("_species_only", True)):
            _write_tsv(
                args.out / f"{name}_matrix{suffix}.tsv",
                ["dataset_id", *states],
                matrix(rows, name, species_only=only),
            )
    _write_tsv(args.out / "summary.tsv", ["character", "subfamily", "state", "level", "n"],
               summary(rows))  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
