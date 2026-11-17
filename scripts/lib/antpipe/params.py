"""Read analysis parameters from config/params.toml.

CLI: python -m antpipe.params get <dotted.key>
"""

import argparse
import sys
import tomllib
from pathlib import Path

from antpipe import ROOT

DEFAULT = ROOT / "config" / "params.toml"


def load(path: Path = DEFAULT) -> dict:
    with Path(path).open("rb") as handle:
        return tomllib.load(handle)


def get(key: str, path: Path = DEFAULT):
    value = load(path)
    for part in key.split("."):
        if not isinstance(value, dict) or part not in value:
            raise KeyError(f"unknown parameter: {key}")
        value = value[part]
    return value


def format_value(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, list):
        return " ".join(format_value(v) for v in value)
    return str(value)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="antpipe.params")
    sub = parser.add_subparsers(dest="command", required=True)
    get_cmd = sub.add_parser("get", help="print one parameter")
    get_cmd.add_argument("key")
    args = parser.parse_args(argv)
    try:
        print(format_value(get(args.key)))
    except KeyError as error:
        print(error.args[0], file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
