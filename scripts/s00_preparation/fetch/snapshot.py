"""Shared helpers for the s00 fetch scripts: download, save a snapshot, record it.

Each fetch script talks to one outside service and refreshes only its own snapshots. A snapshot's
entry in its folder's sources.json (path, url, sha256, retrieval time) is replaced in place; all
other entries are kept, so one source can be refreshed without touching the rest.
Standard library only.
"""

import datetime
import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SAMPLE = ROOT / "data/sources/sample"
REFERENCES = ROOT / "data/sources/references"
# Each snapshot folder keeps the index format it was created with: (JSON indent, time key).
FORMATS = {"sample": (1, "retrieved_utc"), "references": (2, "retrieved_on")}
HEADERS = {"User-Agent": "ant-s00-fetch/1.0"}


def get(url: str, timeout: int = 180) -> bytes:
    request = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(request, timeout=timeout) as response:
        return response.read()


def retrieved(folder: Path) -> str:
    """Retrieval time in the folder's style: UTC timestamp (sample) or date (references)."""
    now = datetime.datetime.now(datetime.UTC).replace(microsecond=0)
    return now.isoformat() if FORMATS[folder.name][1] == "retrieved_utc" else now.date().isoformat()


def save(folder: Path, name: str, data: bytes, url: str, when: str) -> dict:
    """Write one snapshot file and return its sources.json entry."""
    path = folder / name
    path.write_bytes(data)
    entry = {"path": str(path.relative_to(folder.parents[2])), "url": url}
    digest = hashlib.sha256(data).hexdigest()
    if FORMATS[folder.name][1] == "retrieved_on":  # the references index lists the date first
        return {**entry, "retrieved_on": when, "sha256": digest}
    return {**entry, "sha256": digest, "retrieved_utc": when}


def save_json(folder: Path, name: str, payload: object, url: str, when: str) -> dict:
    data = (json.dumps(payload, indent=1, sort_keys=True) + "\n").encode()
    return save(folder, name, data, url, when)


def record(folder: Path, entries: list[dict]) -> None:
    """Replace the entries with the same paths in folder/sources.json; append new ones."""
    index = folder / "sources.json"
    current = json.loads(index.read_text()) if index.exists() else []
    new = {e["path"]: e for e in entries}
    kept = [new.pop(e["path"], e) for e in current]
    indent = FORMATS[folder.name][0]
    index.write_text(json.dumps(kept + list(new.values()), indent=indent) + "\n", encoding="utf-8")
