"""Unit tests for the s00 fetch helpers (scripts/s00_preparation/fetch/), without the network."""

import importlib.util
import json
import shutil
import sys

from tests.conftest import ROOT

FETCH = ROOT / "scripts/s00_preparation/fetch"


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    sys.path.insert(0, str(path.parents[1]))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


snapshot = _load("s00_fetch_snapshot", FETCH / "snapshot.py")
uniprot = _load("s00_fetch_uniprot", FETCH / "uniprot.py")


def _folder(tmp_path, name, entries):
    folder = tmp_path / "data/sources" / name
    folder.mkdir(parents=True)
    indent = snapshot.FORMATS[name][0]
    (folder / "sources.json").write_text(json.dumps(entries, indent=indent) + "\n")
    return folder


def test_record_replaces_in_place_and_appends(tmp_path):
    old = [{"path": "data/sources/sample/a", "sha256": "1"}, {"path": "data/sources/sample/b"}]
    folder = _folder(tmp_path, "sample", old)
    snapshot.record(
        folder,
        [{"path": "data/sources/sample/a", "sha256": "2"}, {"path": "data/sources/sample/c"}],
    )
    paths = [
        (e["path"][-1], e.get("sha256")) for e in json.loads((folder / "sources.json").read_text())
    ]
    assert paths == [("a", "2"), ("b", None), ("c", None)]


def test_real_indexes_keep_their_format(tmp_path):
    for name in ("sample", "references"):
        source = ROOT / "data/sources" / name / "sources.json"
        folder = tmp_path / "data/sources" / name
        folder.mkdir(parents=True)
        shutil.copy(source, folder / "sources.json")
        snapshot.record(folder, [])
        assert (folder / "sources.json").read_bytes() == source.read_bytes(), name


def test_save_writes_file_and_entry_in_folder_style(tmp_path):
    sample = _folder(tmp_path, "sample", [])
    entry = snapshot.save(sample, "x.tsv", b"a\n", "http://x", "2026-11-19T00:00:00+00:00")
    assert list(entry) == ["path", "url", "sha256", "retrieved_utc"]
    assert (
        entry["path"] == "data/sources/sample/x.tsv" and (sample / "x.tsv").read_bytes() == b"a\n"
    )
    references = _folder(tmp_path, "references", [])
    entry = snapshot.save(references, "P1.json", b"{}", "http://y", "2026-11-19")
    assert list(entry) == ["path", "url", "retrieved_on", "sha256"]


def test_uniprot_accessions_skip_ncbi_records():
    accessions = uniprot.uniprot_accessions(ROOT / "data/references/reference_decisions.tsv")
    assert "Q05110" in accessions and "P35778" in accessions
    assert not [a for a in accessions if "_" in a]  # NP_/XP_ records are NCBI's
    assert len(accessions) == 11
