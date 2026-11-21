"""Unit tests for scripts/s02_busco_qc/compare.py (GAGA vs RefSeq, agreement with published)."""

import csv
import importlib.util
import sys

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


compare = _load("s02_compare", ROOT / "scripts/s02_busco_qc/compare.py")


def row(dataset_id, source, key, complete, published="", version="", difference="", **extra):
    base = {
        "dataset_id": dataset_id, "role": "ant", "source": source, "key": key,
        "species": "Test ant", "complete": str(complete), "duplicated": "1.0",
        "fragmented": "0.5", "missing": "1.5", "published_complete": str(published),
        "published_source": "GAGA study table" if source == "gaga" else "NCBI annotation report",
        "published_busco_version": version, "difference": str(difference),
    }  # fmt: skip
    return {**base, **extra}


def test_pairs_join_gaga_and_refseq_by_dataset():
    rows = [
        row("NCBI-0002", "gaga", "NCBI-0002", 95.0),
        row("NCBI-0002", "refseq", "GCF_1.1", 99.1, role="refseq_comparison", missing="0.6"),
        row("GAGA-0001", "gaga", "GAGA-0001", 98.0),
        row("GCF_2.1", "refseq", "GCF_2.1", 97.0),
    ]
    pairs = compare.annotation_pairs(rows)
    assert len(pairs) == 1
    pair = pairs[0]
    assert pair["dataset_id"] == "NCBI-0002" and pair["refseq_accession"] == "GCF_1.1"
    assert pair["gaga_complete"] == 95.0 and pair["refseq_complete"] == 99.1
    assert pair["refseq_missing"] == 0.6
    assert pair["complete_difference"] == 4.1  # RefSeq minus GAGA


def test_agreement_groups_by_source_and_busco_version():
    rows = [
        row("A", "refseq", "GCF_1.1", 98.4, 98.4, "4.0.2", 0.0),
        row("B", "refseq", "GCF_2.1", 99.0, 98.9, "4.0.2", 0.1),
        row("C", "refseq", "GCF_3.1", 99.1, 98.5, "5.7.1", 0.6),
        row("D", "gaga", "D", 98.0, 97.0, "", 1.0),
        row("E", "gaga", "E", 97.0, "", "", ""),
    ]
    groups = {
        (g["source"], g["published_busco_version"]): g for g in compare.published_agreement(rows)
    }
    assert set(groups) == {("refseq", "4.0.2"), ("refseq", "5.7.1"), ("gaga", "")}
    old = groups[("refseq", "4.0.2")]
    assert old["n"] == 2 and old["mean_difference"] == 0.05
    assert old["min_difference"] == 0.0 and old["max_difference"] == 0.1
    assert old["within_0_5"] == 2
    assert groups[("refseq", "5.7.1")]["within_0_5"] == 0
    assert groups[("gaga", "")]["n"] == 1  # datasets without a published value are left out


def test_main_writes_both_tables(tmp_path):
    summary = tmp_path / "busco_summary.tsv"
    rows = [
        row("NCBI-0002", "gaga", "NCBI-0002", 95.0, 94.5, "", 0.5),
        row("NCBI-0002", "refseq", "GCF_1.1", 99.1, 99.1, "4.0.2", 0.0),
    ]
    with summary.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    assert compare.main(["--summary", str(summary), "--out-dir", str(tmp_path)]) == 0
    with (tmp_path / "annotation_comparison.tsv").open() as handle:
        pairs = list(csv.DictReader(handle, delimiter="\t"))
    assert [p["complete_difference"] for p in pairs] == ["4.1"]
    with (tmp_path / "published_agreement.tsv").open() as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 2
