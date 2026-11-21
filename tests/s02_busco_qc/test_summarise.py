"""Unit tests for scripts/s02_busco_qc/busco_cache.py and summarise.py."""

import csv
import importlib.util
import json
import shutil
import sys

import pytest

from tests.conftest import ROOT


def _load(name, path):
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cache = _load("s02_busco_cache", ROOT / "scripts/s02_busco_qc/busco_cache.py")
summarise = _load("s02_summarise", ROOT / "scripts/s02_busco_qc/summarise.py")
FIXTURE = ROOT / "tests/s02_busco_qc/fixtures/short_summary.json"
LINEAGE = "hymenoptera_odb10.2024-01-08"


def test_cache_key_is_stable_and_covers_every_input(tmp_path):
    faa = tmp_path / "a.faa"
    faa.write_text(">a\nMKV\n")
    base = cache.cache_key(faa, "lineage-digest", "tool-digest", "-m proteins")
    assert base == cache.cache_key(faa, "lineage-digest", "tool-digest", "-m proteins")
    assert len(base) == 64
    variants = {
        cache.cache_key(faa, "other-lineage", "tool-digest", "-m proteins"),
        cache.cache_key(faa, "lineage-digest", "other-tools", "-m proteins"),
        cache.cache_key(faa, "lineage-digest", "tool-digest", "-m genome"),
    }
    faa.write_text(">a\nMKVL\n")
    variants.add(cache.cache_key(faa, "lineage-digest", "tool-digest", "-m proteins"))
    assert base not in variants and len(variants) == 4


def test_lineage_digest_covers_the_lineage_files(tmp_path):
    manifest = tmp_path / "raw.sha256"
    lines = [
        "aa  data/raw/busco/hymenoptera_odb10.2024-01-08/hymenoptera_odb10/dataset.cfg\n",
        "bb  data/raw/busco/hymenoptera_odb10.2024-01-08/hymenoptera_odb10.2024-01-08.tar.gz\n",
        "cc  data/raw/gaga/GAGA-0001/x.gz\n",
    ]
    manifest.write_text("".join(lines))
    rel = "data/raw/busco/hymenoptera_odb10.2024-01-08"
    first = cache.lineage_digest(manifest, rel)
    manifest.write_text("".join(lines[:2]) + "dd  data/raw/gaga/GAGA-0001/x.gz\n")
    assert cache.lineage_digest(manifest, rel) == first  # other datasets do not count
    manifest.write_text(lines[0].replace("aa", "ee") + "".join(lines[1:]))
    assert cache.lineage_digest(manifest, rel) != first


def test_lineage_digest_requires_listed_files(tmp_path):
    manifest = tmp_path / "raw.sha256"
    manifest.write_text("cc  data/raw/gaga/GAGA-0001/x.gz\n")
    with pytest.raises(ValueError, match="hymenoptera"):
        cache.lineage_digest(manifest, "data/raw/busco/hymenoptera_odb10.2024-01-08")


def test_tool_digest_covers_lock_file_and_version(tmp_path):
    lock = tmp_path / "ant-busco.linux-64.lock.txt"
    lock.write_text("hmmer-3.4\n")
    first = cache.tool_digest(lock, "6.1.0")
    assert cache.tool_digest(lock, "6.2.0") != first
    lock.write_text("hmmer-3.5\n")
    assert cache.tool_digest(lock, "6.1.0") != first


def _busco_tmp(tmp_path, name="gaga_GAGA-0001"):
    run = tmp_path / "tmp" / name / "run_hymenoptera_odb10"
    (run / "hmmer_output").mkdir(parents=True)
    (run / "hmmer_output/x.out").write_text("big")
    (run / "busco_sequences/single_copy_busco_sequences").mkdir(parents=True)
    (run / "busco_sequences/single_copy_busco_sequences/1at7399.faa").write_text(">g\nMK\n")
    (run / "full_table.tsv").write_text("# table\n")
    shutil.copy(
        FIXTURE, tmp_path / "tmp" / name / f"short_summary.specific.hymenoptera_odb10.{name}.json"
    )
    return tmp_path / "tmp"


def test_commit_moves_the_result_and_drops_hmmer_output(tmp_path):
    final = tmp_path / "cache" / "k1"
    cache.commit(_busco_tmp(tmp_path), final)
    assert (final / "gaga_GAGA-0001/run_hymenoptera_odb10/full_table.tsv").is_file()
    assert not (final / "gaga_GAGA-0001/run_hymenoptera_odb10/hmmer_output").exists()
    assert not (tmp_path / "tmp").exists()


def test_commit_refuses_an_existing_entry(tmp_path):
    final = tmp_path / "cache" / "k1"
    final.mkdir(parents=True)
    with pytest.raises(FileExistsError):
        cache.commit(_busco_tmp(tmp_path), final)


def test_read_summary_from_busco_json():
    assert summarise.read_summary(FIXTURE) == {
        "complete": 98.7, "single": 98.6, "duplicated": 0.1, "fragmented": 0.4,
        "missing": 0.9, "n": 5991, "busco_version": "6.1.0",
        "lineage": "hymenoptera_odb10", "lineage_release": "2024-01-08",
    }  # fmt: skip


@pytest.mark.parametrize("complete, flagged", [(89.9, "yes"), (90.0, "no")])
def test_flag_at_the_threshold(complete, flagged):
    assert summarise.flag(complete, 90.0) == flagged


def test_published_values_differ_by_source():
    inventory = {"NCBI-0002": {"study_protein_busco_complete_pct": "97.1"}}
    reports = {
        "GCF_016802725.1": {
            "annotation_info": {"busco": {"complete": 0.9878, "busco_ver": "4.0.2"}}
        }
    }
    gaga = summarise.published("gaga", "NCBI-0002", "NCBI-0002", inventory, reports)
    refseq = summarise.published("refseq", "NCBI-0002", "GCF_016802725.1", inventory, reports)
    assert gaga == {
        "published_complete": 97.1,
        "published_source": "GAGA study table",
        "published_busco_version": "",
    }
    assert refseq == {
        "published_complete": 98.8, "published_source": "NCBI annotation report",
        "published_busco_version": "4.0.2",
    }  # fmt: skip


def _root(tmp_path, with_result=True):
    root = tmp_path / "root"
    (root / "config").mkdir(parents=True)
    (root / "config/params.toml").write_text(
        '[s02_busco_qc]\nmin_complete_pct = 90.0\nlineage = "hymenoptera_odb10"\n'
    )
    inventory = root / "data/inventory"
    inventory.mkdir(parents=True)
    (inventory / "gaga_species_inventory.tsv").write_text(
        "gaga_id\tstudy_protein_busco_complete_pct\nGAGA-0001\t95.0\n"
    )
    (inventory / "download_manifest.tsv").write_text(
        "dataset_id\tspecies\trole\tsource\n"
        "GAGA-0001\tTest ant\tant\tGAGA study annotation (ERDA)\n"
    )
    sources = root / "data/sources/sample"
    sources.mkdir(parents=True)
    (sources / "ncbi_refseq_assemblies.json").write_text(json.dumps({"reports": []}))
    keys = tmp_path / "keys.tsv"
    keys.write_text(
        "source\tdataset_id\trole\tkey\tcache_key\tname\ngaga\tGAGA-0001\tant\tGAGA-0001\tk1\tgaga_GAGA-0001\n"
    )
    cache_dir = tmp_path / "cache"
    if with_result:
        cache.commit(_busco_tmp(tmp_path), cache_dir / "k1")
    out = tmp_path / "out"
    return [
        "--root",
        str(root),
        "--out-dir",
        str(out),
        "--cache-dir",
        str(cache_dir),
        "--keys",
        str(keys),
    ], out


def test_main_writes_summary_and_keeps_single_copy_sequences(tmp_path):
    args, out = _root(tmp_path)
    assert summarise.main(args) == 0
    with (out / "busco_summary.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows[0]["complete"] == "98.7" and rows[0]["below_threshold"] == "no"
    assert rows[0]["published_complete"] == "95.0" and rows[0]["difference"] == "3.7"
    assert rows[0]["species"] == "Test ant"
    kept = out / "busco/gaga_GAGA-0001"
    assert (kept / "single_copy_busco_sequences/1at7399.faa").is_file()
    assert (kept / "full_table.tsv").is_file()


def test_missing_result_fails(tmp_path):
    args, _ = _root(tmp_path, with_result=False)
    assert summarise.main(args) == 1


def test_gaga_and_refseq_rows_of_one_ant_get_their_own_published_values(tmp_path):
    args, out = _root(tmp_path)
    root = tmp_path / "root"
    (root / "data/sources/sample/ncbi_refseq_assemblies.json").write_text(
        json.dumps(
            {
                "reports": [
                    {
                        "accession": "GCF_000000001.1",
                        "annotation_info": {"busco": {"complete": 0.5, "busco_ver": "5.7.1"}},
                    }
                ]
            }
        )
    )
    keys = tmp_path / "keys.tsv"
    keys.write_text(
        keys.read_text()
        + "refseq\tGAGA-0001\trefseq_comparison\tGCF_000000001.1\tk2\trefseq_GCF_000000001.1\n"
    )
    cache.commit(_busco_tmp(tmp_path / "second", "refseq_GCF_000000001.1"), tmp_path / "cache/k2")
    assert summarise.main(args) == 0
    with (out / "busco_summary.tsv").open() as handle:
        rows = {(r["source"], r["dataset_id"]): r for r in csv.DictReader(handle, delimiter="\t")}
    assert rows[("gaga", "GAGA-0001")]["published_complete"] == "95.0"
    assert rows[("refseq", "GAGA-0001")]["published_complete"] == "50.0"
    assert rows[("refseq", "GAGA-0001")]["published_busco_version"] == "5.7.1"
