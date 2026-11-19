"""Unit tests for scripts/lib/antpipe/cache.py (content-addressed keys and atomic commits)."""

import pytest
from antpipe import cache

from tests.conftest import run_module


def test_key_is_stable_and_order_sensitive(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    assert cache.key(f, "str:-m proteins") == cache.key(f, "str:-m proteins")
    assert cache.key(f, "str:a") != cache.key("str:a", f)
    assert len(cache.key(f)) == 64


def test_key_changes_with_file_content(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    before = cache.key(f)
    f.write_text("y")
    assert cache.key(f) != before


def test_key_parts_are_length_prefixed():
    assert cache.key("str:ab", "str:c") != cache.key("str:a", "str:bc")


def test_directory_key_covers_names_and_contents(tmp_path):
    d = tmp_path / "d"
    (d / "sub").mkdir(parents=True)
    (d / "sub/x").write_text("1")
    before = cache.key(d)
    (d / "sub/x").rename(d / "sub/y")
    renamed = cache.key(d)
    (d / "sub/y").write_text("2")
    assert len({before, renamed, cache.key(d)}) == 3


def test_str_prefix_is_never_a_path(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    assert cache.key(f"str:{f}") != cache.key(f)


def test_plain_string_that_is_not_a_path_raises():
    with pytest.raises(ValueError, match="neither"):
        cache.key("no/such/path")


def test_commit_renames_and_refuses_existing(tmp_path):
    tmp, final = tmp_path / "tmp.k", tmp_path / "k"
    tmp.mkdir()
    (tmp / "r").write_text("ok")
    cache.commit(tmp, final)
    assert (final / "r").read_text() == "ok" and not tmp.exists()
    tmp.mkdir()
    with pytest.raises(FileExistsError):
        cache.commit(tmp, final)


def test_cli_key_and_commit(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("x")
    result = run_module("antpipe.cache", "key", str(f), "str:-T 8")
    assert result.returncode == 0 and result.stdout.strip() == cache.key(f, "str:-T 8")
    tmp = tmp_path / "tmp.k"
    tmp.mkdir()
    assert run_module("antpipe.cache", "commit", str(tmp), str(tmp_path / "k")).returncode == 0
    assert (tmp_path / "k").is_dir()
