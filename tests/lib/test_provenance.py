import json
import subprocess

from antpipe import provenance


def _record(run_dir):
    return json.loads((run_dir / "provenance.json").read_text())


def test_start_records_git_state(git_repo):
    (git_repo / "uncommitted.txt").write_text("x")
    run_dir = provenance.start("s98_fake", ["bash", "run.sh"], git_repo)
    record = _record(run_dir)
    head = subprocess.run(
        ["git", "rev-parse", "HEAD"], cwd=git_repo, capture_output=True, text=True
    ).stdout.strip()
    assert record["git_commit"] == head
    assert record["git_dirty"] is True
    assert record["step"] == "s98_fake"
    assert record["command"] == ["bash", "run.sh"]
    assert record["params"] == {"global": {"seed": 1, "threads": 2}, "s98_fake": {"alpha": 0.5}}
    assert run_dir.parent == git_repo / "logs" / "s98_fake"


def test_finish_hashes_declared_outputs(git_repo):
    run_dir = provenance.start("s98_fake", ["true"], git_repo)
    out = git_repo / "results" / "s98_fake"
    out.mkdir(parents=True)
    (out / "table.tsv").write_text("a\tb\n")
    (run_dir / "outputs.txt").write_text("results/s98_fake\n")
    provenance.finish(run_dir, 0, git_repo)
    record = _record(run_dir)
    assert record["status"] == "success"
    assert record["exit_code"] == 0
    assert [o["path"] for o in record["outputs"]] == ["results/s98_fake/table.tsv"]
    assert len(record["outputs"][0]["sha256"]) == 64
    assert "finished_utc" in record


def test_failed_status_recorded(git_repo):
    run_dir = provenance.start("s98_fake", ["false"], git_repo)
    provenance.finish(run_dir, 3, git_repo)
    record = _record(run_dir)
    assert record["status"] == "failed"
    assert record["exit_code"] == 3


def test_installed_matches_lock(tmp_path):
    prefix = tmp_path / "env"
    (prefix / "conda-meta").mkdir(parents=True)
    urls = [
        "https://conda.anaconda.org/conda-forge/linux-64/a-1.0-0.conda",
        "https://conda.anaconda.org/conda-forge/noarch/b-2.0-0.conda",
    ]
    for i, url in enumerate(urls):
        (prefix / "conda-meta" / f"p{i}.json").write_text(json.dumps({"url": url}))
    lock = tmp_path / "x.lock.txt"
    lock.write_text("# header\n@EXPLICIT\n" + "\n".join(f"{u}#abc123" for u in urls) + "\n")
    assert provenance.installed_matches_lock(prefix, lock) is True
    lock.write_text("@EXPLICIT\n" + f"{urls[0]}#abc123\n")
    assert provenance.installed_matches_lock(prefix, lock) is False
