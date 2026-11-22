"""Tests for the Step 7 timing pilot's helpers (pilot/pilot_tools.py)."""

import importlib.util
import sys

import pytest

from tests.conftest import ROOT

PILOT = ROOT / "scripts/s07_species_tree/pilot"
sys.path.insert(0, str(PILOT))
_spec = importlib.util.spec_from_file_location("pilot_tools", PILOT / "pilot_tools.py")
pilot_tools = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pilot_tools)

TIME_V = """\tCommand being timed: "iqtree2 -s x"
\tUser time (seconds): 10.00
\tElapsed (wall clock) time (h:mm:ss or m:ss): {wall}
\tMaximum resident set size (kbytes): 204800
\tExit status: 0
"""


def row(stage, choice, n, threads, seconds, peak_mb):
    return {"stage": stage, "choice": choice, "n_genes": n, "threads": threads,
            "seconds": seconds, "peak_mb": peak_mb}  # fmt: skip


def test_parse_time_v_reads_wall_time_and_peak_memory():
    assert pilot_tools.parse_time_v(TIME_V.format(wall="1:02.50")) == (62.5, 200.0)
    assert pilot_tools.parse_time_v(TIME_V.format(wall="1:01:02.50")) == (3662.5, 200.0)


def test_power_law_fit_recovers_a_known_curve():
    a, b = pilot_tools.fit([(25, 10.0), (50, 40.0), (100, 160.0)])
    assert round(b, 6) == 2.0
    assert round(a * 200**2, 3) == 640.0


def test_extrapolation_needs_two_positive_points():
    assert pilot_tools.fit([(25, 10.0)]) is None
    assert pilot_tools.fit([(25, 0.0), (50, 0.0)]) is None


def test_estimates_mark_memory_over_8_gb_infeasible():
    rows = [
        row("concat", "iv", n, 8, 100.0 * (n / 25) ** 2, 1000.0 * n / 25) for n in (25, 50, 100)
    ]
    out = pilot_tools.estimates(rows, 5776, [200, 500], [8])
    by_n = {r["n_genes"]: r for r in out}
    assert by_n[200]["peak_gb"] == 8000 / 1024 and by_n[200]["feasible_here"] is True
    assert round(by_n[500]["peak_gb"], 3) == round(20000 / 1024, 3)
    assert by_n[500]["feasible_here"] is False
    assert by_n[200]["hours"] * 3600 == pytest.approx(100.0 * 64)  # 100 s * (200/25)^2


def test_per_gene_stages_divide_by_cores_and_concat_scales_by_thread_ratio():
    rows = [row("genetree", "b_noboot", 1, 1, s, 50.0) for s in (10.0, 20.0)]
    rows += [row("concat", "iii", n, 8, 10.0 * n, 100.0) for n in (25, 50, 100)]
    rows += [row("concat", "iii", 100, 4, 2000.0, 100.0)]  # 4 -> 8 threads: 2x faster
    out = {(r["stage"], r["n_genes"], r["cores"]): r
           for r in pilot_tools.estimates(rows, 5776, [200], [8, 16])}  # fmt: skip
    assert out[("genetree", 200, 8)]["hours"] == 15.0 * 200 / 8 / 3600
    assert out[("concat", 200, 8)]["hours"] == pytest.approx(2000.0 / 3600)
    assert out[("concat", 200, 16)]["hours"] == pytest.approx(1000.0 / 3600)


def test_thread_scaling_uses_the_pilot_thread_count_not_a_fixed_8():
    # A 4-core pilot: main runs with 4 threads, the scaling run with 2 (1.5x slower).
    rows = [row("concat", "iii", n, 4, 10.0 * n, 100.0) for n in (10, 25, 50)]
    rows += [row("concat", "iii", 25, 2, 375.0, 100.0)]
    assert pilot_tools.thread_ratio(rows) == pytest.approx(1.5)
    out = {(r["n_genes"], r["cores"]): r
           for r in pilot_tools.estimates(rows, 5776, [200], [4, 16])}  # fmt: skip
    assert out[(200, 4)]["hours"] == pytest.approx(2000.0 / 3600)
    assert out[(200, 16)]["hours"] == pytest.approx(2000.0 / 1.5**2 / 3600)


def test_estimates_say_not_estimated_without_enough_points():
    out = pilot_tools.estimates([row("concat", "i", 25, 8, 50.0, 10.0)], 5776, [200], [8])
    assert out[0]["hours"] == "not estimated"
    assert out[0]["feasible_here"] == "not estimated"


def test_samples_are_nested_and_seeded(tmp_path):
    (tmp_path / "selected.txt").write_text("".join(f"g{i}\n" for i in range(300)))
    for tag in ("a", "b"):
        pilot_tools.main(["sample", str(tmp_path / "selected.txt"), "7", "40", "200",
                          str(tmp_path / tag)])  # fmt: skip
    first = (tmp_path / "a/concat_genes.txt").read_text().split()
    assert first == (tmp_path / "b/concat_genes.txt").read_text().split()
    assert len(first) == len(set(first)) == 200
    assert len((tmp_path / "a/tree_genes.txt").read_text().split()) == 40


def test_concat_pads_missing_taxa_and_writes_partitions(tmp_path):
    (tmp_path / "g1.faa").write_text(">A\nMKV\n>B\nMKL\n")
    (tmp_path / "g2.faa").write_text(">A\nWW\n")
    pilot_tools.concat(str(tmp_path / "s"), {"g1": "LG+G4", "g2": "WAG"},
                       [tmp_path / "g1.faa", tmp_path / "g2.faa"])  # fmt: skip
    assert (tmp_path / "s.faa").read_text() == ">A\nMKVWW\n>B\nMKL--\n"
    assert "charset g2 = 4-5;" in (tmp_path / "s.parts.nex").read_text()
    assert "charpartition fixed = LG+G4:g1, WAG:g2;" in (tmp_path / "s.models.nex").read_text()


def test_failed_runs_are_left_out_of_fits_and_mark_larger_n_infeasible():
    rows = [row("concat", "i", n, 4, 10.0 * n, 100.0) for n in (10, 25)]
    rows += [row("concat", "i", 50, 4, 9999.0, 9000.0) | {"status": "failed"}]
    out = {r["n_genes"]: r for r in pilot_tools.estimates(rows, 5776, [20, 200], [4])}
    assert out[20]["hours"] == pytest.approx(200.0 / 3600)  # the failed point is not fitted
    assert out[20]["feasible_here"] is True
    assert out[200]["feasible_here"] is False  # at or above the N that failed
    assert out[200]["failed_at"] == "50"
    assert out[200]["max_measured_n"] == 25


def test_feasibility_is_judged_only_for_this_pc():
    rows = [row("genetree", "b_noboot", 1, 1, 10.0, 50.0)]
    out = {r["cores"]: r for r in pilot_tools.estimates(rows, 5776, [200], [4, 16])}
    assert out[4]["feasible_here"] is True
    assert out[16]["feasible_here"] == "n/a"


def test_a_thread_ratio_below_1_counts_as_no_speed_up():
    rows = [row("concat", "iii", n, 4, 10.0 * n, 100.0) for n in (10, 25)]
    rows += [row("concat", "iii", 25, 2, 200.0, 100.0)]  # half the threads, yet faster
    assert pilot_tools.thread_ratio(rows) == 1.0


def test_astral_memory_keeps_the_jvm_baseline_instead_of_scaling_it():
    rows = [row("astral", "default", n, 1, 1.0 * n, 500.0 + n) for n in (8, 32)]
    out = pilot_tools.estimates(rows, 5776, [1000], [4])
    assert out[0]["peak_gb"] == pytest.approx(1500.0 / 1024)


def test_table_reads_old_and_new_manifest_lines(tmp_path):
    timefile = tmp_path / "x.time"
    timefile.write_text(TIME_V.format(wall="0:10.00"))
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(f"align\tmafft\t1\t1\t{timefile}\nconcat\ti\t50\t4\t{timefile}\tfailed\n")
    pilot_tools.main(["table", str(manifest), str(tmp_path / "pilot.tsv")])
    rows = pilot_tools.read_tsv(tmp_path / "pilot.tsv")
    assert [r["status"] for r in rows] == ["ok", "failed"]
