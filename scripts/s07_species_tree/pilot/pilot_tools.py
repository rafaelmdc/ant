#!/usr/bin/env python3
"""Helpers for the Step 7 timing pilot (pilot.sh): sampling, supermatrix, table and estimates.

    pilot_tools.py sample SELECTED SEED N_TREES N_CONCAT OUT_DIR
    pilot_tools.py usable MIN_SEQS MIN_SITES ALN... > usable alignments, one path per line
    pilot_tools.py concat OUT_PREFIX MODELS.tsv ALN...
    pilot_tools.py seconds TIMEFILE
    pilot_tools.py table MANIFEST.tsv OUT.tsv
    pilot_tools.py estimates PILOT.tsv N_GENES_TOTAL OUT.tsv

`estimates` turns the measured rows into hours and peak memory for each stage, choice, number of
genes and number of cores (see `estimates()`). Standard library only.
"""

import math
import random
import re
import sys
from pathlib import Path

CANDIDATE_N = [200, 500, 1202, 5776]  # 1,202 = genes in all 60 taxa; 5,776 = every gene
CORES = [4, 16]  # this laptop's physical cores; the group's 16-core PCs
MAX_GB = 8.0
PER_GENE = {
    "align",
    "genetree",
    "prep_align",
    "prep_models",
}  # one job per gene: time scales with N, divided by cores
SINGLE_THREAD = {"astral"}  # one process however many cores there are
THREAD_SCALED = {
    "concat",
    "gcf",
}  # IQ-TREE -T jobs: scaled to other cores by the half-threads ratio


def parse_time_v(text: str) -> tuple[float, float]:
    """(wall seconds, peak memory in MB) from `/usr/bin/time -v` output."""
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", text)
    rss = re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)
    if not wall or not rss:
        raise ValueError("not /usr/bin/time -v output")
    seconds = 0.0
    for part in wall.group(1).split(":"):
        seconds = seconds * 60 + float(part)
    return seconds, int(rss.group(1)) / 1024


def fit(points: list[tuple[float, float]]) -> tuple[float, float] | None:
    """Power law y = a * x**b, least squares on log-log; (a, b), or None with < 2 usable points."""
    pts = [(math.log(x), math.log(y)) for x, y in points if x > 0 and y > 0]
    if len(pts) < 2:
        return None
    mx = sum(p[0] for p in pts) / len(pts)
    my = sum(p[1] for p in pts) / len(pts)
    sxx = sum((x - mx) ** 2 for x, _ in pts)
    if sxx == 0:
        return None
    b = sum((x - mx) * (y - my) for x, y in pts) / sxx
    return math.exp(my - b * mx), b


def _num(row: dict, key: str) -> float:
    return float(row[key])


def _linear_through_origin(points: list[tuple[float, float]]) -> float:
    return sum(x * y for x, y in points) / sum(x * x for x, _ in points)


def _linear(points: list[tuple[float, float]]) -> tuple[float, float]:
    """(intercept, slope) by least squares; through the origin from a single point."""
    if len({x for x, _ in points}) < 2:
        return 0.0, _linear_through_origin(points)
    mx = sum(x for x, _ in points) / len(points)
    my = sum(y for _, y in points) / len(points)
    slope = sum((x - mx) * (y - my) for x, y in points) / sum((x - mx) ** 2 for x, _ in points)
    return my - slope * mx, slope


def ok(row: dict) -> bool:
    """A run that finished (rows from before the `status` column count as finished)."""
    return row.get("status", "ok") == "ok"


def main_threads(rows: list[dict]) -> float:
    """The thread count of the pilot's concatenation runs (the most threads used)."""
    return max((_num(r, "threads") for r in rows if r["stage"] == "concat"), default=1.0)


def thread_ratio(rows: list[dict]) -> float | None:
    """Seconds with half the threads / seconds with the main thread count, same run otherwise."""
    main = main_threads(rows)
    rows = [r for r in rows if ok(r)]
    half = [r for r in rows if r["stage"] == "concat" and _num(r, "threads") == main / 2]
    for rh in half:
        for rm in rows:
            same = (rm["stage"], rm["choice"], _num(rm, "n_genes")) == (
                rh["stage"], rh["choice"], _num(rh, "n_genes"))  # fmt: skip
            if same and _num(rm, "threads") == main and _num(rm, "seconds") > 0:
                # More threads never modelled as slower: a noisy ratio below 1 counts as 1.
                return max(1.0, _num(rh, "seconds") / _num(rm, "seconds"))
    return None


def estimates(pilot_rows: list[dict], n_genes_total: int, candidate_n: list[int],
              cores: list[int]) -> list[dict]:  # fmt: skip
    """One row per (stage, choice, N, cores): hours and peak_gb, or "not estimated".

    Per-gene stages: mean per-gene seconds * N / cores; memory is one job's peak per core.
    Concatenation, gCF: power-law fit of the main-thread-count times over N (gCF, timed once,
    scales linearly), then to other core counts by the measured half -> main thread ratio per
    doubling; memory linear in N through the origin. ASTRAL: power-law fit over the number of
    gene trees, one thread; memory with an intercept (the JVM's baseline). Failed runs are left
    out of every fit and listed in `failed_at`; `max_measured_n` is the largest N timed, so the
    size of the extrapolation shows. `feasible_here` is peak_gb <= 8 for the first core count
    (this PC), `n/a` for the others, and False from the smallest N that failed upwards.
    """
    ratio = thread_ratio(pilot_rows)
    main = main_threads(pilot_rows)
    groups: dict[tuple[str, str], list[dict]] = {}
    failed: dict[tuple[str, str], list[int]] = {}
    for r in pilot_rows:
        if not ok(r):
            failed.setdefault((r["stage"], r["choice"]), []).append(int(_num(r, "n_genes")))
            continue
        if r["stage"] == "concat" and _num(r, "threads") != main:
            continue  # the half-threads scaling run only gives the ratio
        groups.setdefault((r["stage"], r["choice"]), []).append(r)
    out = []
    for (stage, choice), rows in groups.items():
        times = sorted({(_num(r, "n_genes"), _num(r, "seconds")) for r in rows})
        mem = [(_num(r, "n_genes"), _num(r, "peak_mb")) for r in rows]
        fails = sorted(set(failed.get((stage, choice), [])))
        measured = int(max(n for n, _ in times))
        for n in candidate_n:
            if n > n_genes_total:
                continue
            for c in cores:
                seconds = peak_mb = None
                if stage in PER_GENE:
                    seconds = sum(_num(r, "seconds") for r in rows) / len(rows) * n / c
                    peak_mb = max(_num(r, "peak_mb") for r in rows) * c
                else:
                    curve = fit(times)
                    if curve:
                        seconds = curve[0] * n ** curve[1]
                    elif stage == "gcf" and len(times) == 1 and times[0][1] > 0:
                        seconds = times[0][1] / times[0][0] * n
                    if stage in SINGLE_THREAD:
                        intercept, slope = _linear(mem)
                        peak_mb = intercept + slope * n
                    else:
                        peak_mb = n * _linear_through_origin(mem)
                    if seconds is not None and stage in THREAD_SCALED and c != main:
                        seconds = seconds / ratio ** math.log2(c / main) if ratio else None
                hours = "not estimated" if seconds is None else seconds / 3600
                peak = peak_mb / 1024
                if c != cores[0]:
                    feasible = "n/a"
                elif fails and n >= fails[0]:
                    feasible = False
                else:
                    feasible = peak <= MAX_GB if hours != "not estimated" else "not estimated"
                out.append({"stage": stage, "choice": choice, "n_genes": n, "cores": c,
                            "hours": hours, "peak_gb": peak, "feasible_here": feasible,
                            "max_measured_n": measured,
                            "failed_at": ",".join(map(str, fails)) or "-"})  # fmt: skip
    return out


def read_tsv(path: Path) -> list[dict]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:] if line]


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            records[name] = ""
        elif name is not None:
            records[name] += line.strip()
    return records


def concat(prefix: str, models: dict[str, str], alns: list[Path]) -> None:
    """Supermatrix (missing taxa as gaps), a NEXUS partition file and one with each gene's model."""
    genes = [(p.stem, read_fasta(p)) for p in alns]
    taxa = sorted({t for _, rec in genes for t in rec})
    seqs = {t: [] for t in taxa}
    sets, parts, start = [], [], 1
    for gene, rec in genes:
        width = len(next(iter(rec.values())))
        for t in taxa:
            seqs[t].append(rec.get(t, "-" * width))
        sets.append(f"  charset {gene} = {start}-{start + width - 1};")
        parts.append(f"{models[gene]}:{gene}" if gene in models else f"LG+G4:{gene}")
        start += width
    Path(f"{prefix}.faa").write_text("".join(f">{t}\n{''.join(s)}\n" for t, s in seqs.items()))
    body = "\n".join(sets)
    Path(f"{prefix}.parts.nex").write_text(f"#nexus\nbegin sets;\n{body}\nend;\n")
    Path(f"{prefix}.models.nex").write_text(
        f"#nexus\nbegin sets;\n{body}\n  charpartition fixed = {', '.join(parts)};\nend;\n"
    )


def main(argv: list[str]) -> int:
    command, *args = argv
    if command == "sample":
        selected, seed, n_trees, n_concat, out = args
        genes = Path(selected).read_text().split()
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        # Two independent seeded samples; the concatenation sizes are prefixes of one shuffle,
        # so the 25 genes sit inside the 50, the 100 and the 200.
        shuffled = random.Random(int(seed)).sample(genes, min(int(n_concat), len(genes)))
        trees = random.Random(int(seed) + 1).sample(genes, min(int(n_trees), len(genes)))
        (out / "concat_genes.txt").write_text("".join(f"{g}\n" for g in shuffled))
        (out / "tree_genes.txt").write_text("".join(f"{g}\n" for g in trees))
    elif command == "usable":
        min_seqs, min_sites, *alns = args
        for aln in alns:
            rec = read_fasta(Path(aln)) if Path(aln).is_file() else {}
            if (
                len(rec) >= int(min_seqs)
                and rec
                and len(next(iter(rec.values()))) >= int(min_sites)
            ):
                print(aln)
    elif command == "concat":
        prefix, models_tsv, *alns = args
        models = dict(line.split("\t") for line in Path(models_tsv).read_text().splitlines())
        concat(prefix, models, [Path(a) for a in alns])
    elif command == "seconds":
        print(int(parse_time_v(Path(args[0]).read_text())[0]))
    elif command == "table":
        manifest, out = map(Path, args)
        lines = ["stage\tchoice\tn_genes\tthreads\tseconds\tpeak_mb\tstatus\n"]
        for line in manifest.read_text().splitlines():
            stage, choice, n, threads, timefile, *status = line.split("\t")
            seconds, peak = parse_time_v(Path(timefile).read_text())
            lines.append(
                f"{stage}\t{choice}\t{n}\t{threads}\t{seconds:.2f}\t{peak:.1f}"
                f"\t{status[0] if status else 'ok'}\n"
            )
        out.write_text("".join(lines))
    elif command == "estimates":
        pilot, total, out = args
        rows = estimates(read_tsv(Path(pilot)), int(total), CANDIDATE_N, CORES)
        fmt = lambda v: f"{v:.4g}" if isinstance(v, float) else str(v)  # noqa: E731
        keys = ["stage", "choice", "n_genes", "cores", "hours", "peak_gb", "feasible_here",
                "max_measured_n", "failed_at"]  # fmt: skip
        Path(out).write_text("\t".join(keys) + "\n" + "".join(
            "\t".join(fmt(r[k]) for k in keys) + "\n" for r in rows))  # fmt: skip
    else:
        raise SystemExit(f"unknown command {command}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
