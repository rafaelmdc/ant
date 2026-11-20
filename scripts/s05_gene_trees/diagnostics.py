"""MrBayes convergence, read from its output files (PDR, Steps 4-5 rules). Standard library only.

<prefix>.mcmc gives the generations run and the final average standard deviation of split
frequencies (ASDSF); <prefix>.pstat (from sump) gives each parameter's minimum ESS and PSRF.
A run that reached the generation cap is reported as stopped by the cap, never as converged
unless its ASDSF and ESS also meet the thresholds.
"""

from pathlib import Path


def _table(path: Path) -> list[dict]:
    lines = [x for x in path.read_text().splitlines() if x and not x.startswith("[")]
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=False)) for line in lines[1:]]


def _number(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def read_diagnostics(prefix: str, ngen: int, max_asdsf: float, min_ess: float) -> dict:
    last = _table(Path(f"{prefix}.mcmc"))[-1]
    generations, asdsf = int(last["Gen"]), float(last["AvgStdDev(s)"])
    stats = _table(Path(f"{prefix}.pstat"))
    ess = [v for r in stats if (v := _number(r.get("minESS"))) is not None]
    psrf = [v for r in stats if (v := _number(r.get("PSRF"))) is not None]
    lowest = min(ess) if ess else 0.0
    return {
        "generations": generations,
        "stopped_by": "cap" if generations >= ngen else "stoprule",
        "asdsf": asdsf,
        "min_ess": lowest,
        "max_psrf": max(psrf) if psrf else None,
        "converged": asdsf < max_asdsf and lowest > min_ess,
    }
