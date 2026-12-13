"""10,000-kick extension of the paper-k finite-time calculation."""
import csv
import hashlib
import json
import platform
import time
from pathlib import Path

import top_petz_classical_paper_k_20261208 as paper
import numpy as np
import scipy
import matplotlib

OUT = Path("calculations/results/top_petz_classical_10000_20261208")
OLD = paper.OUT / "curves.csv"
T = 10000


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    start = time.perf_counter()
    with OLD.open(newline="") as f:
        old = {(float(r["k"]), int(r["j"]), int(r["kick"])): r
               for r in csv.DictReader(f)}
    dense_errors = {}
    for j in (1, 3):
        for k in (.5, 7):
            horizons = (1, 2, 4, 8)
            a, _ = paper.fast.run(j, k, horizons)
            b, _ = paper.feedback.run(j, k, horizons)
            error = max(abs(a[str(t)]["log_sigma"] - b["petz"][str(t)]["log_sigma"])
                        for t in horizons)
            assert error < 1e-10
            dense_errors[f"{j},{k}"] = error
    paper.previous.T = T
    curves, checks, seconds = {}, {}, {}
    max_old_error = 0.
    for k in paper.KS:
        classical, classical_checks = paper.previous.classical_curve(k)
        curves[str(k)] = {"classical": classical, "petz": {}}
        checks[str(k)] = {"classical": classical_checks, "j": {}}
        for j in paper.SPINS:
            before = time.perf_counter()
            rates, diag = paper.fast.run(j, k, tuple(range(1, T+1)))
            values = [rates[str(t)]["rate"] for t in range(1, T+1)]
            for t in range(1, 65):
                row = old[k, j, t]
                max_old_error = max(max_old_error,
                    abs(values[t-1] - float(row["petz_max_hs_rate"])),
                    abs(classical[t-1] - float(row["classical_max_rate"])))
            assert max_old_error < 1e-10
            curves[str(k)]["petz"][str(j)] = values
            checks[str(k)]["j"][str(j)] = diag
            seconds[f"{k},{j}"] = time.perf_counter() - before
            print(f"k={k} j={j} seconds={seconds[f'{k},{j}']:.2f}", flush=True)
    OUT.mkdir()
    with (OUT / "curves.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["k", "j", "kick", "classical_max_rate", "petz_max_hs_rate"])
        for k in paper.KS:
            c = curves[str(k)]
            for j in paper.SPINS:
                for t in range(1, T+1):
                    w.writerow([k, j, t, c["classical"][t-1], c["petz"][str(j)][t-1]])
    files = [Path(__file__), Path(paper.__file__), Path(paper.previous.__file__),
             Path(paper.feedback.__file__), Path(paper.top.__file__), Path(paper.fast.__file__)]
    summary = {
        "status": "provisional finite-time numerics, not an asymptotic theorem",
        "command": "python calculations/code/top_petz_classical_10000_20261208.py",
        "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        "prior_csv_sha256": hashlib.sha256(OLD.read_bytes()).hexdigest(),
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "parameters": {"j": paper.SPINS, "k": paper.KS, "kicks": T, "theta": 1.1,
                       "phi": .7, "reference_coherent_weight": .8, "seed": None,
                       "blas_threads": 1, "tolerance": 1e-10,
                       "classical_fd_epsilon": 1e-6, "classical_fd_tolerance": 2e-8},
        "method": "Same full traceless-Hermitian HS optimized tangent and classical tangent as paper script; transfer product renormalized by spectral norm every step and log scales accumulated.",
        "max_old_64_rate_error": max_old_error, "dense_short_log_errors": dense_errors,
        "checks": checks, "case_seconds": seconds,
        "endpoints": {k: {"classical": c["classical"][-1],
                           "petz": {j: x[-1] for j, x in c["petz"].items()}}
                      for k, c in curves.items()},
        "total_seconds": time.perf_counter()-start,
        "limitations": "Single orbit; chaotic classical orbit loses pointwise accuracy at long times. Product rescaling avoids underflow but does not prove asymptotic convergence. Quantum and classical maxima act on different tangent spaces. No ensemble or semiclassical-limit claim."
    }
    with (OUT / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({"endpoints": summary["endpoints"], "max_old_error": max_old_error,
                      "total_seconds": summary["total_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
