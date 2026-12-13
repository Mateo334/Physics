"""Four matched top orbits and maximal Petz feedback; finite-time pilot."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import csv
import hashlib
import json
import platform
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

import top_full_feedback_20261207 as feedback
import top_matched_max_20261207 as top
import top_petz_classical_comparison_20261208 as previous
import top_petz_rankone_transfer_20261208 as fast

OUT = Path("calculations/results/top_petz_classical_k3456_fast_20261208")
SPINS, KS, T, TOL = (3, 5, 10, 20, 40), (3, 4, 5, 6), 64, 1e-10


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    start = time.perf_counter()
    dense = feedback.brute_validation()
    fast_validation = {}
    for j in (1, 3, 5):
        for k in (3, 6):
            horizons = (1, 2, 4, 8)
            a, _ = fast.run(j, k, horizons)
            b, _ = feedback.run(j, k, horizons)
            err = max(abs(a[str(t)]["log_sigma"] - b["petz"][str(t)]["log_sigma"])
                      for t in horizons)
            assert err < TOL
            fast_validation[f"j={j},k={k}"] = err
    curves, checks, timings = {}, {}, {}
    for k in KS:
        c, cc = previous.classical_curve(k)
        curves[str(k)] = {"classical": c, "classical_4096": top.classical_rates(k)[4096],
                          "petz": {}}
        checks[str(k)] = {"classical": cc, "j": {}}
        for j in SPINS:
            t0 = time.perf_counter()
            u, psi = feedback.setup(j, k)
            d = len(psi)
            rho = .8*np.outer(psi, psi.conj()) + .2*np.eye(d)/d
            m = np.arange(-j, j+1)
            jp = np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)), -1)
            spins = np.array([(jp+jp.T)/2, (jp-jp.T)/(2j), np.diag(m)])
            polarization_error = float(np.max(abs(np.einsum("i,aij,j->a", psi.conj(), spins, psi)/j - top.n0)))
            trace_error = float(abs(np.trace(rho)-1))
            herm_error = float(np.linalg.norm(rho-rho.conj().T))
            mineig = float(np.linalg.eigvalsh(rho).min())
            assert polarization_error < TOL and trace_error < TOL and herm_error < TOL and mineig > 0
            rates, diag = fast.run(j, k, tuple(range(1, T+1)))
            curves[str(k)]["petz"][str(j)] = [rates[str(t)]["rate"] for t in range(1, T+1)]
            checks[str(k)]["j"][str(j)] = dict(diag, initial_polarization_error=polarization_error,
                initial_trace_error=trace_error, initial_hermiticity_error=herm_error,
                initial_min_eigenvalue=mineig)
            timings[f"k={k},j={j}"] = time.perf_counter()-t0
            print(f"k={k} j={j} seconds={timings[f'k={k},j={j}']:.2f}", flush=True)
    OUT.mkdir()
    with (OUT/"curves.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["k", "j", "kick", "classical_max_rate", "petz_max_hs_rate"])
        for k in KS:
            for j in SPINS:
                c = curves[str(k)]
                for t in range(1, T+1):
                    w.writerow([k, j, t, c["classical"][t-1], c["petz"][str(j)][t-1]])
    fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True, sharey=True)
    colors = ("tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple")
    styles = ("-", "--", "-.", ":", (0, (5, 2, 1, 2)))
    for ax, k in zip(axes.flat, KS):
        c = curves[str(k)]
        ax.plot(range(1, T+1), c["classical"], color="black", lw=2.5, label="Classical maximum")
        for j, color, style in zip(SPINS, colors, styles):
            ax.plot(range(1, T+1), c["petz"][str(j)], color=color, ls=style,
                    lw=1.6, label=f"Petz j={j}")
        ax.axhline(0, color="gray", lw=.6)
        ax.set_title(f"k={k}")
        ax.grid(alpha=.2)
        ax.legend(fontsize=8, loc="lower right")
    for ax in axes[-1, :]:
        ax.set_xlabel("kick")
    for ax in axes[:, 0]:
        ax.set_ylabel("log maximal singular value / kick")
    fig.suptitle("Matched kicked top: classical tangent and full-HS Petz feedback")
    fig.tight_layout()
    fig.savefig(OUT/"comparison.png", dpi=170)
    plt.close(fig)
    sources = [Path(__file__), Path(previous.__file__), Path(feedback.__file__), Path(top.__file__), Path(fast.__file__)]
    summary = {
        "status": "finite-time numerical pilot; not an asymptotic or semiclassical theorem",
        "command": "python calculations/code/top_petz_classical_k3456_fast_20261208.py",
        "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "parameters": {"j": SPINS, "k": KS, "theta": 1.1, "phi": .7, "kicks": T,
                       "reference_coherent_weight": .8, "seed": None, "blas_threads": 1,
                       "tol": TOL, "fd_epsilon": 1e-6, "fd_tolerance": 2e-8},
        "method": "U=exp(-i k Jz^2/(2j)) exp(-i pi Jy/2). Each step evolve tangent by U and apply common-reference Petz for fixed rank-one Jz measurement using the unmeasured reference U^t rho0 U^-t; feed recovered tangent forward. Largest singular value on all traceless Hermitian inputs in physical initial HS norm. Classical map is Ry(pi/2), then Rz(k*z_after_rotation); largest derivative singular value on the initial 2D sphere tangent plane in Euclidean metric. Singular values are rescaled each step. Rank-one transfer and Gram formulas are used; positivity and Hermiticity of recovered outputs follow from their outer-product form.",
        "endpoint_64": {k: {"classical": v["classical"][-1],
                            "petz": {j: q[-1] for j, q in v["petz"].items()}}
                        for k, v in curves.items()},
        "long_classical_rates_4096": {k: v["classical_4096"] for k, v in curves.items()},
        "dense_reference": dense, "fast_vs_dense_max_log_errors": fast_validation,
        "checks": checks, "case_seconds": timings,
        "total_seconds_before_summary": time.perf_counter()-start,
        "limitations": "Single orbit, one measurement and mixed-state prescription; no global or k=3 regularity classification. Long chaotic trajectories are subject to numerical orbit error. Full HS and 2D classical maxima optimize over different spaces. Stable renormalization prevents underflow but does not establish convergence in j or time. No ensemble or semiclassical-limit claim."
    }
    with (OUT/"summary.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({"endpoint_64": summary["endpoint_64"],
                      "long_classical_rates_4096": summary["long_classical_rates_4096"],
                      "total_seconds": summary["total_seconds_before_summary"]}, indent=2))


if __name__ == "__main__":
    main()
