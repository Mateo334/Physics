"""Reproducible matched finite-time maximal HS feedback and sphere stretching."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

import top_full_feedback_20261207 as feedback
import top_matched_max_20261207 as top

OUT = Path("calculations/results/top_petz_classical_comparison_20261208_v2")
T, TOL = 64, 1e-10


def classical_curve(k):
    n, v, logscale = top.n0.copy(), top.frame.copy(), 0.
    curve, max_fd, max_sphere, max_tangent = [], 0., 0., 0.
    eps = 1e-6
    for t in range(1, T + 1):
        # Check the derivative along both current orthonormal tangent directions.
        e1 = np.cross(n, [0., 0., 1.])
        if np.linalg.norm(e1) < 1e-8:
            e1 = np.cross(n, [0., 1., 0.])
        e1 /= np.linalg.norm(e1)
        basis = np.column_stack((e1, np.cross(n, e1)))
        _, derivative = top.classical(n, basis, k)
        for i in range(2):
            x = basis[:, i]
            plus = top.classical(n*np.cos(eps) + x*np.sin(eps), basis, k)[0]
            minus = top.classical(n*np.cos(eps) - x*np.sin(eps), basis, k)[0]
            max_fd = max(max_fd, float(np.linalg.norm((plus-minus)/(2*eps) - derivative[:, i])))
        n, v = top.classical(n, v, k)
        max_sphere = max(max_sphere, abs(float(np.linalg.norm(n)-1)))
        n /= np.linalg.norm(n)
        max_tangent = max(max_tangent, float(np.linalg.norm(n@v)))
        v -= np.outer(n, n@v)
        gain = np.linalg.svd(v, compute_uv=False)[0]
        v /= gain
        logscale += np.log(gain)
        curve.append(logscale/t)
    assert max_fd < 2e-8 and max_sphere < TOL and max_tangent < TOL
    return curve, {"max_derivative_fd_error": max_fd, "max_sphere_error": max_sphere,
                   "max_tangent_error_before_projection": max_tangent}


def single_tangent(j, k):
    u, psi = feedback.setup(j, k)
    d = len(psi)
    m = np.arange(-j, j+1)
    jp = np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)), -1)
    spins = np.array([(jp+jp.T)/2, (jp-jp.T)/(2j), np.diag(m)])
    generator = np.einsum("i,ijk->jk", np.cross(top.n0, top.frame[:, 0]), spins)
    pure = np.outer(psi, psi.conj())
    x = -.8j * (generator@pure-pure@generator)
    physical_norm = np.linalg.norm(x)
    a = feedback.outputs(psi, d, "petz")
    initial = np.einsum("i,iab->ab", np.diag(x).real, a)
    visible = np.linalg.norm(initial)
    assert visible > 1e-14 and abs(np.trace(x)) < TOL
    x /= visible
    logs, rates = 0., []
    for t in range(1, T+1):
        psi = u@psi
        x = u@x@u.conj().T
        a = feedback.outputs(psi, d, "petz")
        x = np.einsum("i,iab->ab", np.diag(x).real, a)
        x -= np.trace(x) * np.eye(d)/d
        gain = np.linalg.norm(x)
        assert gain > 0 and np.isfinite(gain)
        x /= gain
        logs += np.log(gain)
        rates.append(logs/t)
    return rates, {"initial_physical_hs": float(physical_norm),
                   "initial_petz_hs": float(visible),
                   "initial_petz_visibility": float(visible/physical_norm)}


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    dense = feedback.brute_validation()
    curves, checks = {}, {}
    for k in (0, 6):
        classical, classical_check = classical_curve(k)
        long_rate = top.classical_rates(k)[4096]
        curves[str(k)] = {"classical": classical, "classical_4096": long_rate,
                          "identity": [0.] * T, "j": {}}
        checks[str(k)] = {"classical": classical_check, "j": {}}
        for j in (5, 10, 20):
            u, psi = feedback.setup(j, k)
            d = len(psi)
            rho = .8 * np.outer(psi, psi.conj()) + .2 * np.eye(d)/d
            m = np.arange(-j, j+1)
            jp = np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)), -1)
            spins = np.array([(jp+jp.T)/2, (jp-jp.T)/(2j), np.diag(m)])
            polar_error = float(np.max(abs(np.einsum("i,aij,j->a", psi.conj(), spins, psi)/j - top.n0)))
            trace_error = float(abs(np.trace(rho)-1))
            herm_error = float(np.linalg.norm(rho-rho.conj().T))
            mineig = float(np.linalg.eigvalsh(rho).min())
            assert polar_error < TOL and trace_error < TOL and herm_error < TOL and mineig > 0
            rates, diag = feedback.run(j, k, tuple(range(1, T+1)))
            curves[str(k)]["j"][str(j)] = {
                kind: [rates[kind][str(t)]["rate"] for t in range(1, T+1)]
                for kind in ("petz", "pinching")}
            single, single_check = single_tangent(j, k)
            curves[str(k)]["j"][str(j)]["single_readout_normalized"] = single
            checks[str(k)]["j"][str(j)] = dict(diag, initial_polarization_error=polar_error,
                initial_trace_error=trace_error, initial_hermiticity_error=herm_error,
                initial_min_eigenvalue=mineig, single_tangent=single_check)
    assert max(abs(x) for x in curves["0"]["classical"]) < TOL
    pinching_difference = max(abs(a-b) for j in ("5", "10", "20")
        for a, b in zip(curves["0"]["j"][j]["pinching"], curves["6"]["j"][j]["pinching"]))
    assert pinching_difference < TOL
    OUT.mkdir()
    with (OUT / "curves.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["k", "j", "kick", "classical_max_rate", "petz_max_hs_rate",
                    "pinching_max_hs_rate", "identity_max_hs_rate",
                    "single_petz_initial_readout_normalized_rate"])
        for k in (0, 6):
            c = curves[str(k)]
            for j in (5, 10, 20):
                q = c["j"][str(j)]
                for t in range(1, T+1):
                    w.writerow([k, j, t, c["classical"][t-1], q["petz"][t-1],
                                q["pinching"][t-1], 0, q["single_readout_normalized"][t-1]])
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for ax, k in zip(axes, (0, 6)):
        c = curves[str(k)]
        ax.plot(range(1, T+1), c["classical"], color="black", lw=2, label="classical maximum")
        for j, color in zip((5, 10, 20), ("tab:blue", "tab:orange", "tab:green")):
            ax.plot(range(1, T+1), c["j"][str(j)]["petz"], color=color, label=f"Petz j={j}")
        ax.plot(range(1, T+1), c["j"]["10"]["single_readout_normalized"],
                color="tab:purple", ls=":", label="single tangent j=10, readout norm")
        ax.axhline(0, color="gray", ls="--", label="identity / unitary control")
        ax.set(title=f"k={k}, same initial point", xlabel="kick")
        ax.grid(alpha=.2)
    axes[0].set_ylabel("log maximal singular value / kick")
    axes[1].legend(fontsize=8, loc="lower right")
    fig.suptitle("Kicked top: classical tangent vs common-reference Petz feedback")
    fig.tight_layout()
    fig.savefig(OUT / "comparison.png", dpi=170)
    plt.close(fig)
    files = [Path(__file__), Path(feedback.__file__), Path(top.__file__)]
    summary = {
        "status": "finite-time numerical pilot; not an asymptotic or semiclassical theorem",
        "command": "python calculations/code/top_petz_classical_comparison_20261208.py",
        "source_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "parameters": {"j": [5, 10, 20], "k": [0, 6], "theta": 1.1, "phi": .7,
                       "kicks": T, "reference_coherent_weight": .8, "seed": None,
                       "blas_threads": 1, "tol": TOL, "fd_epsilon": 1e-6,
                       "fd_tolerance": 2e-8},
        "method": "U=exp(-i k Jz^2/(2j)) exp(-i pi Jy/2). Each step evolve the tangent by U, then apply common-reference Petz for fixed rank-one Jz measurement using the unmeasured reference U^t rho0 U^-t; feed the recovered tangent into the next step. Largest singular value on all traceless Hermitian inputs in physical initial HS norm. Single tangent is the physical polar preparation derivative, divided by its initial Petz readout HS norm, then actually fed back; unlike endpoint-only scalar rescaling it is a product of Petz maps. Classical map is Ry(pi/2), then Rz(k*z_after_rotation); largest singular value of derivative on the two-dimensional initial sphere tangent plane in Euclidean metric. Identity control is analytically exactly zero; same for unitary-only HS.",
        "long_classical_rates_4096": {k: v["classical_4096"] for k, v in curves.items()},
        "endpoint_64": {k: {"classical": v["classical"][-1],
                            "petz": {j: q["petz"][-1] for j, q in v["j"].items()},
                            "single_readout_normalized": {j: q["single_readout_normalized"][-1] for j, q in v["j"].items()},
                            "pinching": {j: q["pinching"][-1] for j, q in v["j"].items()}}
                        for k, v in curves.items()},
        "dense_reference": dense, "pinching_max_abs_k_difference": pinching_difference, "checks": checks,
        "limitations": "Single orbit, one measurement and mixed-state prescription; k=6 is orbit-specific finite-time chaotic behavior, not a phase-space classification. Long chaotic trajectories are subject to numerical orbit error. Full HS and 2D classical maxima optimize over different spaces. Stable renormalization prevents underflow but does not establish convergence in j or time. Pinching is a separate feedback control, not the Petz map. No ensemble or semiclassical-limit claim."
    }
    with (OUT / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({"endpoint_64": summary["endpoint_64"],
                      "long_classical_rates_4096": summary["long_classical_rates_4096"],
                      "dense_reference": dense}, indent=2))


if __name__ == "__main__":
    main()
