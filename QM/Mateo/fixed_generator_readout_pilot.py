"""Finite fixed-generator-norm pilot. Run from projects/chaos."""
import hashlib
import json
import platform
import sys
from pathlib import Path
from math import comb

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import expm

from optimized_readout_pilot import EPS, fermion, maps, syk, top

RUNS = 8
SEEDS = {"probability": 23, "petz": 123}
TOL = 1e-10


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    index = 1
    while True:
        OUT = Path(f"Mateo/fixed_generator_readout_pilot_v{index}")
        try:
            OUT.mkdir()
            break
        except FileExistsError:
            index += 1
    rows = []
    max_direct_error = 0.0
    for kind, seed in SEEDS.items():
        rng = np.random.default_rng(seed)
        for model in ("fermion", "SYK", "kicked_top"):
            d = {"fermion": comb(6, 3), "SYK": 8, "kicked_top": 8}[model]
            for run in range(RUNS):
                psi = rng.normal(size=d) + 1j * rng.normal(size=d)
                psi /= np.linalg.norm(psi)
                Q = np.linalg.qr(np.column_stack((psi, np.eye(d))))[0][:, 1:]
                rho = (1-EPS)*np.outer(psi, psi.conj()) + EPS*np.eye(d)/d
                assert abs(np.trace(rho)-1) < TOL
                assert np.linalg.eigvalsh(rho).min() > 0
                assert np.linalg.norm(Q.conj().T @ psi) < TOL
                if kind == "probability":
                    effects = np.array([np.diag(np.eye(d)[i]) for i in range(d)])
                else:
                    B = rng.normal(size=(4, d, d)) + 1j*rng.normal(size=(4, d, d))
                    W = B @ B.conj().transpose(0, 2, 1)
                    vals, vecs = np.linalg.eigh(W.sum(axis=0))
                    inv = (vecs / np.sqrt(vals)) @ vecs.conj().T
                    effects = inv @ W @ inv
                assert np.linalg.norm(effects.sum(axis=0)-np.eye(d)) < TOL
                assert np.linalg.eigvalsh(effects).min() > -TOL
                if model == "fermion":
                    periods = {str(c): [expm(-0.2j*fermion(6, 3, c))] for c in (0, 0.96)}
                elif model == "SYK":
                    H = syk(6, rng)
                    assert np.linalg.norm(H-H.conj().T) < TOL
                    periods = {"SYK": [expm(-0.2j*H)]}
                else:
                    periods = {str(k): top(k, 2) for k in (0.5, 2.5, 4, 5)}
                for param, period in periods.items():
                    assert all(np.linalg.norm(U.conj().T@U-np.eye(d)) < TOL for U in period)
                    # The tangent norm under identity evolution is exactly sqrt(2)(1-eps)||v||.
                    v = Q[:, 0] / np.sqrt(2)
                    A = 1j*(np.outer(v, psi.conj())-np.outer(psi, v.conj()))
                    tangent = -1j*(A@rho-rho@A)
                    assert abs(np.linalg.norm(A)-1) < TOL
                    assert abs(np.linalg.norm(tangent)-(1-EPS)) < TOL
                    state, basis = psi.copy(), Q.copy()
                    for i in range(1, 21):
                        U = period[(i-1) % len(period)]
                        state, basis = U @ state, U @ basis
                        t = i * (0.5 if model == "kicked_top" else 0.2)
                        M = maps(state, basis, effects, kind == "petz")
                        _, singular, vh = np.linalg.svd(M, full_matrices=False)
                        x = vh[0] / np.sqrt(2)
                        v = basis @ (x[:d-1]+1j*x[d-1:])
                        A = 1j*(np.outer(v, state.conj())-np.outer(state, v.conj()))
                        rho_t = (1-EPS)*np.outer(state, state.conj())+EPS*np.eye(d)/d
                        tangent = -1j*(A@rho_t-rho_t@A)
                        dp = np.trace(effects @ tangent, axis1=1, axis2=2).real
                        if kind == "probability":
                            direct = np.linalg.norm(dp)
                        else:
                            sqrt_rho = np.sqrt(EPS/d)*np.eye(d) + (
                                np.sqrt(1-EPS+EPS/d)-np.sqrt(EPS/d)
                            )*np.outer(state, state.conj())
                            q = np.trace(effects @ rho_t, axis1=1, axis2=2).real
                            assert q.min() > 0
                            direct = np.linalg.norm(np.einsum(
                                "i,ijk->jk", dp/q, sqrt_rho @ effects @ sqrt_rho))
                        opt = singular[0]/np.sqrt(2)
                        err = abs(direct-opt)
                        max_direct_error = max(max_direct_error, err)
                        assert abs(np.linalg.norm(A)-1) < TOL
                        assert err < TOL and opt > 0
                        rows.append(dict(kind=kind, model=model, parameter=param,
                                         run=run, time=t, optimum=float(opt),
                                         rate=float(np.log(opt)/t)))
    for kind in SEEDS:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
        for ax, model in zip(axes, ("fermion", "SYK", "kicked_top")):
            subset = [r for r in rows if r["kind"] == kind and r["model"] == model]
            for param in dict.fromkeys(r["parameter"] for r in subset):
                lines = np.array([[r["rate"] for r in subset if r["parameter"] == param
                                   and r["run"] == run] for run in range(RUNS)])
                times = [r["time"] for r in subset if r["parameter"] == param and r["run"] == 0]
                line, = ax.plot(times, lines.mean(axis=0), label=param)
                for y in lines:
                    ax.plot(times, y, color=line.get_color(), alpha=0.13, linewidth=0.7)
            ax.set_title(model)
            ax.set_xlabel("time")
            ax.axhline(0, color="black", linewidth=0.5)
            ax.legend(title="parameter")
        axes[0].set_ylabel("r(t) = log(max readout norm) / t")
        fig.suptitle(f"{kind}: {RUNS} realizations; bold mean, faint individual")
        fig.tight_layout()
        fig.savefig(OUT / f"{kind}.png", dpi=160)
        plt.close(fig)
    metadata = {
        "status": "provisional finite pilot",
        "command": "python " + " ".join(sys.argv),
        "seeds": SEEDS, "runs_per_model_and_kind": RUNS, "epsilon": EPS,
        "tolerance_absolute": TOL, "max_direct_singular_vector_error": max_direct_error,
        "parameters": {"fermion": "L=6, particles=3, couplings 0 and 0.96, dt=0.2",
                       "SYK": "N=6, independent Hamiltonian per realization, dt=0.2",
                       "kicked_top": "j=3.5, p=pi/2, k=0.5,2.5,4,5, two substeps per period",
                       "time_points": 20},
        "readouts": {"probability": "computational-basis PVM",
                     "petz": "random four-outcome POVM and state-dependent Petz recovery"},
        "matching": "Within each kind/model/run, initial state and readout shared across parameters; SYK Hamiltonians resampled per run. Kinds use different seeds.",
        "observable": "r(t)=log(sigma_max(M_t)/sqrt(2))/t, independently optimized over initial Hermitian A with HS norm 1, tangent -i[A,rho]. No initial-readout normalization.",
        "averaging": "Arithmetic mean of individual r(t), not log of mean optimum.",
        "python": platform.python_version(), "numpy": np.__version__,
        "scipy": scipy.__version__, "matplotlib": matplotlib.__version__,
        "script_sha256": digest(__file__),
        "helper_sha256": digest(Path(__file__).with_name("optimized_readout_pilot.py")),
    }
    with (OUT / "data.json").open("x", encoding="utf-8") as f:
        json.dump({"metadata": metadata, "results": rows}, f, indent=2, allow_nan=False)
    print("Saved", OUT, "rows", len(rows), "max direct error", max_direct_error)


if __name__ == "__main__":
    main()
