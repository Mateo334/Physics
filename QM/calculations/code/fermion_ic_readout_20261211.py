"""Fixed random IC POVM, uninterrupted fermion tangent endpoint pilot."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm
from fermion_sparse_staged_20261204 import hamiltonian

SEED, D, TOL = 20261211, 20, 1e-10
OUT = Path(__file__).resolve().parents[1] / "results" / "fermion_ic_readout_20261211"


def gaussian(rng, shape):
    return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/np.sqrt(2)


def basis(d):
    b = []
    for k in range(1, d):
        x = np.zeros((d, d), complex)
        x[np.arange(k), np.arange(k)] = 1
        x[k, k] = -k
        b.append(x/np.sqrt(k*(k+1)))
    for j in range(d):
        for k in range(j+1, d):
            x = np.zeros((d, d), complex)
            x[j, k] = x[k, j] = 1/np.sqrt(2)
            b.append(x)
            x = np.zeros((d, d), complex)
            x[j, k], x[k, j] = -1j/np.sqrt(2), 1j/np.sqrt(2)
            b.append(x)
    return np.array(b)


def main():
    # Refuse reruns instead of replacing existing data.
    OUT.mkdir(exist_ok=False)
    rng = np.random.default_rng(SEED)
    raw = gaussian(rng, (2*D*D, D))
    frame = raw.T @ raw.conj()
    eig, q = np.linalg.eigh(frame)
    assert eig.min() > 0
    inv = (q/np.sqrt(eig)) @ q.conj().T
    vectors = raw @ inv.T
    effects = np.einsum("ai,aj->aij", vectors, vectors.conj())
    b = basis(D)
    matrix_complex = np.einsum("aij,kji->ak", effects, b, optimize=True)
    matrix = matrix_complex.real
    singular = np.linalg.svd(matrix, compute_uv=False)
    c, C = singular[-1], singular[0]
    rank_tol = max(matrix.shape)*np.finfo(float).eps*C
    rank = int(np.sum(singular > rank_tol))
    checks = {
        "povm_completeness_hs": float(np.linalg.norm(effects.sum(axis=0)-np.eye(D))),
        "effect_min_eigenvalue": float(np.linalg.eigvalsh(effects).min()),
        "basis_orthonormality_hs": float(np.linalg.norm(
            np.einsum("kij,lji->kl", b, b, optimize=True)-np.eye(D*D-1))),
        "basis_max_trace": float(np.max(np.abs(np.trace(b, axis1=1, axis2=2)))),
        "readout_max_imaginary": float(np.max(np.abs(matrix_complex.imag))),
    }
    assert b.shape == (399, D, D) and rank == 399 and c > rank_tol
    assert checks["povm_completeness_hs"] < TOL and checks["effect_min_eigenvalue"] > -TOL
    assert checks["basis_orthonormality_hs"] < TOL and checks["basis_max_trace"] < TOL
    assert checks["readout_max_imaginary"] < TOL

    states, tangents, generators = [], [], []
    for _ in range(4):
        psi = gaussian(rng, D)
        psi /= np.linalg.norm(psi)
        rho = .7*np.outer(psi, psi.conj()) + .3*np.eye(D)/D
        a = gaussian(rng, (D, D))
        a = (a+a.conj().T)/2
        v = -1j*(a@rho-rho@a)
        v /= np.linalg.norm(v)
        states.append(rho)
        tangents.append(v)
        generators.append(a)
    states, tangents = np.array(states), np.array(tangents)
    checks.update(state_trace_error=float(np.max(np.abs(np.trace(states, axis1=1, axis2=2)-1))),
                  state_min_eigenvalue=float(np.linalg.eigvalsh(states).min()),
                  state_hermiticity=float(np.max(np.linalg.norm(states-states.conj().transpose(0, 2, 1), axis=(1, 2)))),
                  tangent_trace=float(np.max(np.abs(np.trace(tangents, axis1=1, axis2=2)))),
                  tangent_hermiticity=float(np.max(np.linalg.norm(tangents-tangents.conj().transpose(0, 2, 1), axis=(1, 2)))))
    assert checks["state_trace_error"] < TOL and checks["state_min_eigenvalue"] > -TOL
    assert max(checks["state_hermiticity"], checks["tangent_trace"], checks["tangent_hermiticity"]) < TOL

    def read(x):
        return np.einsum("aij,ji->a", effects, x, optimize=True).real

    eps = 1e-5
    fd_errors = []
    for rho, a, v in zip(states, generators, tangents):
        raw_v = -1j*(a@rho-rho@a)
        u = expm(-1j*eps*a)
        um = u.conj().T
        fd = (read(u@rho@um)-read(um@rho@u))/(2*eps)
        fd_errors.append(np.linalg.norm(fd-read(v)*np.linalg.norm(raw_v)))
    checks["finite_difference_readout_hs"] = float(max(fd_errors))
    assert checks["finite_difference_readout_hs"] < 1e-8

    times = np.arange(1, 41)*.2
    hs = {"H_zero": np.zeros((D, D)), "next_nearest_0": hamiltonian(6, 3, 0).toarray(),
          "next_nearest_0.96": hamiltonian(6, 3, .96).toarray()}
    rates, diagnostics = {}, {"unitary_error": 0., "hamiltonian_hermiticity": 0.,
                              "tangent_norm_error": 0., "state_trace_error": 0.,
                              "state_min_eigenvalue": 1., "singular_bound_violation": 0.,
                              "matrix_direct_readout_error": 0., "rate_bound_violation": 0.}
    initial = np.array([np.linalg.norm(read(v)) for v in tangents])
    for name, h in hs.items():
        diagnostics["hamiltonian_hermiticity"] = max(diagnostics["hamiltonian_hermiticity"], float(np.linalg.norm(h-h.conj().T)))
        energy, q = np.linalg.eigh(h)
        rows = []
        for t in times:
            u = (q*np.exp(-1j*energy*t))@q.conj().T
            diagnostics["unitary_error"] = max(diagnostics["unitary_error"], float(np.linalg.norm(u.conj().T@u-np.eye(D))))
            row = []
            for i, (rho, v) in enumerate(zip(states, tangents)):
                vt, rt = u@v@u.conj().T, u@rho@u.conj().T
                norm = np.linalg.norm(vt)
                signal = read(vt)
                visible = np.linalg.norm(signal)
                coords = np.einsum("kij,ji->k", b, vt, optimize=True).real
                diagnostics["matrix_direct_readout_error"] = max(diagnostics["matrix_direct_readout_error"], float(np.linalg.norm(matrix@coords-signal)))
                diagnostics["tangent_norm_error"] = max(diagnostics["tangent_norm_error"], float(abs(norm-1)))
                diagnostics["state_trace_error"] = max(diagnostics["state_trace_error"], float(abs(np.trace(rt)-1)))
                diagnostics["state_min_eigenvalue"] = min(diagnostics["state_min_eigenvalue"], float(np.linalg.eigvalsh(rt).min()))
                diagnostics["singular_bound_violation"] = max(diagnostics["singular_bound_violation"], float(c*norm-visible), float(visible-C*norm))
                rate = np.log(visible/initial[i])/t
                diagnostics["rate_bound_violation"] = max(diagnostics["rate_bound_violation"], float(abs(rate)-np.log(C/c)/t))
                row.append(float(rate))
            rows.append(row)
        rates[name] = rows
    checks.update(diagnostics)
    checks["zero_control_max_rate"] = float(np.max(np.abs(rates["H_zero"])))
    assert checks["state_min_eigenvalue"] > -TOL
    assert max(v for k, v in diagnostics.items() if k != "state_min_eigenvalue") < TOL
    assert checks["zero_control_max_rate"] < TOL
    result = dict(status="provisional bounded pilot; random IC POVM, not SIC",
                  command="python calculations/code/fermion_ic_readout_20261211.py",
                  code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  seed=SEED, tolerance=TOL, finite_difference_epsilon=eps,
                  finite_difference_tolerance=1e-8, rank_tolerance=float(rank_tol),
                  versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                  blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
                  parameters=dict(L=6, N=3, d=D, outcomes=2*D*D, states=4, dt=.2,
                                  nearest_hopping=1, nearest_interaction=1, next_nearest=[0, .96]),
                  singular_values=singular.tolist(), rank=rank, c=float(c), C=float(C),
                  condition=float(C/c), times=times.tolist(), bound=(np.log(C/c)/times).tolist(),
                  initial_readout_norms=initial.tolist(), rates=rates, checks=checks)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["versions"]["matplotlib"] = matplotlib.__version__
        fig, ax = plt.subplots(figsize=(7, 4))
        for name, color in [("next_nearest_0", "tab:blue"), ("next_nearest_0.96", "tab:orange")]:
            ax.plot(times, rates[name], color=color, alpha=.7)
            ax.plot([], [], color=color, label=name)
        ax.plot(times, result["bound"], "k--", lw=1, label="±log(C/c)/T")
        ax.plot(times, -np.array(result["bound"]), "k--", lw=1)
        ax.axhline(0, color="gray", lw=.5)
        ax.set(xlabel="T", ylabel="directional readout rate")
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT/"rates.png", dpi=150)
        plt.close(fig)
    except ImportError:
        result["plot"] = "matplotlib unavailable"
    (OUT/"summary.json").write_text(json.dumps(result, indent=2))
    print(json.dumps({k: result[k] for k in ("c", "C", "condition", "rank", "checks")}, indent=2))


if __name__ == "__main__":
    main()
