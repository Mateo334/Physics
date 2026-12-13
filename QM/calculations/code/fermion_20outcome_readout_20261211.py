"""20-outcome random projective readout of physical fermion tangents."""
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
from fermion_ic_readout_20261211 import basis, gaussian
from fermion_sparse_staged_20261204 import hamiltonian

D, TOL = 20, 1e-10
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "fermion_20outcome_readout_20261211"


def effects_from_raw(raw):
    frame = raw.T @ raw.conj()
    eig, q = np.linalg.eigh(frame)
    assert eig.min() > 0
    inv = (q/np.sqrt(eig)) @ q.conj().T
    vectors = raw @ inv.T
    return np.einsum("ai,aj->aij", vectors, vectors.conj())


def read(effects, x):
    return np.einsum("aij,ji->a", effects, x, optimize=True).real


def main():
    OUT.mkdir(exist_ok=False)
    rng = np.random.default_rng(20261211)
    old_effects = effects_from_raw(gaussian(rng, (2*D*D, D)))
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
    effects = effects_from_raw(gaussian(np.random.default_rng(20261212), (D, D)))
    b = basis(D)
    complex_matrix = np.einsum("aij,kji->ak", effects, b, optimize=True)
    matrix = complex_matrix.real
    singular = np.linalg.svd(matrix, compute_uv=False)
    C = float(singular[0])
    rank_tol = max(matrix.shape)*np.finfo(float).eps*C
    rank = int(np.sum(singular > rank_tol))
    checks = {
        "povm_completeness_hs": float(np.linalg.norm(effects.sum(axis=0)-np.eye(D))),
        "effect_min_eigenvalue": float(np.linalg.eigvalsh(effects).min()),
        "projector_idempotence_max": float(np.max(np.linalg.norm(effects@effects-effects, axis=(1, 2)))),
        "basis_orthonormality_hs": float(np.linalg.norm(np.einsum("kij,lji->kl", b, b, optimize=True)-np.eye(D*D-1))),
        "basis_max_trace": float(np.max(np.abs(np.trace(b, axis1=1, axis2=2)))),
        "readout_max_imaginary": float(np.max(np.abs(complex_matrix.imag))),
        "state_hermiticity": float(np.max(np.linalg.norm(states-states.conj().transpose(0, 2, 1), axis=(1, 2)))),
        "tangent_hermiticity": float(np.max(np.linalg.norm(tangents-tangents.conj().transpose(0, 2, 1), axis=(1, 2)))),
        "tangent_trace": float(np.max(np.abs(np.trace(tangents, axis1=1, axis2=2)))),
    }
    assert b.shape == (399, D, D) and rank == 19
    assert checks["effect_min_eigenvalue"] > -TOL
    assert max(v for k, v in checks.items() if k != "effect_min_eigenvalue") < TOL
    previous_path = ROOT/"results"/"fermion_ic_readout_20261211"/"summary.json"
    previous = json.loads(previous_path.read_text())
    old_initial = np.array([np.linalg.norm(read(old_effects, v)) for v in tangents])
    checks["previous_initial_readout_replay_error"] = float(np.max(np.abs(old_initial-previous["initial_readout_norms"])))
    assert checks["previous_initial_readout_replay_error"] < TOL

    fd_errors = []
    for rho, a, v in zip(states, generators, tangents):
        raw_v = -1j*(a@rho-rho@a)
        u = expm(-1j*1e-5*a)
        fd = (read(effects, u@rho@u.conj().T)-read(effects, u.conj().T@rho@u))/(2e-5)
        fd_errors.append(np.linalg.norm(fd-read(effects, v)*np.linalg.norm(raw_v)))
    checks["finite_difference_readout_error"] = float(max(fd_errors))
    assert checks["finite_difference_readout_error"] < 1e-8
    initial = np.array([np.linalg.norm(read(effects, v)) for v in tangents])
    assert np.isfinite(initial).all() and initial.min() > TOL
    times = np.arange(1, 41)*.2
    hs = {"H_zero": np.zeros((D, D)), "next_nearest_0": hamiltonian(6, 3, 0).toarray(),
          "next_nearest_0.96": hamiltonian(6, 3, .96).toarray()}
    diag = dict(unitary_error=0., hamiltonian_hermiticity=0., tangent_norm_error=0.,
                state_trace_error=0., state_min_eigenvalue=1., matrix_direct_readout_error=0.,
                upper_singular_bound_violation=0.)
    rates = {}
    for name, h in hs.items():
        diag["hamiltonian_hermiticity"] = max(diag["hamiltonian_hermiticity"], float(np.linalg.norm(h-h.conj().T)))
        energy, q = np.linalg.eigh(h)
        rows = []
        for t in times:
            u = (q*np.exp(-1j*energy*t))@q.conj().T
            diag["unitary_error"] = max(diag["unitary_error"], float(np.linalg.norm(u.conj().T@u-np.eye(D))))
            row = []
            for i, (rho, v) in enumerate(zip(states, tangents)):
                vt, rt = u@v@u.conj().T, u@rho@u.conj().T
                norm = np.linalg.norm(vt)
                signal = read(effects, vt)
                visible = np.linalg.norm(signal)
                assert np.isfinite(visible) and visible > TOL
                coords = np.einsum("kij,ji->k", b, vt, optimize=True).real
                diag["matrix_direct_readout_error"] = max(diag["matrix_direct_readout_error"], float(np.linalg.norm(matrix@coords-signal)))
                diag["tangent_norm_error"] = max(diag["tangent_norm_error"], float(abs(norm-1)))
                diag["state_trace_error"] = max(diag["state_trace_error"], float(abs(np.trace(rt)-1)))
                diag["state_min_eigenvalue"] = min(diag["state_min_eigenvalue"], float(np.linalg.eigvalsh(rt).min()))
                diag["upper_singular_bound_violation"] = max(diag["upper_singular_bound_violation"], float(visible-C*norm))
                row.append(float(np.log(visible/initial[i])/t))
            rows.append(row)
        rates[name] = rows
    checks.update(diag)
    checks["zero_control_max_rate"] = float(np.max(np.abs(rates["H_zero"])))
    assert diag["state_min_eigenvalue"] > -TOL
    assert max(v for k, v in diag.items() if k != "state_min_eigenvalue") < TOL
    assert checks["zero_control_max_rate"] < TOL
    files = [Path(__file__), ROOT/"code"/"fermion_ic_readout_20261211.py",
             ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional; random rank-one projective measurement, not informationally complete",
                  command="python calculations/code/fermion_20outcome_readout_20261211.py",
                  source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                  preparation_seed=20261211, detector_seed=20261212,
                  preparation_replay="consume prior 800-vector draw, then generate four states and generators in prior order",
                  prior_summary_sha256=hashlib.sha256(previous_path.read_bytes()).hexdigest(),
                  tolerance=TOL, finite_difference_epsilon=1e-5, finite_difference_tolerance=1e-8,
                  rank_tolerance=float(rank_tol), blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
                  versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                  parameters=dict(L=6, N=3, d=D, outcomes=20, states=4, dt=.2,
                                  nearest_hopping=1, nearest_interaction=1, next_nearest=[0, .96]),
                  listed_rectangular_singular_values=singular.tolist(), rank=rank, domain_dimension=399,
                  domain_nullity=399-rank, c_full_domain=0., C=C,
                  smallest_resolved_nonzero_singular_value=float(singular[rank-1]),
                  condition=None, condition_explanation="infinite: full-domain minimum is zero",
                  finite_rate_bound=None, bound_explanation="no finite log(C/c)/T bound because c=0",
                  times=times.tolist(), initial_readout_norms=initial.tolist(), rates=rates, checks=checks)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["versions"]["matplotlib"] = matplotlib.__version__
        fig, ax = plt.subplots(figsize=(7, 4))
        for name, color in [("next_nearest_0", "tab:blue"), ("next_nearest_0.96", "tab:orange")]:
            ax.plot(times, rates[name], color=color, alpha=.7)
            ax.plot([], [], color=color, label=name)
        ax.axhline(0, color="gray", lw=.5)
        ax.set(xlabel="T", ylabel="directional readout rate")
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT/"rates.png", dpi=150)
        plt.close(fig)
    except ImportError:
        result["plot"] = "matplotlib unavailable"
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps({k: result[k] for k in ("rank", "c_full_domain", "C", "checks")}, indent=2))


if __name__ == "__main__":
    main()
