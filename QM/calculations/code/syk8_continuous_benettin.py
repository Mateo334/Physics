"""Finite-time instantaneous readout, with underlying HS Benettin rescaling."""
import csv
import hashlib
import itertools
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "syk8_continuous_benettin_20261130"
SEED, EPS, DT, END, COUNT = 20261130, 1e-6, 0.1, 20, 20


def comm(h, x):
    return -1j * (h @ x - x @ h)


def main():
    rng = np.random.default_rng(SEED)
    eye = np.eye(16, dtype=complex)
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]], complex)
    z = np.diag([1, -1]).astype(complex)
    i2 = np.eye(2, dtype=complex)
    chi = []
    for site in range(4):
        for pauli in (x, y):
            ops = [z if k < site else pauli if k == site else i2 for k in range(4)]
            a = ops[0]
            for op in ops[1:]:
                a = np.kron(a, op)
            chi.append(a / np.sqrt(2))
    clifford_err = max(np.linalg.norm(a @ b + b @ a - (eye if j == k else 0))
                       for j, a in enumerate(chi) for k, b in enumerate(chi))
    h = np.zeros((16, 16), complex)
    for ids in itertools.combinations(range(8), 4):
        h += rng.normal(scale=np.sqrt(6 / 8**3)) * np.linalg.multi_dot([chi[j] for j in ids])
    ket = np.ones(16, complex) / 4
    rho = 0.9 * np.outer(ket, ket.conj()) + 0.1 * eye / 16
    srho = np.sqrt(0.1 / 16) * eye + (
        np.sqrt(0.9 + 0.1 / 16) - np.sqrt(0.1 / 16)) * np.outer(ket, ket.conj())
    projectors = np.array([np.diag([int(k // 4 == j) for k in range(16)])
                           for j in range(4)])
    generators = []
    for _ in range(COUNT):
        g = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
        g = (g + g.conj().T) / 2
        generators.append(g / np.linalg.norm(g))

    def readout(r, s, d):
        q = np.einsum("aij,ji->a", projectors, r).real
        p = np.einsum("aij,ji->a", projectors, d).real
        return np.einsum("a,aij->ij", p / q, s @ projectors @ s)

    def evolve(u, m):
        return u @ m @ u.conj().T

    u = expm(-1j * h * DT)
    ds = np.array([evolve(expm(-1j * EPS * a), rho) - rho for a in generators])
    initial_norms = np.linalg.norm(ds, axis=(1, 2))
    states = ds / initial_norms[:, None, None]
    logscale = np.zeros(COUNT)
    times = np.arange(round(END / DT) + 1) * DT
    readouts = np.empty((COUNT, len(times)))
    max_trace_error = max_norm_drift = max_herm_error = 0.0
    max_telescoping_error = 0.0
    min_eig, min_q = 1.0, 1.0
    r, s = rho.copy(), srho.copy()
    for k, t in enumerate(times):
        min_eig = min(min_eig, np.linalg.eigvalsh(r).min())
        min_q = min(min_q, np.einsum("aij,ji->a", projectors, r).real.min())
        max_trace_error = max(max_trace_error, abs(np.trace(r) - 1),
                              np.max(np.abs(np.trace(states, axis1=1, axis2=2))))
        max_herm_error = max(max_herm_error, np.linalg.norm(r - r.conj().T))
        direct_u = expm(-1j * h * t)
        unscaled = evolve(direct_u, ds)
        reconstructed_norms = initial_norms * np.exp(logscale)
        max_telescoping_error = max(
            max_telescoping_error,
            np.max(abs(np.linalg.norm(unscaled, axis=(1, 2)) / reconstructed_norms - 1)))
        for j in range(COUNT):
            readouts[j, k] = initial_norms[j] * np.exp(logscale[j]) * np.linalg.norm(
                readout(r, s, states[j]))
        if k + 1 < len(times):
            r, s = evolve(u, r), evolve(u, s)
            states = evolve(u, states)
            norms = np.linalg.norm(states, axis=(1, 2))
            max_norm_drift = max(max_norm_drift, np.max(abs(norms - 1)))
            logscale += np.log(norms)
            states /= norms[:, None, None]

    # Independent direct diagonalization checks the full stepwise propagation.
    e, v = np.linalg.eigh(h)
    def direct(t, m):
        ut = (v * np.exp(-1j * e * t)) @ v.conj().T
        return evolve(ut, m)
    direct_error = 0.0
    for k in (0, 1, 37, 100, 200):
        for j in range(COUNT):
            value = np.linalg.norm(readout(direct(times[k], rho), direct(times[k], srho),
                                           direct(times[k], ds[j])))
            direct_error = max(direct_error, abs(value - readouts[j, k]) / initial_norms[j])

    # Differentiate both the unitary tangent equation and the nonlinear readout.
    d = ds[0] / initial_norms[0]
    hstep = 1e-4
    fd_d = (direct(hstep, d) - direct(-hstep, d)) / (2 * hstep)
    tangent_error = np.linalg.norm(fd_d - comm(h, d))
    q = np.einsum("aij,ji->a", projectors, rho).real
    p = np.einsum("aij,ji->a", projectors, d).real
    qdot = np.einsum("aij,ji->a", projectors, comm(h, rho)).real
    pdot = np.einsum("aij,ji->a", projectors, comm(h, d)).real
    sdot = comm(h, srho)
    analytic = (np.einsum("a,aij->ij", pdot/q-p*qdot/q**2, srho @ projectors @ srho)
                + np.einsum("a,aij->ij", p/q,
                            sdot @ projectors @ srho + srho @ projectors @ sdot))
    def read_at(t):
        return readout(direct(t, rho), direct(t, srho), direct(t, d))
    derivative_error = np.linalg.norm((read_at(hstep)-read_at(-hstep))/(2*hstep)-analytic)

    # Difference quotient against exact commutator tangent, for the same generators.
    fd_errors = {}
    for eps in (1e-4, 1e-5, 1e-6, 1e-7):
        errors = []
        for a in generators:
            finite = (evolve(expm(-1j * eps * a), rho)-rho)/eps
            tangent = comm(a, rho)
            errors.append(np.linalg.norm(finite-tangent)/np.linalg.norm(tangent))
        fd_errors[str(eps)] = max(errors)

    # A Hermitian nonzero tangent invisible to these projectors at t=0.
    invisible = np.zeros((16, 16), complex)
    invisible[0, 3] = invisible[3, 0] = 1 / np.sqrt(2)
    invisible_initial = np.linalg.norm(readout(rho, srho, invisible))
    invisible_later = np.linalg.norm(readout(direct(1, rho), direct(1, srho), direct(1, invisible)))
    assert clifford_err < 1e-12 and np.linalg.norm(h-h.conj().T) < 1e-12
    assert np.linalg.norm(srho @ srho-rho) < 1e-12
    assert min_eig > -1e-12 and min_q > 0 and max_trace_error < 1e-7
    assert max_herm_error < 1e-12 and max_norm_drift < 1e-12
    assert max_telescoping_error < 1e-12
    assert direct_error < 1e-10 and tangent_error < 1e-8 and derivative_error < 1e-8
    assert invisible_initial == 0 and invisible_later > 1e-10
    assert np.all(readouts > 0)
    rates = np.log(readouts[:, 1:] / readouts[:, :1]) / times[None, 1:]
    final = rates[:, -1]
    OUT.mkdir(exist_ok=False)
    with (OUT / "trajectories.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["generator", "time", "readout_hs", "finite_time_rate"])
        for j in range(COUNT):
            for k, t in enumerate(times):
                writer.writerow([j, t, readouts[j, k], "" if k == 0 else rates[j, k-1]])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for j in range(COUNT):
        axes[0].plot(times[1:], rates[j], lw=0.7, alpha=0.6)
    axes[0].plot(times[1:], np.median(rates, axis=0), color="black", lw=2)
    axes[0].set(xlabel="time", ylabel="finite-time readout rate")
    axes[1].hist(final, bins=8, edgecolor="black")
    axes[1].set(xlabel="rate at t=20", ylabel="count")
    fig.tight_layout()
    fig.savefig(OUT / "rates.png", dpi=160)
    plt.close(fig)
    summary = {
        "status": "final for specified finite instance; no asymptotic inference",
        "command": "python calculations/code/syk8_continuous_benettin.py",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "seed": SEED, "epsilon": EPS, "dt": DT, "end": END, "generators": COUNT,
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "rate_definition": "log(||delta rho_cg(t)||_HS / ||delta rho_cg(0)||_HS)/t",
        "t20_rates": final.tolist(),
        "t20_summary": {"min": final.min(), "median": np.median(final),
                        "mean": final.mean(), "max": final.max()},
        "readout_ratio_t20_range": [float(np.min(readouts[:, -1]/readouts[:, 0])),
                                    float(np.max(readouts[:, -1]/readouts[:, 0]))],
        "checks": {"clifford_max_frobenius": clifford_err,
                   "h_hermiticity_frobenius": np.linalg.norm(h-h.conj().T),
                   "rho_min_eigenvalue_over_grid": min_eig, "min_q_over_grid": min_q,
                   "max_trace_error": max_trace_error, "max_rho_hermiticity": max_herm_error,
                   "max_step_norm_drift": max_norm_drift,
                   "max_rescaled_vs_direct_norm_relative_error": max_telescoping_error,
                   "max_direct_readout_error_over_initial_tangent_norm": direct_error,
                   "tangent_derivative_error": tangent_error,
                   "readout_derivative_error": derivative_error,
                   "derivative_fd_step": hstep, "finite_difference_max_relative_errors": fd_errors,
                   "invisible_initial_readout": invisible_initial,
                   "invisible_readout_at_1": invisible_later,
                   "minimum_sampled_readout": readouts.min(),
                   "minimum_initial_readout": readouts[:, 0].min()},
        "thresholds": {"clifford_and_hermiticity": 1e-12, "trace": 1e-7,
                       "direct_readout": 1e-10, "derivatives": 1e-8},
        "interval_convergence": "exact exp(-iH dt); direct spectral propagation checked at 5 times, equivalent to unrescaled arbitrary subdivision",
        "zero_readout": "rates undefined if initial readout zero; intermediate zero gives log singularity; sampled grid positive does not rule out between-grid zeros",
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
