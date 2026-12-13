"""
Average finite-time Petz readout rates and reference-state observational entropy.

Rates use a random four-outcome POVM. Entropy uses a separate rank-one PVM
containing the initial pure-state vector. Both measurements stay fixed per run.
Vertical markers locate the first 90%-of-ln(d) crossing of the mean entropy.
"""

from itertools import combinations
from math import comb

import numpy as np
from scipy.linalg import expm

# Configuration
models = ["kicked_top"]  # Available: "fermion", "SYK", "kicked_top"
models = ["fermion"]
# models = ["SYK"]
r = 1  # Independent state, perturbation, measurements and SYK disorder draws
L, particles = 8, 4
N = 10
n = N // 2
j, p = 3.5, np.pi / 2  # Kicked-top spin and rotation
k_values = (0.5, 2.5, 4, 5)
beta, hbar = 10.0, 1.0  # J=1; beta also sets the chain thermal OTOC state
eta = 0.5
steps = 70
top_substeps = 10  # Rotation samples between twists at integer times
if not isinstance(top_substeps, int) or top_substeps < 1:
    raise ValueError("top_substeps must be a positive integer")
theta, phi = 1.1, 0.7  # Classical kicked-top orbit; not the random quantum state
classical_steps = 1000
if not isinstance(r, int) or r < 1:
    raise ValueError("r must be a positive integer")
if steps < 5 or classical_steps < 1 or not 0 < eta < 1:
    raise ValueError("Require steps >= 5, classical_steps >= 1 and 0 < eta < 1")
if beta <= 0 or hbar <= 0 or j <= 1 or not float(2 * j).is_integer():
    raise ValueError("Require beta,hbar > 0 and integer/half-integer j > 1")
if N < 4 or N % 2 or not 0 < particles < L:
    raise ValueError("Require even N >= 4 and 0 < particles < L")
rng = np.random.default_rng(seed=123)
epsilon = 0.001  # Nearly pure, with a nonzero admixture for full-rank Petz recovery


# Quantum dynamics
def SYK():
    # Majorana operators
    I = np.eye(2, dtype=complex)
    X = np.array([[0, 1], [1, 0]], dtype=complex)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=complex)

    majoranas = []
    for k in range(n):
        for pauli in (X, Y):
            operator = np.array([[1]], dtype=complex)
            for site in range(n):
                factor = Z if site < k else pauli if site == k else I
                operator = np.kron(operator, factor)
            majoranas.append(operator / np.sqrt(2))

    H = np.zeros((d, d), dtype=complex)
    J = 1.0  # Overall coupling strength
    couplings = np.zeros((N, N, N, N))

    # Standard deviation corresponding to variance 3! J² / N³
    std = np.sqrt(6 * J**2 / N**3)
    for i, j, k, l in combinations(range(N), 4):
        couplings[i, j, k, l] = rng.normal(scale=std)
        H += (
            couplings[i, j, k, l]
            * majoranas[i]
            @ majoranas[j]
            @ majoranas[k]
            @ majoranas[l]
        )
    return H


def fermion_chain(t_prime, v_prime):
    basis = [sum(1 << i for i in sites) for sites in combinations(range(L), particles)]
    index = {state: i for i, state in enumerate(basis)}
    H = np.zeros((d, d), dtype=complex)
    for col, state in enumerate(basis):
        for distance, hopping, interaction in ((1, 1.0, 1.0), (2, t_prime, v_prime)):
            for i in range(L - distance):
                j = i + distance
                occupied_i, occupied_j = (state >> i) & 1, (state >> j) & 1
                H[col, col] += interaction * occupied_i * occupied_j
                if occupied_i != occupied_j:
                    between = (state >> (i + 1)) & ((1 << (distance - 1)) - 1)
                    row = index[state ^ (1 << i) ^ (1 << j)]
                    H[row, col] -= hopping * (-1)**between.bit_count()
    return H


def kicked_top(j, k, p):
    """Floquet step: rotate about y, then twist about z."""
    m = np.arange(-j, j + 1)
    raising = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), -1)
    jy = (raising - raising.T) / (2j)
    twist = np.diag(np.exp(-1j * k * m**2 / (2 * j)))
    return twist @ expm(-1j * p * jy)


# Legacy Ehrenfest helpers: retained, but not used by the current plots.
def chain_scrambling_time(H, times):
    """Endpoint density OTOC in the fixed-particle thermal ensemble."""
    basis = [sum(1 << i for i in sites) for sites in combinations(range(L), particles)]
    energies, vectors = np.linalg.eigh(H)
    weights = np.exp(-beta * (energies - energies.min()))
    weights /= weights.sum()
    left = vectors.conj().T @ np.diag([state & 1 for state in basis]) @ vectors
    right = vectors.conj().T @ np.diag([(state >> (L - 1)) & 1 for state in basis]) @ vectors
    gaps = energies[:, None] - energies[None, :]
    otoc = []
    for t in times:
        evolved = np.exp(1j * gaps * t / hbar) * left
        commutator = evolved @ right - right @ evolved
        otoc.append(np.sum(weights * np.sum(abs(commutator)**2, axis=0)).real)
    otoc = np.array(otoc)
    # shortcut: finite-window tail mean, extend the window to assess saturation.
    saturation = otoc[int(0.8 * len(times)):].mean()
    if saturation <= 1e-14:
        return None, otoc, saturation
    hits = np.flatnonzero((times > 0) & (otoc >= eta * saturation))
    return (float(times[hits[0]]) if len(hits) else None), otoc, saturation


def top_classical_rate(k):
    """Single-orbit tangent rate for Ry(p) followed by Rz(k*z)."""
    point = np.array([np.sin(theta) * np.cos(phi),
                      np.sin(theta) * np.sin(phi), np.cos(theta)])
    tangent = np.array([np.cos(theta) * np.cos(phi),
                        np.cos(theta) * np.sin(phi), -np.sin(theta)])
    rotation = np.array([[np.cos(p), 0, np.sin(p)], [0, 1, 0],
                         [-np.sin(p), 0, np.cos(p)]])
    total = 0.0
    for _ in range(classical_steps):
        x, y, z = rotation @ point
        dx, dy, dz = rotation @ tangent
        c, s = np.cos(k * z), np.sin(k * z)
        point = np.array([c * x - s * y, s * x + c * y, z])
        tangent = np.array([c * dx - s * dy - k * point[1] * dz,
                            s * dx + c * dy + k * point[0] * dz, dz])
        point /= np.linalg.norm(point)
        tangent -= point * (point @ tangent)
        gain = np.linalg.norm(tangent)
        if not np.isfinite(gain) or gain <= 0:
            raise FloatingPointError("Invalid classical tangent norm")
        total += np.log(gain)
        tangent /= gain
    return total / classical_steps


# Measurements along one unmeasured, unitary trajectory
def readout_curves(U, rho, drho, readout_povm, entropy_pvm, times):
    """Return one run's rate and entropy; recovery is readout only, not feedback.

    U is either one (d,d) step or a periodic stack of substeps.
    readout_povm has shape (4,d,d); entropy_pvm has shape (d,d,d).
    """
    norms, entropy = [], []
    volumes = np.trace(entropy_pvm, axis1=1, axis2=2).real
    if np.any(volumes <= 0):
        raise ValueError("Observational entropy requires positive POVM volumes")
    for index, _ in enumerate(times):
        values, vectors = np.linalg.eigh(rho)
        if values.min() <= 0:
            raise FloatingPointError("Reference state lost positive definiteness")
        sqrt_rho = (vectors * np.sqrt(values)) @ vectors.conj().T
        # Petz reconstruction of the perturbation, using rho as reference.
        q = np.trace(readout_povm @ rho, axis1=1, axis2=2).real
        dp = np.trace(readout_povm @ drho, axis1=1, axis2=2).real
        if np.any(q <= 0):
            raise FloatingPointError("Nonpositive measurement probability")
        recovered = sqrt_rho @ readout_povm @ sqrt_rho
        drho_cg = np.einsum("i,ijk->jk", dp / q, recovered)
        norms.append(np.linalg.norm(drho_cg, "fro"))
        # Entropy of the reference state, measured with the separate fixed PVM.
        entropy_q = np.trace(entropy_pvm @ rho, axis1=1, axis2=2).real
        if np.any(entropy_q <= 0):
            raise FloatingPointError("Nonpositive entropy probability")
        entropy.append(-np.sum(entropy_q * np.log(entropy_q / volumes)))
        # Evolve the full state and perturbation, not their reconstructions.
        step_U = U[index % len(U)] if U.ndim == 3 else U
        rho = step_U @ rho @ step_U.conj().T
        drho = step_U @ drho @ step_U.conj().T
    norms = np.array(norms)
    if np.any(norms <= 0) or not np.all(np.isfinite(norms)):
        raise FloatingPointError("Readout rate undefined for zero or nonfinite norm")
    return np.log(norms[1:] / norms[0]) / times[1:], np.array(entropy)


import matplotlib.pyplot as plt

# Ensemble averages and plots
results = {}
for model in models:
    if model == "fermion":
        d = comb(L, particles)
    elif model == "kicked_top":
        d = int(2 * j + 1)
    else:
        d = 2**n
    dt = 1.0 / top_substeps if model == "kicked_top" else 0.1
    sample_steps = steps * top_substeps if model == "kicked_top" else steps
    times = np.arange(sample_steps + 1) * dt
    markers = {}
    if model == "fermion":
        hamiltonians = {"t'=V'=0": fermion_chain(0, 0),
                        "t'=V'=0.96": fermion_chain(0.96, 0.96)}
        unitaries = {}
        for name, H in hamiltonians.items():
            unitaries[name] = expm(-1j * H * dt / hbar)
    elif model == "SYK":
        pass  # The disorder realization is drawn inside each run.
    elif model == "kicked_top":
        unitaries = {}
        for k in k_values:
            name = f"kicked top k={k}"
            # One period is Ry(p), then the instantaneous z twist.
            rotation = kicked_top(j, 0, p / top_substeps)
            period = np.repeat(rotation[None, :, :], top_substeps, axis=0)
            period[-1] = kicked_top(j, k, p / top_substeps)
            unitaries[name] = period
    else:
        raise ValueError("models must contain only 'fermion', 'SYK', 'kicked_top'")

    rate_sums, entropy_sums = {}, {}
    for run in range(r):
        # Nearly pure reference and its infinitesimal unitary-orbit tangent.
        psi = rng.normal(size=d) + 1j * rng.normal(size=d)
        psi /= np.linalg.norm(psi)
        rho = (1 - epsilon) * np.outer(psi, psi.conj()) + epsilon * np.eye(d) / d
        A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        A = (A + A.conj().T) / 2
        drho = -1j * (A @ rho - rho @ A)
        # Entropy PVM: QR completes psi to an orthonormal basis.
        B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        B[:, 0] = psi
        basis, _ = np.linalg.qr(B)
        entropy_pvm = np.einsum("ai,bi->iab", basis, basis.conj())
        # Rate POVM: normalize four independent positive random matrices to sum to I.
        B = rng.normal(size=(4, d, d)) + 1j * rng.normal(size=(4, d, d))
        W = B @ B.conj().transpose(0, 2, 1)
        values, vectors = np.linalg.eigh(W.sum(axis=0))
        if values.min() <= 0:
            raise FloatingPointError("POVM normalization matrix is not positive definite")
        inv_sqrt = (vectors / np.sqrt(values)) @ vectors.conj().T
        readout_povm = inv_sqrt @ W @ inv_sqrt
        if model == "SYK":
            unitaries = {"SYK": expm(-1j * SYK() * dt / hbar)}
        # Match preparation/readout across chain Hamiltonians or kicked-top k values.
        for name, U in unitaries.items():
            rates, entropy = readout_curves(
                U, rho.copy(), drho.copy(), readout_povm, entropy_pvm, times
            )
            rate_sums[name] = rate_sums.get(name, 0) + rates
            entropy_sums[name] = entropy_sums.get(name, 0) + entropy

    mean_rates = {name: values / r for name, values in rate_sums.items()}
    mean_entropy = {name: values / r for name, values in entropy_sums.items()}
    results[model] = {"times": times, "mean_rates": mean_rates,
                      "mean_entropy": mean_entropy, "t_90": markers}
    fig, (ax_rate, ax_prob) = plt.subplots(2, 1, sharex=True, constrained_layout=True)
    fig.suptitle(f"{model}: mean over {r} runs")
    for name, rates in mean_rates.items():
        line, = ax_rate.plot(times[1:], rates, label=name)
        ax_prob.plot(times, mean_entropy[name], color=line.get_color(), label=name)
        # First crossing of the averaged curve, not the average of run-wise crossings.
        threshold = 0.9 * np.log(d)
        hits = np.flatnonzero(mean_entropy[name] >= threshold)
        t_90 = None
        if len(hits):
            index = hits[0]
            if index == 0:
                t_90 = times[0]
            else:
                t_90 = (
                    times[index - 1] + (times[index] - times[index - 1])
                    * (threshold - mean_entropy[name][index - 1])
                    / (mean_entropy[name][index] - mean_entropy[name][index - 1])
                )
        markers[name] = t_90
        if t_90 is None:
            print(f"{model} / {name}: mean entropy never reaches 90% ln(d) in this window")
        elif not times[1] <= t_90 <= times[-1]:
            print(f"{model} / {name}: t_90={t_90:.6g}; mean rate unavailable "
                  "(outside sampled rate interval)")
        else:
            rate_at_t_90 = np.interp(t_90, times[1:], rates)
            print(f"{model} / {name}: intersection "
                  f"(t_90, mean rate) = ({t_90:.6g}, {rate_at_t_90:.6g})")
        if t_90 is not None:
            for ax in (ax_rate, ax_prob):
                ax.axvline(t_90, color=line.get_color(), linestyle=":",
                           label=f"{name}: t_90={t_90:.3g}")
    ax_rate.axhline(0, color="black", linestyle="--")
    ax_rate.set_ylabel("Mean finite-time readout rate")
    ax_prob.set_xlabel("Time (kick periods)" if model == "kicked_top" else "Time")
    ax_prob.set_ylabel("Mean observational entropy (nats)")
    ax_prob.set_ylim(0, np.log(d))
    for ax in (ax_rate, ax_prob):
        ax.legend(fontsize="small")
plt.show()
