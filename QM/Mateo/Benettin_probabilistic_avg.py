"""Readout-based Benettin QR, without feeding pinched perturbations back.

Full tangents start at -i[A_i,rho]. Their diagonal probability responses define
the QR metric; the same QR transformation is applied to the full tangents.
These are finite-time, basis-dependent QR rates, not optimized singular values.
Entropy uses a separate fixed basis containing the initial pure-state vector.
"""

from itertools import combinations
from math import comb

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm, solve_triangular


# Configuration
models = ["kicked_top"]  # "fermion", "SYK", "kicked_top"
# models = ["fermion"]
# models = ["SYK"]
r = 1
directions = 1  # At most d-1 independent traceless diagonal readouts
L, particles, N = 10, 4, 12
j, p = 3.5, np.pi / 2
k_values = (0.5, 2.5, 4, 5)
steps, top_substeps = 10, 10
epsilon, hbar = 0.001, 1.0
rank_tolerance = 1e-10
rng = np.random.default_rng(23)

if any(not isinstance(x, int) or x < 1 for x in (r, directions, steps, top_substeps)):
    raise ValueError("Runs, directions, steps and substeps must be positive integers")
if not 0 < epsilon < 1 or hbar <= 0:
    raise ValueError("Require 0 < epsilon < 1 and hbar > 0")
if N < 4 or N % 2 or not 0 < particles < L:
    raise ValueError("Require even N >= 4 and 0 < particles < L")
if j <= 0 or not float(2 * j).is_integer():
    raise ValueError("Spin must be a positive integer or half-integer")


def syk_hamiltonian():
    """Majoranas normalized to {gamma_i,gamma_j}=delta_ij; J=1."""
    identity = np.eye(2, dtype=complex)
    x = np.array([[0, 1], [1, 0]], dtype=complex)
    y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    z = np.diag([1, -1])
    majoranas = []
    for site in range(N // 2):
        for pauli in (x, y):
            operator = np.ones((1, 1), dtype=complex)
            for position in range(N // 2):
                factor = z if position < site else pauli if position == site else identity
                operator = np.kron(operator, factor)
            majoranas.append(operator / np.sqrt(2))
    H = np.zeros((2**(N // 2), 2**(N // 2)), dtype=complex)
    for a, b, c, e in combinations(range(N), 4):
        H += (rng.normal(scale=np.sqrt(6 / N**3))
              * majoranas[a] @ majoranas[b] @ majoranas[c] @ majoranas[e])
    return H


def fermion_hamiltonian(t_prime, v_prime):
    basis = [sum(1 << i for i in sites) for sites in combinations(range(L), particles)]
    index = {state: i for i, state in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), dtype=complex)
    for col, state in enumerate(basis):
        for distance, hopping, interaction in ((1, 1.0, 1.0), (2, t_prime, v_prime)):
            for i in range(L - distance):
                other = i + distance
                ni, nj = (state >> i) & 1, (state >> other) & 1
                H[col, col] += interaction * ni * nj
                if ni != nj:
                    between = (state >> (i + 1)) & ((1 << (distance - 1)) - 1)
                    row = index[state ^ (1 << i) ^ (1 << other)]
                    H[row, col] -= hopping * (-1)**between.bit_count()
    return H


def top_period(k):
    m = np.arange(-j, j + 1)
    raising = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), -1)
    jy = (raising - raising.T) / (2j)
    rotation = expm(-1j * p * jy / top_substeps)
    period = np.repeat(rotation[None, :, :], top_substeps, axis=0)
    twist = np.diag(np.exp(-1j * k * m**2 / (2 * j)))
    period[-1] = twist @ rotation
    return period


def readout_qr(tangents):
    """Normalize diagonal readouts and carry the same mixing to full matrices."""
    # Columns are readout vectors; Euclidean norm equals pinched HS norm.
    readouts = np.diagonal(tangents, axis1=1, axis2=2).real.T
    singular_values = np.linalg.svd(readouts, compute_uv=False)
    if (not np.all(np.isfinite(singular_values)) or singular_values[0] == 0
            or singular_values[-1] <= rank_tolerance * singular_values[0]):
        raise FloatingPointError("Pinched tangent frame is rank-deficient; QR rates undefined")
    Q, R = np.linalg.qr(readouts, mode="reduced")
    columns = tangents.reshape(len(tangents), -1).T
    normalized = solve_triangular(R.T, columns.T, lower=True).T
    normalized = normalized.T.reshape(tangents.shape)
    # Runtime consistency guard, especially near blind directions.
    actual = np.diagonal(normalized, axis1=1, axis2=2).real.T
    if not np.allclose(actual, Q, rtol=1e-7, atol=1e-8):
        raise FloatingPointError("Readout QR lost numerical accuracy")
    return normalized, np.log(np.abs(np.diag(R)))


def trajectory(U, rho, tangents, entropy_basis, times):
    tangents, _ = readout_qr(tangents)  # Initial readout normalization is not growth.
    logs = np.zeros(directions)
    rates, entropies = [], []
    for index, time in enumerate(times):
        probabilities = np.diag(entropy_basis.conj().T @ rho @ entropy_basis).real
        if np.any(probabilities <= 0) or not np.all(np.isfinite(probabilities)):
            raise FloatingPointError("Invalid entropy probabilities")
        entropies.append(-np.sum(probabilities * np.log(probabilities)))
        if index:
            tangents, increment = readout_qr(tangents)
            logs += increment
            rates.append(logs / time)
        if index == len(times) - 1:
            break
        step_U = U[index % len(U)] if U.ndim == 3 else U
        rho = step_U @ rho @ step_U.conj().T
        tangents = step_U @ tangents @ step_U.conj().T
    return np.array(rates), np.array(entropies)


results = {}
for model in models:
    if model == "fermion":
        d = comb(L, particles)
        unitaries = {
            f"t'=V'={coupling}": expm(-1j * fermion_hamiltonian(coupling, coupling) * 0.1 / hbar)
            for coupling in (0, 0.96)
        }
    elif model == "SYK":
        d = 2**(N // 2)
    elif model == "kicked_top":
        d = int(2 * j + 1)
        unitaries = {f"k={k}": top_period(k) for k in k_values}
    else:
        raise ValueError(f"Unknown model: {model}")
    if directions > d - 1:
        raise ValueError("directions must not exceed d-1 for rank-one pinching")
    dt = 1 / top_substeps if model == "kicked_top" else 0.1
    samples = steps * top_substeps if model == "kicked_top" else steps
    times = np.arange(samples + 1) * dt
    rate_sums, entropy_sums = {}, {}

    for run in range(r):
        psi = rng.normal(size=d) + 1j * rng.normal(size=d)
        psi /= np.linalg.norm(psi)
        rho = (1 - epsilon) * np.outer(psi, psi.conj()) + epsilon * np.eye(d) / d
        generators = rng.normal(size=(directions, d, d)) + 1j * rng.normal(size=(directions, d, d))
        generators = (generators + generators.conj().transpose(0, 2, 1)) / 2
        tangents = -1j * (generators @ rho - rho @ generators)
        # Entropy basis only: first projector is |psi><psi|.
        B = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        B[:, 0] = psi
        entropy_basis, _ = np.linalg.qr(B)
        if model == "SYK":
            unitaries = {"SYK": expm(-1j * syk_hamiltonian() * dt / hbar)}
        for name, U in unitaries.items():
            try:
                rates, entropy = trajectory(U, rho.copy(), tangents.copy(), entropy_basis, times)
            except FloatingPointError as error:
                raise FloatingPointError(f"{model}, {name}, run {run + 1}: {error}") from error
            rate_sums[name] = rate_sums.get(name, 0) + rates
            entropy_sums[name] = entropy_sums.get(name, 0) + entropy

    mean_rates = {name: curve / r for name, curve in rate_sums.items()}
    mean_entropy = {name: curve / r for name, curve in entropy_sums.items()}
    markers = {}
    results[model] = dict(times=times, mean_rates=mean_rates,
                          mean_entropy=mean_entropy, t_90=markers)
    fig, (ax_rate, ax_entropy) = plt.subplots(2, 1, sharex=True, constrained_layout=True)
    fig.suptitle(f"{model}: probabilistic QR, mean over {r} runs")
    for name, rates in mean_rates.items():
        line, = ax_entropy.plot(times, mean_entropy[name], label=name)
        color = line.get_color()
        for direction in range(directions):
            ax_rate.plot(times[1:], rates[:, direction], color=color,
                         linestyle=("-", "--", ":", "-.")[direction % 4],
                         label=f"{name}, QR {direction + 1}")
        threshold = 0.9 * np.log(d)
        hits = np.flatnonzero(mean_entropy[name] >= threshold)
        t_90 = None
        if len(hits):
            index = hits[0]
            t_90 = times[0] if index == 0 else (
                times[index - 1] + dt * (threshold - mean_entropy[name][index - 1])
                / (mean_entropy[name][index] - mean_entropy[name][index - 1]))
        markers[name] = t_90
        if t_90 is None:
            print(f"{model} / {name}: mean entropy does not reach 90% ln(d)")
        else:
            for ax in (ax_rate, ax_entropy):
                ax.axvline(t_90, color=color, linestyle=":", label=f"{name}: t_90={t_90:.3g}")
            if times[1] <= t_90 <= times[-1]:
                values = [np.interp(t_90, times[1:], rates[:, i]) for i in range(directions)]
                print(f"{model} / {name}: t_90={t_90:.6g}, mean QR rates={values}")
            else:
                print(f"{model} / {name}: t_90={t_90:.6g}; rates outside sampled interval")
    ax_rate.axhline(0, color="black", linestyle="--")
    ax_rate.set_ylabel("Mean finite-time probabilistic QR rate")
    ax_entropy.set_ylabel("Mean observational entropy (nats)")
    ax_entropy.set_ylim(0, np.log(d))
    ax_entropy.set_xlabel("Time (kick periods)" if model == "kicked_top" else "Time")
    for ax in (ax_rate, ax_entropy):
        ax.legend(fontsize="small")
plt.show()
