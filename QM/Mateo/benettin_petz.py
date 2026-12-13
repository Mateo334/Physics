"""
Goal: Calculate the finite-time Petz readout rate for fermions, SYK,
or the quantum kicked top.
"""

from itertools import combinations
from math import comb

import numpy as np
from scipy.linalg import expm

model = "SYK"  # Choose "fermion", "SYK", or "kicked_top"
# model = "kicked_top"
# model = "fermion"
L, particles = 8, 4
N = 6
n = N // 2
j, k, p = 3.5, 6.0, np.pi / 2  # Kicked-top spin, kick strength, rotation
d = comb(L, particles) if model == "fermion" else int(2 * j + 1) if model == "kicked_top" else 2**n
rng = np.random.default_rng(seed=123)
psi = rng.normal(size=d) + 1j * rng.normal(size=d)
psi /= np.linalg.norm(psi)
epsilon = 0.1
rho = (1 - epsilon) * np.outer(psi, psi.conj()) + epsilon * np.eye(d) / d

A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
A = (A + A.conj().T) / 2

perturbation_strength = 0.1
V = expm(-1j * perturbation_strength * A)
rho_perturbed = V @ rho @ V.conj().T
drho = rho_perturbed - rho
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


dt = 1.0 if model == "kicked_top" else 0.1
if model == "fermion":
    unitaries = {"t'=V'=0": expm(-1j * fermion_chain(0, 0) * dt),
                 "t'=V'=0.96": expm(-1j * fermion_chain(0.96, 0.96) * dt)}
elif model == "SYK":
    unitaries = {"SYK": expm(-1j * SYK() * dt)}
elif model == "kicked_top":
    unitaries = {f"kicked top k={k}": kicked_top(j, k, p)}
else:
    raise ValueError("model must be 'fermion', 'SYK', or 'kicked_top'")


num_outcomes = 4

B = rng.normal(size=(num_outcomes, d, d))
B = B + 1j * rng.normal(size=(num_outcomes, d, d))
W = B @ B.conj().transpose(0, 2, 1)

S = W.sum(axis=0)
eigenvalues, eigenvectors = np.linalg.eigh(S)
S_inv_sqrt = (eigenvectors / np.sqrt(eigenvalues)) @ eigenvectors.conj().T

povm = S_inv_sqrt @ W @ S_inv_sqrt

times = np.arange(1001) * dt
all_lyaps = {}
all_probabilities = {}

for name, U in unitaries.items():
    Udag = U.conj().T

    rho_t = rho.copy()
    drho_t = drho.copy()
    norms = []
    qs, ps = [], []

    for t in times:
        values, vectors = np.linalg.eigh(rho_t)
        sqrt_rho = (vectors * np.sqrt(values)) @ vectors.conj().T

        drho_cg = np.zeros_like(rho)
        q_step, p_step = [], []

        for P in povm:
            q = np.trace(P @ rho_t).real
            dp = np.trace(P @ drho_t).real
            q_step.append(q)
            p_step.append(q + dp)

            recovered = sqrt_rho @ P @ sqrt_rho
            drho_cg += (dp / q) * recovered

        qs.append(q_step)
        ps.append(p_step)
        norms.append(np.linalg.norm(drho_cg, 'fro'))

        rho_t = U @ rho_t @ Udag
        drho_t = U @ drho_t @ Udag

    norms = np.array(norms)

    finite_time_lyap = np.log(norms[1:] / norms[0]) / times[1:]
    all_lyaps[name] = finite_time_lyap
    all_probabilities[name] = (np.array(qs), np.array(ps))

import matplotlib.pyplot as plt

fig, (ax_rate, ax_prob) = plt.subplots(2, 1, sharex=True, constrained_layout=True)
for name, lyaps in all_lyaps.items():
    ax_rate.plot(times[1:], lyaps, label=name)
    qs, ps = all_probabilities[name]
    kl = np.sum(ps * np.log(ps / qs), axis=1)
    ax_prob.plot(times, kl, label=name)

ax_rate.axhline(0, color="black", linestyle="--")
ax_rate.set_ylabel("Finite-time Lyapunov exponent")
ax_rate.legend()
ax_prob.set_xlabel("Kick number" if model == "kicked_top" else "Time")
ax_prob.set_ylabel("KL divergence D(p || q)")
ax_prob.legend()
plt.show()
