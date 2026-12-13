"""Kicked top: Petz endpoint readout rate and entropy using the same Jz PVM.

The full state and commutator tangent evolve unitarily; recovery is not fed back.
Rates are directional finite-time norm ratios, not maximal Lyapunov exponents.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm


# Configuration
j, p = 3.5, np.pi / 2
k_values = (0.5, 2.5, 4, 5)
r = 1
steps, substeps = 10, 10
epsilon = 0.001
rng = np.random.default_rng(123)

if j <= 0 or not float(2 * j).is_integer():
    raise ValueError("j must be a positive integer or half-integer")
if any(not isinstance(value, int) or value < 1 for value in (r, steps, substeps)):
    raise ValueError("r, steps and substeps must be positive integers")
if not 0 < epsilon < 1:
    raise ValueError("Require 0 < epsilon < 1 for a full-rank reference")

d = int(2 * j + 1)
m = np.arange(-j, j + 1)
raising = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), -1)
jy = (raising - raising.T) / (2j)
rotation = expm(-1j * p * jy / substeps)
times = np.arange(steps * substeps + 1) / substeps


def trajectory(k, rho, tangent):
    twist = np.diag(np.exp(-1j * k * m**2 / (2 * j)))
    kick_step = twist @ rotation
    norms, entropy = [], []
    for index in range(len(times)):
        values, vectors = np.linalg.eigh(rho)
        if values.min() <= 0:
            raise FloatingPointError("Reference lost positive definiteness")
        sqrt_rho = (vectors * np.sqrt(values)) @ vectors.conj().T
        # E_m = |j,m><j,m|: the same diagonal probabilities enter both quantities.
        probabilities = np.diag(rho).real
        delta_p = np.diag(tangent).real
        if np.any(probabilities <= 0) or not np.all(np.isfinite(probabilities)):
            raise FloatingPointError("Invalid Jz probabilities")
        recovered = (sqrt_rho * (delta_p / probabilities)) @ sqrt_rho
        norms.append(np.linalg.norm(recovered, "fro"))
        entropy.append(-np.sum(probabilities * np.log(probabilities)))
        if index == len(times) - 1:
            break
        # Continuous y rotation; instantaneous z twist at each integer time.
        U = kick_step if (index + 1) % substeps == 0 else rotation
        rho = U @ rho @ U.conj().T
        tangent = U @ tangent @ U.conj().T
    norms = np.array(norms)
    if np.any(norms <= 0) or not np.all(np.isfinite(norms)):
        raise FloatingPointError("Petz rate undefined for zero or nonfinite readout")
    return np.log(norms[1:] / norms[0]) / times[1:], np.array(entropy)


rate_sums = {k: np.zeros(len(times) - 1) for k in k_values}
entropy_sums = {k: np.zeros(len(times)) for k in k_values}
for run in range(r):
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    rho = (1 - epsilon) * np.outer(psi, psi.conj()) + epsilon * np.eye(d) / d
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    A = (A + A.conj().T) / 2
    tangent = -1j * (A @ rho - rho @ A)
    # Match the preparation and tangent across all kick strengths.
    for k in k_values:
        rates, entropy = trajectory(k, rho.copy(), tangent.copy())
        rate_sums[k] += rates
        entropy_sums[k] += entropy

mean_rates = {k: values / r for k, values in rate_sums.items()}
mean_entropy = {k: values / r for k, values in entropy_sums.items()}
markers = {}
results = dict(times=times, mean_rates=mean_rates, mean_entropy=mean_entropy, t_90=markers)
fig, (ax_rate, ax_entropy) = plt.subplots(2, 1, sharex=True, constrained_layout=True)
fig.suptitle(f"Kicked top, Jz PVM for both quantities; mean over {r} runs")
for k in k_values:
    line, = ax_rate.plot(times[1:], mean_rates[k], label=f"k={k}")
    ax_entropy.plot(times, mean_entropy[k], color=line.get_color(), label=f"k={k}")
    threshold = 0.9 * np.log(d)
    hits = np.flatnonzero(mean_entropy[k] >= threshold)
    t_90 = None
    if len(hits):
        index = hits[0]
        t_90 = times[0] if index == 0 else (
            times[index - 1] + (times[index] - times[index - 1])
            * (threshold - mean_entropy[k][index - 1])
            / (mean_entropy[k][index] - mean_entropy[k][index - 1]))
    markers[k] = t_90
    if t_90 is None:
        print(f"k={k}: mean entropy does not reach 90% ln(d)")
    else:
        for ax in (ax_rate, ax_entropy):
            ax.axvline(t_90, color=line.get_color(), linestyle=":",
                       label=f"k={k}: t_90={t_90:.3g}")
        if times[1] <= t_90 <= times[-1]:
            rate = np.interp(t_90, times[1:], mean_rates[k])
            print(f"k={k}: (t_90, mean Petz rate)=({t_90:.6g}, {rate:.6g})")
        else:
            print(f"k={k}: t_90={t_90:.6g}; rate outside sampled interval")
ax_rate.axhline(0, color="black", linestyle="--")
ax_rate.set_ylabel("Mean finite-time Petz readout rate")
ax_entropy.set_ylabel("Mean observational entropy (nats)")
ax_entropy.set_ylim(0, np.log(d))
ax_entropy.set_xlabel("Time (kick periods)")
for ax in (ax_rate, ax_entropy):
    ax.legend(fontsize="small")
plt.show()
