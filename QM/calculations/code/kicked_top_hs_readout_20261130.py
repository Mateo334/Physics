"""Matched finite-time kicked-top coarse-grained HS readout experiment."""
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
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "kicked_top_hs_readout_20261130"
SEED, EPS, J, COUNT, STEPS = 20261130, 1e-6, 10, 20, 100
TOL = 1e-9


def evolve(u, x):
    return u @ x @ u.conj().T


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    d = 2 * J + 1
    m = np.arange(-J, J + 1)
    plus = np.diag(np.sqrt(J * (J + 1) - m[:-1] * (m[:-1] + 1)), -1)
    jy = (plus - plus.conj().T) / (2j)
    eye = np.eye(d, dtype=complex)
    north = eye[:, -1]
    ket = np.exp(-1j * np.pi / 4 * m) * (expm(-1j * np.pi / 2 * jy) @ north)
    pure = np.outer(ket, ket.conj())
    rho = .9 * pure + .1 * eye / d
    root = np.sqrt(.1 / d) * eye + (np.sqrt(.9 + .1 / d) - np.sqrt(.1 / d)) * pure
    ps = np.array([np.diag((np.arange(d) // 3 == a).astype(float)) for a in range(7)])
    rng = np.random.default_rng(SEED)
    generators = []
    for _ in range(COUNT):
        g = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
        g = (g + g.conj().T) / 2
        generators.append(g / np.linalg.norm(g))
    generators = np.array(generators)
    perturbed = np.array([evolve(expm(-1j * EPS * a), rho) for a in generators])
    delta = perturbed - rho
    xnorm = np.linalg.norm(delta, axis=(1, 2))

    def readout(r, s, x):
        q = np.einsum("aij,ji->a", ps, r).real
        if np.any(q <= 0):
            raise ValueError("Nonpositive readout probability")
        p = np.einsum("aij,bji->ba", ps, x).real
        return np.linalg.norm(np.einsum("ba,aij->bij", p / q, s @ ps @ s), axis=(1, 2))

    assert np.linalg.norm(ket) - 1 < TOL
    assert np.linalg.norm(sum(ps) - eye) < TOL
    assert max(np.linalg.norm(p @ p - p) for p in ps) < TOL
    assert max(np.linalg.norm(ps[a] @ ps[b]) for a in range(7) for b in range(a)) < TOL
    assert np.max(abs(np.linalg.norm(generators, axis=(1, 2)) - 1)) < TOL
    assert np.linalg.norm(generators - generators.conj().transpose(0, 2, 1)) < TOL
    assert np.min(np.linalg.eigvalsh(perturbed)) > 0
    assert np.max(abs(np.trace(perturbed, axis1=1, axis2=2) - 1)) < TOL
    f0 = readout(rho, root, delta)
    if np.any(f0 <= 0):
        raise ValueError("Initial readout is blind")
    rows, rates_by_k, checks = [], {}, {}
    rot = expm(-1j * np.pi * jy / 2)
    for k in (0, 3, 6):
        u = np.exp(-1j * k * m * m / (2 * J))[:, None] * rot
        assert np.linalg.norm(u.conj().T @ u - eye) < TOL
        state, r, s = delta / f0[:, None, None], rho.copy(), root.copy()
        logs = np.zeros(COUNT)
        rates = np.zeros((COUNT, STEPS + 1))
        gain = np.ones(COUNT)
        diag = dict(max_log_telescope_error=0., max_physical_norm_relative_drift=0.,
                    max_post_rescale_error=0., max_state_trace_error=0.,
                    max_state_hermiticity_error=0., max_root_square_error=0.,
                    min_state_eigenvalue=1., min_probability=1., min_visibility=1.,
                    max_four_kick_revival_log_error=0.)
        for n in range(STEPS + 1):
            if n:
                r, s, state = evolve(u, r), evolve(u, s), evolve(u, state)
                gain = readout(r, s, state)
                if np.any(~np.isfinite(gain)) or np.any(gain <= 0):
                    raise ValueError(f"Invalid readout at k={k}, kick={n}")
                logs += np.log(gain)
                state /= gain[:, None, None]
                rates[:, n] = logs / n
            un = np.linalg.matrix_power(u, n)
            direct = evolve(un, delta)
            direct_f = readout(evolve(un, rho), evolve(un, root), direct)
            if np.any(direct_f <= 0):
                raise ValueError("Direct readout is blind")
            vis = direct_f / xnorm
            diag["max_log_telescope_error"] = max(diag["max_log_telescope_error"], float(np.max(abs(logs - np.log(direct_f / f0)))))
            diag["max_physical_norm_relative_drift"] = max(diag["max_physical_norm_relative_drift"], float(np.max(abs(np.linalg.norm(direct, axis=(1, 2)) / xnorm - 1))))
            diag["max_post_rescale_error"] = max(diag["max_post_rescale_error"], float(np.max(abs(readout(r, s, state) - 1))))
            diag["max_state_trace_error"] = max(diag["max_state_trace_error"], float(abs(np.trace(r) - 1)))
            diag["max_state_hermiticity_error"] = max(diag["max_state_hermiticity_error"], float(np.linalg.norm(r - r.conj().T)))
            diag["max_root_square_error"] = max(diag["max_root_square_error"], float(np.linalg.norm(s @ s - r)))
            diag["min_state_eigenvalue"] = min(diag["min_state_eigenvalue"], float(np.linalg.eigvalsh(r).min()))
            diag["min_probability"] = min(diag["min_probability"], float(np.einsum("aij,ji->a", ps, r).real.min()))
            diag["min_visibility"] = min(diag["min_visibility"], float(vis.min()))
            if k == 0 and n % 4 == 0:
                diag["max_four_kick_revival_log_error"] = max(diag["max_four_kick_revival_log_error"], float(np.max(abs(logs))))
            for a in range(COUNT):
                rows.append([k, a, n, gain[a], logs[a], direct_f[a], vis[a], "" if n == 0 else rates[a, n]])
        assert max(v for key, v in diag.items() if key.startswith("max_")) < TOL
        assert diag["min_state_eigenvalue"] > 0 and diag["min_probability"] > 0 and diag["min_visibility"] > 0
        checks[str(k)] = diag
        rates_by_k[k] = rates

    OUT.mkdir(exist_ok=False)
    with (OUT / "trajectories.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["k", "generator", "kick", "interval_gain", "cumulative_log_gain", "direct_readout_hs", "visibility", "finite_time_rate"])
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, k in zip(axes, (0, 3, 6)):
        for rate in rates_by_k[k]:
            ax.plot(np.arange(1, STEPS + 1), rate[1:], alpha=.45, lw=.65)
        ax.plot(np.arange(1, STEPS + 1), np.median(rates_by_k[k][:, 1:], axis=0), color="black", lw=2)
        ax.axhline(0, color="gray", lw=.6)
        ax.set(xlabel="kick", title=f"k={k}")
    axes[0].set_ylabel("finite-time readout rate per kick")
    fig.tight_layout()
    fig.savefig(OUT / "trajectories.png", dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.boxplot([rates_by_k[k][:, -1] for k in (0, 3, 6)], tick_labels=["0", "3", "6"])
    for i, k in enumerate((0, 3, 6), 1):
        ax.scatter(np.full(COUNT, i), rates_by_k[k][:, -1], s=12, alpha=.6)
    ax.axhline(0, color="gray", lw=.6)
    ax.set(xlabel="k", ylabel="finite-time rate at kick 100")
    fig.tight_layout()
    fig.savefig(OUT / "endpoint_distribution.png", dpi=160)
    plt.close(fig)
    summary = {
        "status": "final finite-time numerical experiment; not an asymptotic exponent",
        "command": "python calculations/code/kicked_top_hs_readout_20261130.py",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "parameters": {"seed": SEED, "epsilon": EPS, "j": J, "dimension": d, "k": [0, 3, 6], "kicks": STEPS, "generators": COUNT, "theta": "pi/2", "phi": "pi/4", "pvm": "seven contiguous three-level Jz projectors, ascending m"},
        "method": "X0=exp(-i epsilon A) rho exp(i epsilon A)-rho. Y=sum Tr(P X)/Tr(P rho) sqrt(rho) P sqrt(rho). Normalize X by initial ||Y||HS, then after each unitary kick rescale X by the real positive ||Y||HS and accumulate its log. Reference rho and its square root evolve unperturbed. No kick derivative.",
        "initial_visibility": (f0 / xnorm).tolist(),
        "kick_100": {str(k): {"rates": rates_by_k[k][:, -1].tolist(), "min_median_mean_max": [float(np.min(rates_by_k[k][:, -1])), float(np.median(rates_by_k[k][:, -1])), float(np.mean(rates_by_k[k][:, -1])), float(np.max(rates_by_k[k][:, -1]))], "positive_count": int(np.sum(rates_by_k[k][:, -1] > 1e-12))} for k in (0, 3, 6)},
        "checks": checks,
        "tolerances": {"maximum_check": TOL, "positivity": "strict positive", "positive_count_zero_cutoff": 1e-12},
        "limitations": "One state and seven-outcome measurement; 20 matched directions; no sampling uncertainty or asymptotic claim. Only stroboscopic visibility sampled; small readout visibility makes rates sensitive. k=0 kick 100 is a four-kick revival.",
    }
    with (OUT / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps({"kick_100": {k: v["min_median_mean_max"] for k, v in summary["kick_100"].items()}, "checks": checks}, indent=2))


if __name__ == "__main__":
    main()
