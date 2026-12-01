"""SYK8 readout-normalized Benettin experiment; preserves original artifacts."""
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
import syk8_continuous_benettin as old

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "syk8_readout_rescaled_20261130"
SOURCE = ROOT / "results" / "syk8_continuous_benettin_20261130"


def main():
    meta = json.loads((SOURCE / "summary.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(Path(old.__file__).read_bytes()).hexdigest() == meta["script_sha256"]
    rng = np.random.default_rng(old.SEED)
    i2 = np.eye(2, dtype=complex)
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]], complex)
    z = np.diag([1, -1]).astype(complex)
    chi = []
    for site in range(4):
        for pauli in (x, y):
            ops = [z if k < site else pauli if k == site else i2 for k in range(4)]
            a = ops[0]
            for op in ops[1:]:
                a = np.kron(a, op)
            chi.append(a / np.sqrt(2))
    h = np.zeros((16, 16), complex)
    for ids in itertools.combinations(range(8), 4):
        h += rng.normal(scale=np.sqrt(6 / 8**3)) * np.linalg.multi_dot([chi[j] for j in ids])
    eye = np.eye(16, dtype=complex)
    ket = np.ones(16, complex) / 4
    pure = np.outer(ket, ket.conj())
    rho = 0.9 * pure + 0.1 * eye / 16
    root = np.sqrt(0.1 / 16) * eye + (np.sqrt(0.9 + 0.1 / 16) - np.sqrt(0.1 / 16)) * pure
    ps = np.array([np.diag([int(k // 4 == j) for k in range(16)]) for j in range(4)])
    delta = []
    for _ in range(old.COUNT):
        g = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
        g = (g + g.conj().T) / 2
        g /= np.linalg.norm(g)
        ug = expm(-1j * old.EPS * g)
        delta.append(ug @ rho @ ug.conj().T - rho)
    delta = np.array(delta)
    xnorm = np.linalg.norm(delta, axis=(1, 2))
    times = np.arange(round(old.END / old.DT) + 1) * old.DT
    n = len(times)

    def transport(u, a):
        return u @ a @ u.conj().T

    def readout_norm(r, s, a):
        q = np.einsum("aij,ji->a", ps, r).real
        if np.any(q <= 0):
            raise ValueError("nonpositive POVM probability")
        p = np.einsum("aij,bji->ba", ps, a).real
        cg = np.einsum("ba,aij->bij", p / q, s @ ps @ s)
        return np.linalg.norm(cg, axis=(1, 2))

    f0 = readout_norm(rho, root, delta)
    if np.any(f0 <= 0):
        raise ValueError("zero initial readout: readout normalization is undefined")
    state = delta / f0[:, None, None]
    logs = np.zeros((old.COUNT, n))
    gains = np.ones((old.COUNT, n))
    norms = np.empty((old.COUNT, n))
    readout_reconstruction = np.empty((old.COUNT, n))
    physical_norm_drift = max_normalized_error = direct_err = direct_log_err = 0.0
    r, s = rho.copy(), root.copy()
    u = expm(-1j * h * old.DT)
    e, v = np.linalg.eigh(h)
    min_q = 1.0
    for k, t in enumerate(times):
        if k:
            r, s, state = transport(u, r), transport(u, s), transport(u, state)
            gains[:, k] = readout_norm(r, s, state)
            if np.any(~np.isfinite(gains[:, k])) or np.any(gains[:, k] <= 0):
                raise ValueError(f"nonfinite or zero readout at t={t}; cannot rescale")
            logs[:, k] = logs[:, k-1] + np.log(gains[:, k])
            state /= gains[:, k, None, None]
        q = np.einsum("aij,ji->a", ps, r).real
        min_q = min(min_q, float(q.min()))
        post = readout_norm(r, s, state)
        max_normalized_error = max(max_normalized_error, float(np.max(abs(post - 1))))
        norms[:, k] = np.linalg.norm(state, axis=(1, 2))
        readout_reconstruction[:, k] = f0 * np.exp(logs[:, k])
        ut = (v * np.exp(-1j * e * t)) @ v.conj().T
        unscaled = transport(ut, delta)
        physical_norm_drift = max(physical_norm_drift,
                                  float(np.max(abs(np.linalg.norm(unscaled, axis=(1, 2)) / xnorm - 1))))
        direct = readout_norm(transport(ut, rho), transport(ut, root), unscaled)
        direct_err = max(direct_err, float(np.max(abs(readout_reconstruction[:, k] - direct) / xnorm)))
        if np.any(direct <= 0):
            raise ValueError("zero direct readout: log comparison undefined")
        direct_log_err = max(direct_log_err, float(np.max(abs(logs[:, k] - np.log(direct / f0)))))
    assert np.all(np.isfinite(logs)) and np.all(np.isfinite(norms))
    assert np.all(np.isfinite(readout_reconstruction)) and np.all(readout_reconstruction > 0)
    assert min_q > 0 and physical_norm_drift < 1e-12
    assert max_normalized_error < 1e-12 and direct_err < 1e-10 and direct_log_err < 1e-10
    rates = logs[:, 1:] / times[None, 1:]
    old_data = np.full_like(readout_reconstruction, np.nan)
    with (SOURCE / "trajectories.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            old_data[int(row["generator"]), round(float(row["time"]) / old.DT)] = float(row["readout_hs"])
    assert np.all(np.isfinite(old_data))
    old_err = float(np.max(abs(readout_reconstruction-old_data) / xnorm[:, None]))
    assert old_err < 1e-10
    telescope = float(np.max(abs(logs - np.log(readout_reconstruction / f0[:, None]))))
    assert telescope < 1e-12
    OUT.mkdir(exist_ok=False)
    with (OUT / "trajectories.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["generator", "time", "interval_readout_gain", "cumulative_log_gain",
                    "readout_hs", "normalized_state_hs", "finite_time_rate"])
        for j in range(old.COUNT):
            for k, t in enumerate(times):
                w.writerow([j, t, gains[j, k], logs[j, k], readout_reconstruction[j, k],
                            norms[j, k], "" if k == 0 else rates[j, k-1]])
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for rate in rates:
        ax[0].plot(times[1:], rate, lw=0.7, alpha=0.6)
    ax[0].plot(times[1:], np.median(rates, axis=0), color="black", lw=2)
    ax[0].set(xlabel="time", ylabel="finite-time readout rate")
    ax[1].hist(rates[:, -1], bins=8, edgecolor="black")
    ax[1].set(xlabel="rate at t=20", ylabel="count")
    fig.tight_layout()
    fig.savefig(OUT / "rates.png", dpi=160)
    plt.close(fig)
    summary = {
        "status": "finite-time, fixed instance; no asymptotic claim",
        "command": "python calculations/code/syk8_benettin_readout_rescaled.py",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "source_script_sha256": meta["script_sha256"],
        "seed": old.SEED, "epsilon": old.EPS, "dt": old.DT,
        "end": old.END, "generators": old.COUNT,
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "scipy": scipy.__version__, "matplotlib": matplotlib.__version__},
        "method": "Initialize state X0/f0. At each time evolve state and rho and sqrt(rho), measure g=||cg(state)||HS, accumulate log(g), divide underlying state by g. Reconstruct f(t)=f0 exp(sum log g).",
        "finite_time_rates_t20": rates[:, -1].tolist(),
        "rate_t20_min_median_mean_max": [float(rates[:, -1].min()), float(np.median(rates[:, -1])),
                                         float(rates[:, -1].mean()), float(rates[:, -1].max())],
        "initial_visibility": (f0 / xnorm).tolist(),
        "minimum_sampled_visibility": float(np.min(readout_reconstruction / xnorm[:, None])),
        "max_interval_gain": float(gains[:, 1:].max()),
        "max_post_rescaling_readout_error": max_normalized_error,
        "max_unscaled_physical_norm_relative_drift": physical_norm_drift,
        "max_direct_readout_error_over_initial_physical_norm": direct_err,
        "max_direct_endpoint_log_error": direct_log_err,
        "max_original_readout_error_over_initial_physical_norm": old_err,
        "max_log_telescope_error": telescope,
        "minimum_povm_probability": min_q,
        "tolerances": {"physical_norm_drift": 1e-12, "post_rescaling": 1e-12,
                       "direct_readout": 1e-10, "log_telescope": 1e-12},
        "limitations": "Zero sampled readout stops the run; between-grid zeros are not excluded. Near-zero visibility amplifies finite-time rates. Direct checks use unscaled independently spectral-transported perturbations.",
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
