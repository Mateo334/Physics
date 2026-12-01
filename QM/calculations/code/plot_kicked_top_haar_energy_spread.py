"""Haar-pure-state energy-spread distributions for three kicked-top strengths."""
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
from scipy.stats import ks_2samp

from kicked_top_instantaneous_povm_pga import J, D, spin

SEED, N, PHASE = 20261126, 5000, .1
STRENGTHS = (2, 4, 6)
OUT = Path(__file__).resolve().parents[1] / "results"
STEM = "kicked_top_haar_deltaH_j10_K2_K4_K6_20261126"


def main():
    paths = [OUT / f"{STEM}.{ext}" for ext in ("png", "json", "npz")]
    if any(path.exists() for path in paths):
        raise FileExistsError("Refusing to replace existing results")
    q, jy, _ = spin()
    h = np.pi * jy  # Rotation segment at t=1.1, not Floquet logarithm.
    rotation = expm(-.5j * h)
    partial_rotation = expm(-1j * PHASE * h)
    assert np.linalg.norm(rotation.conj().T @ rotation - np.eye(D)) < 1e-12
    rng = np.random.default_rng(SEED)
    raw = rng.normal(size=(D, N)) + 1j * rng.normal(size=(D, N))
    initial = raw / np.linalg.norm(raw, axis=0)
    spreads = {}
    summary = {}
    for k in STRENGTHS:
        twist = np.exp(-1j * k * q**2 / (2 * J))
        psi = partial_rotation @ (twist[:, None] * (rotation @ initial))
        assert np.max(np.abs(np.linalg.norm(psi, axis=0) - 1)) < 2e-13
        hp = h @ psi
        mean = np.sum(psi.conj() * hp, axis=0).real
        variance = np.sum(hp.conj() * hp, axis=0).real - mean**2
        assert variance.min() > -1e-9
        delta = np.sqrt(np.maximum(variance, 0))
        spreads[f"K{k}"] = delta
        summary[f"K{k}"] = {
            "mean": float(delta.mean()),
            "median": float(np.median(delta)),
            "q05": float(np.quantile(delta, .05)),
            "q95": float(np.quantile(delta, .95)),
            "mean_square": float(np.mean(variance)),
        }
    trh2 = np.trace(h @ h).real
    haar_mean_square = (D * trh2 - np.trace(h).real**2) / (D * (D + 1))
    for value in summary.values():
        assert abs(value["mean_square"] / haar_mean_square - 1) < .05
    bins = np.linspace(0, np.pi * J, 46)
    fig, ax = plt.subplots(figsize=(8, 4.7))
    for k in STRENGTHS:
        ax.hist(spreads[f"K{k}"], bins=bins, density=True, histtype="step",
                linewidth=1.8, label=f"K={k}")
    ax.set(xlabel=r"Energy uncertainty $\Delta H_R$ (with $\hbar=1$)",
           ylabel="Probability density",
           title="Haar-random pure states; j=10, after one kick, t=1.1")
    ax.legend()
    fig.tight_layout()
    fig.savefig(paths[0], dpi=180)
    plt.close(fig)
    report = {
        "description": "Haar-random initial pure states, same 5000 vectors for all K",
        "model": "j=10, d=21; U_K=exp(-i K Jz^2/(2j)) exp(-i pi Jy/2); "
                 "psi(t=1.1)=exp(-i 0.1 pi Jy) U_K psi(0); H_R=pi Jy",
        "seed": SEED, "samples": N, "strengths": STRENGTHS,
        "haar_mean_deltaH_squared_exact": float(haar_mean_square),
        "pairwise_ks_distance": {f"{a},{b}": float(ks_2samp(spreads[f"K{a}"], spreads[f"K{b}"]).statistic)
                                 for a, b in ((2, 4), (2, 6), (4, 6))},
        "statistics": summary, "python": platform.python_version(),
        "numpy": np.__version__, "scipy": scipy.__version__,
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "source_spin_sha256": hashlib.sha256(
            (Path(__file__).parent / "kicked_top_instantaneous_povm_pga.py").read_bytes()).hexdigest(),
    }
    with paths[1].open("x", encoding="utf-8") as file:
        json.dump(report, file, indent=2)
    with paths[2].open("xb") as file:
        np.savez_compressed(file, **spreads)
    print(json.dumps({k: report[k] for k in ("haar_mean_deltaH_squared_exact",
                                             "pairwise_ks_distance", "statistics")}, indent=2))


if __name__ == "__main__":
    main()
