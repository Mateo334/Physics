"""Audit the saved readout trajectories without modifying the original run."""
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm
import syk8_continuous_benettin as original

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results" / "syk8_continuous_benettin_20261130"
OUT = ROOT / "results" / "syk8_benettin_readout_audit_20261130"


def main():
    original_path = Path(original.__file__)
    metadata = json.loads((SOURCE / "summary.json").read_text(encoding="utf-8"))
    assert hashlib.sha256(original_path.read_bytes()).hexdigest() == metadata["script_sha256"]
    rng = np.random.default_rng(original.SEED)
    rng.normal(scale=np.sqrt(6 / 8**3), size=70)
    eye = np.eye(16, dtype=complex)
    ket = np.ones(16, complex) / 4
    rho = 0.9 * np.outer(ket, ket.conj()) + 0.1 * eye / 16
    srho = np.sqrt(0.1 / 16) * eye + (
        np.sqrt(0.9 + 0.1 / 16) - np.sqrt(0.1 / 16)) * np.outer(ket, ket.conj())
    projectors = np.array([np.diag([int(k // 4 == j) for k in range(16)])
                           for j in range(4)])
    norms = []
    reconstructed_initial = []
    for _ in range(original.COUNT):
        g = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
        g = (g + g.conj().T) / 2
        g /= np.linalg.norm(g)
        u = expm(-1j * original.EPS * g)
        delta = u @ rho @ u.conj().T - rho
        norms.append(np.linalg.norm(delta))
        q = np.einsum("aij,ji->a", projectors, rho).real
        p = np.einsum("aij,ji->a", projectors, delta).real
        reconstructed_initial.append(np.linalg.norm(
            np.einsum("a,aij->ij", p / q, srho @ projectors @ srho)))
    data = np.full((original.COUNT, round(original.END / original.DT) + 1), np.nan)
    with (SOURCE / "trajectories.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == data.size
    for row in rows:
        j = int(row["generator"])
        k = round(float(row["time"]) / original.DT)
        assert np.isnan(data[j, k])
        data[j, k] = float(row["readout_hs"])
    assert np.all(np.isfinite(data)) and np.all(data > 0)
    initial_error = np.max(np.abs(data[:, 0] - reconstructed_initial) / data[:, 0])
    assert initial_error < 1e-12
    visibility = data / np.array(norms)[:, None]
    interval_logs = np.log(data[:, 1:] / data[:, :-1])
    cumulative = np.cumsum(interval_logs, axis=1)
    endpoints = np.log(data[:, 1:] / data[:, :1])
    err = np.max(np.abs(cumulative - endpoints))
    final_err = np.max(np.abs(cumulative[:, -1] - original.END * np.array(metadata["t20_rates"])))
    assert err < 1e-12 and final_err < 1e-12
    assert np.max(np.abs(data[:, -1] / data[:, 0] - np.exp(original.END *
                  np.array(metadata["t20_rates"])))) < 1e-12
    OUT.mkdir(exist_ok=False)
    with (OUT / "per_direction.csv").open("x", newline="") as f:
        w = csv.writer(f)
        w.writerow(["generator", "initial_tangent_hs", "initial_visibility",
                    "minimum_sampled_visibility", "max_interval_gain",
                    "max_interval_log_gain", "rate_at_20"])
        for j in range(original.COUNT):
            w.writerow([j, norms[j], visibility[j, 0], visibility[j].min(),
                        np.exp(interval_logs[j].max()), interval_logs[j].max(),
                        metadata["t20_rates"][j]])
    result = {
        "command": "python calculations/code/syk8_benettin_readout_audit.py",
        "audit_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "source_script_sha256": metadata["script_sha256"],
        "source_trajectories_sha256": hashlib.sha256((SOURCE / "trajectories.csv").read_bytes()).hexdigest(),
        "seed": original.SEED, "epsilon": original.EPS, "dt": original.DT,
        "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
        "tolerance": 1e-12,
        "max_all_times_telescope_absolute_error": float(err),
        "max_final_log_vs_saved_rate_absolute_error": float(final_err),
        "max_reconstructed_initial_readout_relative_error": float(initial_error),
        "initial_visibility": visibility[:, 0].tolist(),
        "minimum_sampled_visibility": float(visibility.min()),
        "minimum_sampled_visibility_location_generator_time": [
            int(np.unravel_index(visibility.argmin(), visibility.shape)[0]),
            float(np.unravel_index(visibility.argmin(), visibility.shape)[1] * original.DT)],
        "largest_interval_gain": float(np.exp(interval_logs.max())),
        "largest_interval_log_gain": float(interval_logs.max()),
        "note": "Visibility uses constant initial underlying HS norm; original run independently checked its conservation. Log telescoping is an algebraic audit of saved positive readouts, not an independent dynamical calculation. Near-zero visibility makes endpoint rates sensitive; zero readouts make logs undefined."
    }
    (OUT / "summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
