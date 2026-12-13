"""Energy moments of five localized Gaussian-orbital fermion Slater states."""
import hashlib
import itertools
import json
import os
import platform
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import scipy
from fermion_sparse_staged_20261204 import hamiltonian

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_gaussian_slater_uncertainty_20261211"
TOL = 1e-9


def main():
    OUT.mkdir(exist_ok=False)
    occupations = np.array(list(itertools.combinations(range(24), 4)))
    assert occupations.shape == (10626, 4)
    hs = {str(c): hamiltonian(24, 4, c).tocsr() for c in (0., .96)}
    checks = dict(hamiltonian_hermiticity=0., orbital_orthogonality=0.,
                  state_norm_error=0., mean_imaginary=0.,
                  second_moment_variance_disagreement=0.)
    for h in hs.values():
        diff = h-h.conj().T
        checks["hamiltonian_hermiticity"] = max(checks["hamiltonian_hermiticity"],
                                                 float(np.linalg.norm(diff.data)))
    configurations = [
        ([3, 9, 15, 21], 1.5, 0.),
        ([3, 9, 15, 21], 1.5, np.pi/2),
        ([3, 9, 15, 21], 1.5, np.pi),
        ([3, 5, 7, 9], 1.5, 0.),
        ([3, 9, 15, 21], 3., 0.),
    ]
    sites = np.arange(1, 25)[:, None]
    rows = []
    for centers, sigma, k in configurations:
        raw = np.exp(-(sites-np.array(centers)[None, :])**2/(4*sigma**2))*np.exp(1j*k*sites)
        orbitals, triangular = np.linalg.qr(raw, mode="reduced")
        assert np.min(np.abs(np.diag(triangular))) > 1e-12
        checks["orbital_orthogonality"] = max(checks["orbital_orthogonality"],
            float(np.linalg.norm(orbitals.conj().T@orbitals-np.eye(4))))
        psi = np.linalg.det(orbitals[occupations])
        norm = float(np.vdot(psi, psi).real)
        checks["state_norm_error"] = max(checks["state_norm_error"], abs(norm-1))
        assert abs(norm-1) < TOL
        values = {}
        for coupling, h in hs.items():
            action = h@psi
            mean = np.vdot(psi, action)
            checks["mean_imaginary"] = max(checks["mean_imaginary"], float(abs(mean.imag)))
            variance = float(np.linalg.norm(action-mean.real*psi)**2)
            second = float(np.vdot(action, action).real-mean.real**2)
            checks["second_moment_variance_disagreement"] = max(
                checks["second_moment_variance_disagreement"], abs(variance-second))
            assert variance >= 0
            values[coupling] = dict(mean_energy=float(mean.real), variance=variance,
                                    energy_uncertainty=float(np.sqrt(variance)))
        rows.append(dict(centers=centers, sigma=sigma, momentum=float(k),
                         momentum_in_pi=float(k/np.pi), state_norm=norm, models=values))
    assert max(checks.values()) < TOL
    files = [Path(__file__), ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="numerically tested; five matched Slater preparations",
        command="python calculations/code/fermion_gaussian_slater_uncertainty_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        seed=None, tolerance=TOL,
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
        threads=dict(OPENBLAS_NUM_THREADS=os.environ.get("OPENBLAS_NUM_THREADS"),
                     OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS")),
        parameters=dict(L=24, N=4, dimension=10626, sites="1..24", nearest_hopping=1,
                        nearest_interaction=1, next_nearest=[0, .96], reflection_restriction=False),
        preparation="Localized Gaussian orbitals exp(-(j-center)^2/(4 sigma^2))*exp(i*k*j), QR orthonormalized, with determinants in itertools.combinations site-occupation order. Sigma is the untruncated single-orbital probability width before orthonormalization; these are fermionic Slater states, not bosonic/Glauber coherent states.",
        variance_definition="||H psi - <H> psi||^2; independently checked against ||H psi||^2 - <H>^2",
        checks=checks, preparations=rows)
    with (OUT/"summary.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(json.dumps(dict(preparations=rows, checks=checks), indent=2))


if __name__ == "__main__":
    main()
