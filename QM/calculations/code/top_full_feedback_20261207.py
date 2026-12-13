import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm, null_space
from scipy.special import comb


HORIZONS = (1, 4, 8, 16, 32, 64)
TOL = 1e-10
OUT = Path("calculations/results/top_full_feedback_20261207.json")


def setup(j, k):
    d = 2 * j + 1
    m = np.arange(-j, j + 1, dtype=float)
    jp = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), -1)
    jy = (jp - jp.T) / (2j)
    u = np.exp(-1j * k * m**2 / (2 * j))[:, None] * expm(-1j * np.pi * jy / 2)
    n = np.arange(d)
    psi = (np.sqrt(comb(2 * j, n)) * np.cos(1.1 / 2)**n
           * np.sin(1.1 / 2)**(2 * j - n) * np.exp(-1j * n * 0.7))
    psi /= np.linalg.norm(psi)
    return u, psi


def outputs(psi, d, kind):
    if kind == "pinching":
        return np.eye(d, dtype=complex)[:, :, None] * np.eye(d)[None, :, :]
    # sqrt(.8 |psi><psi| + .2 I/d) = a I + b |psi><psi|.
    a = np.sqrt(.2 / d)
    b = np.sqrt(.8 + .2 / d) - a
    s = a * np.eye(d) + b * np.outer(psi, psi.conj())
    p = np.sum(abs(s)**2, axis=0)
    return np.einsum("ai,bi,i->iab", s, s.conj(), 1 / p)


def run(j, k, horizons=HORIZONS):
    u, psi = setup(j, k)
    d = len(psi)
    q = null_space(np.ones((1, d)))
    assert np.linalg.norm(u.conj().T @ u - np.eye(d)) < TOL
    assert abs(np.linalg.norm(psi) - 1) < TOL
    res = {}
    diagnostics = {"unitary_residual": float(np.linalg.norm(u.conj().T @ u - np.eye(d))),
                   "min_reference_eigenvalue": .2 / d, "max_trace_error": 0.0,
                   "min_output_eigenvalue": 0.0, "max_hermiticity_error": 0.0}
    for kind in ("pinching", "petz"):
        state = psi.copy()
        product = np.eye(d - 1)
        logscale = 0.0
        previous = None
        rates = {}
        for t in range(1, max(horizons) + 1):
            state = u @ state
            a = outputs(state, d, kind)
            diagnostics["max_trace_error"] = max(diagnostics["max_trace_error"],
                float(np.max(abs(np.trace(a, axis1=1, axis2=2) - 1))))
            diagnostics["max_hermiticity_error"] = max(diagnostics["max_hermiticity_error"],
                float(np.max(abs(a - a.conj().transpose(0, 2, 1)))))
            diagnostics["min_output_eigenvalue"] = min(diagnostics["min_output_eigenvalue"],
                float(np.min(np.linalg.eigvalsh(a))))
            if previous is not None:
                # Each column gives the measured distribution of U A_i U†.
                moved = np.einsum("ab,ibc,dc->iad", u, previous, u.conj(), optimize=True)
                transfer = np.diagonal(moved, axis1=1, axis2=2).real.T
                product = (q.T @ transfer @ q) @ product
                scale = np.linalg.norm(product, ord=2)
                if scale == 0 or not np.isfinite(scale):
                    raise FloatingPointError(f"unresolved product at {j=}, {k=}, {kind=}, {t=}")
                product /= scale
                logscale += np.log(scale)
            if t in horizons:
                gram = np.einsum("iab,jba->ij", a, a).real
                h = product.T @ (q.T @ gram @ q) @ product
                h = (h + h.T) / 2
                eig = np.linalg.eigvalsh(h)[-1]
                if eig <= 0 or not np.isfinite(eig):
                    raise FloatingPointError(f"unresolved largest singular value at {j=}, {k=}, {kind=}, {t=}")
                log_sigma = logscale + .5 * np.log(eig)
                rates[str(t)] = {"log_sigma": float(log_sigma), "rate": float(log_sigma / t)}
            previous = a
        res[kind] = rates
    assert diagnostics["max_trace_error"] < TOL
    assert diagnostics["max_hermiticity_error"] < TOL
    assert diagnostics["min_output_eigenvalue"] > -TOL
    return res, diagnostics


def brute_validation():
    j, k = 1, 6
    u, psi = setup(j, k)
    d = len(psi)
    basis = []
    q = null_space(np.ones((1, d)))
    for v in q.T:
        basis.append(np.diag(v).astype(complex))
    for i in range(d):
        for z in range(i + 1, d):
            x = np.zeros((d, d), complex)
            x[i, z] = x[z, i] = 1 / np.sqrt(2)
            basis.append(x)
            x = np.zeros((d, d), complex)
            x[i, z], x[z, i] = -1j / np.sqrt(2), 1j / np.sqrt(2)
            basis.append(x)
    basis = np.array(basis)
    reduced, _ = run(j, k, (1, 2, 4, 8))
    errors = {}
    for kind in ("pinching", "petz"):
        state = psi.copy()
        product = np.eye(d*d - 1)
        errs = []
        for t in range(1, 9):
            state = u @ state
            a = outputs(state, d, kind)
            evolved = np.einsum("ab,ibc,dc->iad", u, basis, u.conj(), optimize=True)
            coeff = np.diagonal(evolved, axis1=1, axis2=2).real
            mapped = np.einsum("ni,iab->nab", coeff, a)
            matrix = np.einsum("iab,jba->ij", basis, mapped).real
            product = matrix @ product
            if t in (1, 2, 4, 8):
                direct = np.linalg.svd(product, compute_uv=False)[0]
                expected = np.exp(reduced[kind][str(t)]["log_sigma"])
                errs.append(abs(direct - expected) / direct)
        errors[kind] = max(errs)
        assert errors[kind] < TOL
    return {"j": j, "k": k, "horizons": [1, 2, 4, 8],
            "max_relative_errors": errors}


def main():
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite {OUT}")
    check = brute_validation()
    cases = {}
    for j in (5, 10, 20):
        for k in (0, 6):
            rates, diagnostics = run(j, k)
            cases[f"j={j},k={k}"] = {"rates": rates, "checks": diagnostics}
    data = {"status": "final numerical finite-time results",
            "command": "python calculations/code/top_full_feedback_20261207.py",
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "python": sys.version, "platform": platform.platform(),
            "numpy": np.__version__, "scipy": scipy.__version__,
            "blas_threads": 1, "seed": None, "tolerance": TOL,
            "horizons": list(HORIZONS),
            "coherent_convention": "ascending m, exp(-i phi Jz) exp(-i theta Jy)|j,j>",
            "reference": "0.8 coherent projector + 0.2 I/d; unitary orbit",
            "petz": "reconstruct post-U reference: sqrt(rho) |i><i| sqrt(rho) / rho_ii",
            "observable": "log largest HS singular value of feedback product on all traceless Hermitian operators / horizon",
            "stability": "spectral-norm renormalization at every transfer; zero or nonfinite factors raise, not treated as zero",
            "brute_force_validation": check, "cases": cases}
    OUT.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"validation": check, "cases": cases}, indent=2))


if __name__ == "__main__":
    main()
