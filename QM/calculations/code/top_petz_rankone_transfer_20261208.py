"""Rank-one Petz transfer implementation and comparison to dense helper."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
from scipy.linalg import null_space
import top_full_feedback_20261207 as dense


def run(j, k, horizons=tuple(range(1, 65))):
    u, psi = dense.setup(j, k)
    d = len(psi)
    q = null_space(np.ones((1, d)))
    assert np.linalg.norm(u.conj().T @ u - np.eye(d)) < dense.TOL
    prod = np.eye(d-1)
    logscale = 0.
    previous = None
    rates = {}
    diagnostics = {"unitary_residual": float(np.linalg.norm(u.conj().T@u-np.eye(d))),
                   "min_reference_eigenvalue": .2/d, "max_trace_error": 0.,
                   "min_output_eigenvalue": 0., "max_hermiticity_error": 0.,
                   "min_probability": 1., "max_root_square_error": 0.}
    for t in range(1, max(horizons)+1):
        psi = u@psi
        pure = np.outer(psi, psi.conj())
        root = np.sqrt(.2/d)*np.eye(d) + (np.sqrt(.8+.2/d)-np.sqrt(.2/d))*pure
        p = np.sum(abs(root)**2, axis=0)
        assert np.min(p) > 0
        diagnostics["min_probability"] = min(diagnostics["min_probability"], float(np.min(p)))
        diagnostics["max_root_square_error"] = max(diagnostics["max_root_square_error"],
            float(np.linalg.norm(root@root-(.8*pure+.2*np.eye(d)/d))))
        diagnostics["max_trace_error"] = max(diagnostics["max_trace_error"],
            float(np.max(abs(np.sum(abs(root)**2, axis=0)/p-1))))
        if previous is not None:
            oldroot, oldp = previous
            transfer = abs(u@oldroot)**2/oldp[None, :]
            prod = (q.T@transfer@q)@prod
            scale = np.linalg.norm(prod, ord=2)
            if not np.isfinite(scale) or scale <= 0:
                raise FloatingPointError(f"unresolved product at {j=}, {k=}, {t=}")
            prod /= scale
            logscale += np.log(scale)
        if t in horizons:
            gram = abs(root.conj().T@root)**2 / (p[:, None]*p[None, :])
            h = prod.T@(q.T@gram@q)@prod
            eig = np.linalg.eigvalsh((h+h.T)/2)[-1]
            if eig <= 0 or not np.isfinite(eig):
                raise FloatingPointError(f"unresolved singular value at {j=}, {k=}, {t=}")
            rates[str(t)] = {"log_sigma": float(logscale+.5*np.log(eig)),
                             "rate": float((logscale+.5*np.log(eig))/t)}
        previous = root, p
    assert diagnostics["max_root_square_error"] < dense.TOL
    return rates, diagnostics


if __name__ == "__main__":
    for j in (1, 3, 5):
        for k in (3, 6):
            horizons = (1, 2, 4, 8)
            fast, _ = run(j, k, horizons)
            old, _ = dense.run(j, k, horizons)
            err = max(abs(fast[str(t)]["log_sigma"]-old["petz"][str(t)]["log_sigma"])
                      for t in horizons)
            assert err < 1e-10
            print(f"j={j}, k={k}: max log singular value discrepancy {err:.3g}")
