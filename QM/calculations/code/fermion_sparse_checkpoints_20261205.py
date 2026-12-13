"""Sparse fermion, projective readout pilot. Full-size gate is explicitly opt-in."""
import argparse
import hashlib
import itertools
import json
import platform
import sys
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

SEED = 20261206
TOL = 1e-9
OUT = Path("calculations/results")


def hamiltonian(L, N, nnn):
    basis = [sum(1 << i for i in occ)
             for occ in itertools.combinations(range(L), N)]
    index = {b: j for j, b in enumerate(basis)}
    rows, cols, data = [], [], []
    for col, b in enumerate(basis):
        diag = 0.
        for r, coupling in ((1, 1.), (2, nnn)):
            for i in range(L-r):
                j = i+r
                diag += coupling * ((b >> i) & 1) * ((b >> j) & 1)
                if ((b >> i) & 1) != ((b >> j) & 1):
                    between = (b >> (i+1)) & ((1 << (r-1))-1)
                    rows.append(index[b ^ (1 << i) ^ (1 << j)])
                    cols.append(col)
                    data.append(-coupling * (-1)**between.bit_count())
        rows.append(col)
        cols.append(col)
        data.append(diag)
    return coo_matrix((data, (rows, cols)), shape=(len(basis),)*2).tocsr()


def normal(rng, shape):
    return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/np.sqrt(2)


def fock_check(L, N, nnn):
    size = 1 << L
    operators = []
    for i in range(L):
        a = np.zeros((size, size))
        for b in range(size):
            if (b >> i) & 1:
                a[b ^ (1 << i), b] = (-1)**(b & ((1 << i)-1)).bit_count()
        operators.append(a)
    occupations = [a.T @ a for a in operators]
    h = np.zeros((size, size))
    for r, coupling in ((1, 1.), (2, nnn)):
        for i in range(L-r):
            j = i+r
            h += coupling*(-operators[i].T@operators[j]
                           -operators[j].T@operators[i]
                           +occupations[i]@occupations[j])
    basis = [sum(1 << i for i in occ)
             for occ in itertools.combinations(range(L), N)]
    return float(np.linalg.norm(h[np.ix_(basis, basis)]-
                                hamiltonian(L, N, nnn).toarray()))


def factors_matrix(v, c):
    return (v*c) @ v.conj().T


def norm_factors(v, c):
    gram = v.conj().T @ v
    squared = np.sum(c[:, None]*c[None, :]*np.abs(gram)**2).real
    assert squared > 1e-25 and np.isfinite(squared)
    return np.sqrt(squared)


def readout(v, c, psi, q, kind):
    d = len(psi)
    root = np.sqrt(.3/d)
    root_delta = np.sqrt(.7+.3/d)-root
    overlap = q.conj().T @ v
    dx = (np.abs(overlap)**2) @ c
    if kind == "pinching":
        return q, dx
    a = q.conj().T @ psi
    p = .3/d + .7*np.abs(a)**2
    vectors = root*q + root_delta*np.outer(psi, a.conj())
    return vectors, dx/p


def direct_readout(x, psi, q, kind):
    d = len(psi)
    diagonal = np.diag(q.conj().T @ x @ q).real
    if kind == "pinching":
        return (q*diagonal) @ q.conj().T
    root = np.sqrt(.3/d)*np.eye(d) + (
        np.sqrt(.7+.3/d)-np.sqrt(.3/d))*np.outer(psi, psi.conj())
    p = .3/d + .7*np.abs(q.conj().T @ psi)**2
    return root @ ((q*(diagonal/p)) @ q.conj().T) @ root


def run_case(h, psi0, q, v0, c0, dt, steps, direct):
    d = len(psi0)
    psi = psi0.copy()
    u = expm(-1j*dt*h.toarray()) if direct else None
    apply = lambda v: expm_multiply((-1j*dt)*h, v, traceA=(-1j*dt)*h.diagonal().sum())
    rho = lambda p: .3*np.eye(d)/d + .7*np.outer(p, p.conj())
    checks = {"matrix_error": 0., "rate_error": 0., "trace_error": 0.,
              "state_norm_error": 0., "factor_norm_error": 0.,
              "repair_relative": 0., "scalar_telescope_error": 0.}
    branches = {}
    for kind in ("pinching", "reconstruction"):
        rv, rc = readout(v0, c0, psi, q, kind)
        initial = norm_factors(rv, rc)
        for mode in ("scalar", "feedback"):
            branches[kind, mode] = {"v": v0.copy(), "c": c0/initial,
                                     "x": factors_matrix(v0, c0)/initial if direct else None,
                                     "log": 0., "direct_log": 0., "initial": initial}
    checkpoints = []
    for step in range(steps):
        psi = apply(psi)
        checks["state_norm_error"] = max(checks["state_norm_error"], abs(np.linalg.norm(psi)-1))
        for (kind, mode), b in branches.items():
            v, c = apply(b["v"]), b["c"]
            rv, rc = readout(v, c, psi, q, kind)
            if direct:
                z = u @ b["x"] @ u.conj().T
                y = direct_readout(z, psi, q, kind)
            if mode == "feedback":
                # Remove trace roundoff before normalization, as in the dense pilot.
                tr = np.sum(rc*np.sum(np.abs(rv)**2, axis=0)).real
                before = norm_factors(rv, rc)
                if kind == "reconstruction":
                    rc = rc-tr
                else:
                    rv = np.column_stack((rv, psi))
                    rc = np.r_[rc-.3*tr/d, -.7*tr]
                checks["repair_relative"] = max(checks["repair_relative"],
                                                  abs(tr)*np.sqrt(.7**2+1.4*.3/d+.3**2/d)/before)
                if direct:
                    y = (y+y.conj().T)/2
                    y -= np.trace(y).real*rho(psi)
            gain = norm_factors(rv, rc)
            b["log"] += np.log(gain)
            if direct:
                dgain = np.linalg.norm(y)
                b["direct_log"] += np.log(dgain)
                b["x"] = (z if mode == "scalar" else y)/dgain
            b["v"], b["c"] = (v, c/gain) if mode == "scalar" else (rv, rc/gain)
            checks["trace_error"] = max(checks["trace_error"],
                abs(np.sum(b["c"]*np.sum(np.abs(b["v"])**2, axis=0))))
            if direct:
                actual = factors_matrix(b["v"], b["c"])
                checks["matrix_error"] = max(checks["matrix_error"],
                                              np.linalg.norm(actual-b["x"]))
                checks["factor_norm_error"] = max(checks["factor_norm_error"],
                    abs(norm_factors(b["v"], b["c"])-np.linalg.norm(actual)))
                checks["rate_error"] = max(checks["rate_error"],
                    abs(b["log"]-b["direct_log"]))
        checkpoints.append({"time": (step+1)*dt,
            "rates": {f"{kind}_{mode}": b["log"]/((step+1)*dt)
                      for (kind, mode), b in branches.items()}})
    physical_v = v0
    for _ in range(steps):
        physical_v = apply(physical_v)
    for kind in ("pinching", "reconstruction"):
        rv, rc = readout(physical_v, c0, psi, q, kind)
        expected = np.log(norm_factors(rv, rc)/branches[kind, "scalar"]["initial"])
        checks["scalar_telescope_error"] = max(checks["scalar_telescope_error"],
                                                abs(expected-branches[kind, "scalar"]["log"]))
    return checks, {"initial_readout_norm": {
        kind: branches[kind, "scalar"]["initial"]
        for kind in ("pinching", "reconstruction")}, "checkpoints": checkpoints}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--full-gate", action="store_true")
    parser.add_argument("--confirm-idle", action="store_true")
    args = parser.parse_args()
    if args.full_gate and not args.confirm_idle:
        parser.error("--full-gate requires --confirm-idle after checking headroom and other jobs")
    L, N, steps = (16, 4, 2) if args.full_gate else (6, 3, 5)
    outfile = OUT / ("fermion_sparse_checkpoints_two_step_full_20261205.json" if args.full_gate
                     else "fermion_sparse_checkpoints_validation_v2_20261205.json")
    if outfile.exists():
        raise FileExistsError(outfile)
    d = scipy.special.comb(L, N, exact=True)
    rng = np.random.default_rng(SEED)
    psi = normal(rng, d)
    psi /= np.linalg.norm(psi)
    phi = normal(rng, d)
    phi -= psi*np.vdot(psi, phi)
    phi /= np.linalg.norm(phi)
    v = np.column_stack(((psi+phi)/np.sqrt(2), (psi-phi)/np.sqrt(2)))
    c = np.array([1., -1.])/np.sqrt(2)
    q, r = np.linalg.qr(normal(rng, (d, d)))
    q *= np.exp(-1j*np.angle(np.diag(r)))[None, :]
    checks = {"basis_unitarity": float(np.linalg.norm(q.conj().T@q-np.eye(d))),
              "initial_tangent_trace": float(abs(np.trace(factors_matrix(v, c)))),
              "density_trace": float(abs(.3+.7*np.vdot(psi, psi)-1)),
              "density_min_eigenvalue_analytic": .3/d,
              "one_particle_spectrum": float(np.max(np.abs(
                  np.linalg.eigvalsh(hamiltonian(L, 1, 0).toarray()) -
                  np.sort([-2*np.cos(np.pi*k/(L+1)) for k in range(1, L+1)]))))}
    if not args.full_gate:
        checks["fock_sign_integrable"] = fock_check(L, N, 0.)
        checks["fock_sign_nonintegrable"] = fock_check(L, N, .96)
    results = {}
    for label, h in (("identity", hamiltonian(L, N, 0)*0),
                     ("integrable", hamiltonian(L, N, 0)),
                     ("nonintegrable", hamiltonian(L, N, .96))):
        checks[label+"_hermiticity"] = float(scipy.sparse.linalg.norm(h-h.conj().T))
        test, rates = run_case(h, psi, q, v, c, .2, steps, not args.full_gate)
        checks[label] = test
        results[label] = rates
    for key, value in checks.items():
        if isinstance(value, dict):
            assert max(value.values()) < TOL, (key, value)
        elif key != "density_min_eigenvalue_analytic":
            assert value < TOL, (key, value)
    data = {"status": "provisional feasibility pilot; not a chaos test",
            "command": "python " + " ".join(sys.argv),
            "environment": "Validation run: OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1",
            "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "versions": {"python": platform.python_version(), "numpy": np.__version__,
                         "scipy": scipy.__version__},
            "parameters": {"seed": SEED, "L": L, "N": N, "dimension": d,
                           "dt": .2, "steps": steps, "tolerance": TOL},
            "protocol": "Same independent Haar random psi and rank-one projective basis for all Hamiltonians. rho=.7|psi><psi|+.3I/d; tangent HS-unit -i[A,rho] direction represented as rank two with independent Haar orthogonal direction. Projective reconstruction and pinching share the complete rank-one PVM; this is NOT the original five-outcome Wishart POVM. Both scalar and feedback begin normalized by initial readout norm. Each step evolves rho and tangent unitarily; scalar only divides tangent by readout HS norm, feedback replaces tangent by readout divided by its HS norm. Feedback subtracts trace times rho before normalization. Identity control uses H=0.",
            "limitations": "One state and one projective detector, short horizon; no chaos inference. Full gate is unbenchmarked, uses dense projective basis and factor Gram matrices, and can be expensive in memory and time. No Wishart POVM. The full-system random initial state does not reproduce the paper expansion preparation. Direct dense comparison is only performed at small size.",
            "checks": checks, "rates": results}
    outfile.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps({"path": str(outfile), "checks": checks, "rates": results}, indent=2))


if __name__ == "__main__":
    main()
