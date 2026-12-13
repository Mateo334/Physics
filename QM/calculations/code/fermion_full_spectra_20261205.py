"""Provisional compressed feedback spectra; see output metadata for conventions."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
import hashlib
import json
import platform
import time
from pathlib import Path
import numpy as np
import scipy
from fermion_readout_fast_20261205 import (
    setup, effects_for, gaussian, dense_read, run_diagonal, run_wish,
    SEED, BSEED, DT, FAMILIES,
)
from fermion_sparse_staged_20261204 import hamiltonian

OUT = Path("calculations/results/fermion_full_spectra_20261205")
RTOL = 1e-12


def realvec(a):
    a = a.reshape(len(a), -1).T
    return np.concatenate((a.real, a.imag), axis=0)


def factors(e, psi, pinching):
    d = len(psi)
    alpha, beta = .3/d, .7
    pp = np.outer(psi, psi.conj())
    rho = alpha*np.eye(d) + beta*pp
    p = np.einsum("aij,ji->a", e, rho).real
    assert p.min() > 0
    if pinching:
        b = e - np.eye(d)/d
    else:
        root = np.sqrt(alpha)*np.eye(d) + (np.sqrt(alpha+beta)-np.sqrt(alpha))*pp
        b = root@e@root/p[:, None, None] - rho
    assert np.max(np.abs(np.trace(b, axis1=1, axis2=2))) < 1e-10
    return realvec(b)


def thin_basis(b, rank):
    # SVD only the m x m Gram matrix, not the ambient 2d² x m matrix.
    g = b.T@b
    val, v = np.linalg.eigh((g+g.T)/2)
    order = np.argsort(val)[::-1]
    val, v = val[order], v[:, order]
    if val[rank-1] <= RTOL**2*val[0]:
        raise ArithmeticError("output basis numerically unresolved")
    r = np.sqrt(val[:rank])[:, None]*v[:, :rank].T
    q = (b@v[:, :rank])/np.sqrt(val[:rank])[None, :]
    assert np.linalg.norm(q.T@q-np.eye(rank)) < 1e-6
    return q, r


def matrices_from_real(q, d):
    n = d*d
    return (q[:n].T+1j*q[n:].T).reshape(-1, d, d)


def compute(e, u, psi0, steps, pinching, check=False):
    d, m = len(psi0), len(e)
    rank = m-1
    ae = e-np.trace(e, axis1=1, axis2=2).real[:, None, None]*np.eye(d)/d
    qa, ra = thin_basis(realvec(ae), rank)
    # First input basis consists of right singular vectors of the first map.
    psi = u@psi0
    qb, rb = thin_basis(factors(e, psi, pinching), rank)
    first = rb@ra.T
    left, first_s, right = np.linalg.svd(first, full_matrices=False)
    if first_s[-1] <= RTOL*first_s[0]:
        raise ArithmeticError("first-step rank numerically unresolved")
    q = qb@left
    logdiag = np.log(first_s)
    product = np.diag(first_s)
    dense_errors = []
    identity_errors = []
    if check:
        x = matrices_from_real(qa@right.T, d)
        # Undo U on the chosen first-step right singular vectors.
        x = u.conj().T@x@u
        y = dense_read(e, psi, u@x[0]@u.conj().T,
                       "pinching" if pinching else "wishart")
        rho = .3/d*np.eye(d)+.7*np.outer(psi, psi.conj())
        y -= np.trace(y).real*rho
        dense_errors.append(np.linalg.norm(realvec(y[None])[:, 0]-q[:, 0]*first_s[0]))
    for _ in range(1, steps):
        psi = u@psi
        qb, rb = thin_basis(factors(e, psi, pinching), rank)
        old = matrices_from_real(q, d)
        rotated = u@old@u.conj().T
        outcome = np.einsum("aij,kji->ak", e, rotated, optimize=True).real
        trans = rb@outcome
        z, r = np.linalg.qr(trans)
        diag = np.abs(np.diag(r))
        sv = np.linalg.svd(trans, compute_uv=False)
        if sv[-1] <= RTOL*sv[0] or np.any(diag == 0):
            raise ArithmeticError("step QR rank numerically unresolved")
        logdiag += np.log(diag)
        q = qb@z
        product = r@product
        if check:
            identity_errors.append(abs(np.linalg.slogdet(trans)[1]-np.log(diag).sum()))
            y = dense_read(e, psi, rotated[0], "pinching" if pinching else "wishart")
            rho = .3/d*np.eye(d)+.7*np.outer(psi, psi.conj())
            y -= np.trace(y).real*rho
            dense_errors.append(np.linalg.norm(realvec(y[None])[:, 0]-(qb@trans)[:, 0]))
    singular = np.linalg.svd(product, compute_uv=False)
    if check and singular[-1] > RTOL*singular[0]:
        identity_errors.append(abs(np.log(singular).sum()-logdiag.sum()))
    reliable = singular > RTOL*singular[0]
    # Unresolved is NaN, not a purported exact zero or a clipped logarithm.
    sv_rates = np.full(rank, np.nan)
    sv_rates[reliable] = np.log(singular[reliable])/(steps*DT)
    return logdiag/(steps*DT), sv_rates, dict(
        dense_error=max(dense_errors, default=0),
        qr_determinant_error=max(identity_errors, default=0),
        singular_resolved=int(reliable.sum()),
        orthogonality_error=float(np.linalg.norm(q.T@q-np.eye(rank))))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--validate", action="store_true")
    p.add_argument("--states", type=int, default=1)
    p.add_argument("--draws", type=int, default=1)
    p.add_argument("--families", nargs="+", choices=FAMILIES, default=list(FAMILIES))
    args = p.parse_args()
    d, L, N = (20, 6, 3) if args.validate else (70, 8, 4)
    steps = 5 if args.validate else 30
    assert 1 <= args.states <= 100 and 1 <= args.draws <= 2
    # Always generate all 100 states: detector draws then exactly match source.
    psi, z, detectors = setup(d, 100, SEED)
    hs = [np.zeros((d, d)), hamiltonian(L, N, 0).toarray(),
          hamiltonian(L, N, .96).toarray()]
    units = []
    for h in hs:
        ev, v = np.linalg.eigh(h)
        units.append((v*np.exp(-1j*ev*DT))@v.conj().T)
    digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    OUT.mkdir(exist_ok=True)
    start = time.perf_counter()
    for family in args.families:
        for j, (q, wish) in enumerate(detectors[:args.draws]):
            e = effects_for(family, q, wish)
            assert np.linalg.norm(e.sum(axis=0)-np.eye(d)) < 1e-9
            assert np.linalg.eigvalsh(e).min() > -1e-9
            label = f"{'validation' if args.validate else 'pilot'}_{family}_{j}_{args.states}"
            path = OUT/(label+".npz")
            if path.exists():
                raise FileExistsError(path)
            qr = np.empty((3, args.states, len(e)-1))
            sv = np.empty_like(qr)
            checks = []
            for h, u in enumerate(units):
                for i in range(args.states):
                    qr[h, i], sv[h, i], ck = compute(
                        e, u, psi[i], steps, family == "pinching", args.validate)
                    checks.append(ck)
                    assert ck["dense_error"] < 1e-8
                    assert ck["qr_determinant_error"] < 1e-8
            np.savez_compressed(path, qr=qr, singular=sv, checks=json.dumps(checks))
            print(label, "seconds", round(time.perf_counter()-start, 2),
                  "positive QR means", np.maximum(qr, 0).sum(axis=-1).mean(axis=-1),
                  "resolved singular", min(x["singular_resolved"] for x in checks),
                  flush=True)
    meta = dict(command="python "+" ".join(__import__("sys").argv),
                sha256=digest, source_sha256=hashlib.sha256(
                    Path("calculations/code/fermion_readout_fast_20261205.py").read_bytes()).hexdigest(),
                seed=SEED, bootstrap_seed=BSEED, states=args.states, draws=args.draws,
                L=L, N=N, dt=DT, steps=steps, tolerance=RTOL,
                runtime_seconds=time.perf_counter()-start,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                basis="first-step right singular vectors ordered by decreasing singular value, then an arbitrary orthonormal basis of its kernel; kernel QR rates are exactly -inf",
                rank="structural upper bound m-1; full ambient trace-zero dimension d^2-1; rank numerically verified only to tolerance",
                singular="NaN denotes numerically unresolved, not exact zero; product singular values may be ill-conditioned",
                status="provisional pilot; finite time; no asymptotic claim")
    target = OUT/(("validation" if args.validate else "pilot")+
                  f"_metadata_{args.states}_{args.draws}_{'_'.join(args.families)}.json")
    if target.exists():
        raise FileExistsError(target)
    target.write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
