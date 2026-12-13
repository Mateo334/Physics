"""Pilot: unrestricted generator optimization of the two original readout ratios.

Run from projects/chaos: python Mateo/optimized_readout_pilot.py
Output is created exclusively, never overwritten. See its metadata for deviations.
"""
import argparse
import hashlib
import json
import platform
import subprocess
import sys
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm

TOL = 1e-10
EPS = 0.001


def optimum(a, b):
    """Supremum ||b x||/||a x||, x real; rank and kernel tested at TOL."""
    _, s, vh = np.linalg.svd(a, full_matrices=True)
    if not len(s) or s[0] == 0:
        return {"status": "undefined_initial_readout"}
    rank = int(np.sum(s > TOL * s[0]))
    null = vh[rank:].T
    leak = np.linalg.norm(b @ null, 2) if null.shape[1] else 0.0
    scale = np.linalg.norm(b, 2)
    relative = leak / scale if scale else 0.0
    if relative > TOL:
        return {"status": "infinite", "initial_rank": rank,
                "kernel_leak_relative": relative, "kernel_leak_absolute": leak}
    if scale == 0:
        return {"status": "zero", "initial_rank": rank,
                "kernel_leak_relative": relative, "gain": 0.0}
    whitened = vh[:rank].T / s[:rank]
    gain = np.linalg.svd(b @ whitened, compute_uv=False)[0]
    return {"status": "finite_to_tolerance", "initial_rank": rank,
            "kernel_leak_relative": relative, "gain": float(gain)}


def fermion(L, particles, coupling):
    basis = [sum(1 << i for i in sites) for sites in combinations(range(L), particles)]
    index = {state: i for i, state in enumerate(basis)}
    H = np.zeros((len(basis), len(basis)), complex)
    for col, state in enumerate(basis):
        for distance, hopping in ((1, 1.0), (2, coupling)):
            for i in range(L - distance):
                ni, nj = (state >> i) & 1, (state >> (i + distance)) & 1
                H[col, col] += hopping * ni * nj
                if ni != nj:
                    between = (state >> (i + 1)) & ((1 << (distance - 1)) - 1)
                    row = index[state ^ (1 << i) ^ (1 << (i + distance))]
                    H[row, col] -= hopping * (-1)**between.bit_count()
    return H


def syk(N, rng):
    I = np.eye(2)
    X = np.array([[0, 1], [1, 0]])
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1, -1])
    majoranas = []
    for site in range(N // 2):
        for pauli in (X, Y):
            op = np.ones((1, 1), complex)
            for pos in range(N // 2):
                op = np.kron(op, Z if pos < site else pauli if pos == site else I)
            majoranas.append(op / np.sqrt(2))
    H = np.zeros((2**(N // 2),) * 2, complex)
    for indices in combinations(range(N), 4):
        a, b, c, d = (majoranas[i] for i in indices)
        H += rng.normal(scale=np.sqrt(6 / N**3)) * a @ b @ c @ d
    return H


def top(k, substeps):
    j, p = 3.5, np.pi / 2
    m = np.arange(-j, j + 1)
    raising = np.diag(np.sqrt((j - m[:-1]) * (j + m[:-1] + 1)), -1)
    jy = (raising - raising.T) / (2j)
    rotation = expm(-1j * p * jy / substeps)
    period = [rotation.copy() for _ in range(substeps)]
    period[-1] = np.diag(np.exp(-1j * k * m**2 / (2 * j))) @ rotation
    return period


def maps(psi, complement, effects, petz):
    """Real map on v=Q(x+iy), where delta rho=(1-eps)(|v><psi|+h.c.)."""
    d = len(psi)
    ep = effects @ psi
    z = np.einsum("di,od->oi", complement.conj(), ep).conj()
    response = 2 * (1 - EPS) * np.concatenate((z.real, -z.imag), axis=1)
    if not petz:
        return response
    sqrt_rho = np.sqrt(EPS / d) * np.eye(d) + (
        np.sqrt(1 - EPS + EPS / d) - np.sqrt(EPS / d)
    ) * np.outer(psi, psi.conj())
    recovered = sqrt_rho @ effects @ sqrt_rho
    q = np.einsum("i,oi->o", psi.conj(), ep).real * (1 - EPS) + EPS / d * np.trace(effects, axis1=1, axis2=2).real
    assert q.min() > 0
    flat = recovered.reshape(len(effects), -1)
    gram = (flat.conj() @ flat.T).real
    eigen, vectors = np.linalg.eigh((gram + gram.T) / 2)
    assert eigen.min() > -1e-12
    root = (vectors * np.sqrt(np.maximum(eigen, 0))) @ vectors.T
    return root @ (response / q[:, None])


def self_check():
    a = np.array([[1., 0.]])
    assert optimum(a, np.array([[0., 1.]]))["status"] == "infinite"
    assert abs(optimum(a, 2 * a)["gain"] - 2) < 1e-12
    rng = np.random.default_rng(42)
    d = 4
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    Q = np.linalg.qr(np.column_stack((psi, np.eye(d))))[0][:, 1:]
    x = rng.normal(size=2 * (d - 1))
    v = Q @ (x[:d-1] + 1j * x[d-1:])
    drho = (1-EPS) * (np.outer(v, psi.conj()) + np.outer(psi, v.conj()))
    A = 1j * (np.outer(v, psi.conj()) - np.outer(psi, v.conj()))
    rho = (1-EPS)*np.outer(psi, psi.conj()) + EPS*np.eye(d)/d
    assert np.allclose(drho, -1j*(A@rho-rho@A))
    effects = np.array([np.diag(np.eye(d)[i]) for i in range(d)])
    assert np.allclose(maps(psi, Q, effects, False) @ x, np.diag(drho).real)
    B = rng.normal(size=(4, d, d)) + 1j*rng.normal(size=(4, d, d))
    W = B @ B.conj().transpose(0, 2, 1)
    values, vectors = np.linalg.eigh(W.sum(axis=0))
    inv = (vectors / np.sqrt(values)) @ vectors.conj().T
    povm = inv @ W @ inv
    values, vectors = np.linalg.eigh(rho)
    sqrt_rho = (vectors * np.sqrt(values)) @ vectors.conj().T
    q = np.trace(povm @ rho, axis1=1, axis2=2).real
    dp = np.trace(povm @ drho, axis1=1, axis2=2).real
    recovered = np.einsum("i,ijk->jk", dp/q, sqrt_rho @ povm @ sqrt_rho)
    assert np.allclose(np.linalg.norm(maps(psi, Q, povm, True) @ x),
                       np.linalg.norm(recovered), rtol=1e-10, atol=1e-12)
    assert abs(optimum(maps(psi, Q, effects, True), maps(psi, Q, effects, True))["gain"] - 1) < 1e-9


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="New output JSON path; existing files are never overwritten")
    args = parser.parse_args()
    self_check()
    print("Self-checks passed")
    if args.output is not None and args.output.exists():
        raise FileExistsError(f"Refusing to overwrite {args.output}")
    all_results = []
    # Separate seeds and measurement conventions follow the corresponding scripts.
    for kind, seed in (("probability", 23), ("petz", 123)):
        rng = np.random.default_rng(seed)
        for model in ("fermion", "SYK", "kicked_top"):
            L, particles, N, substeps, steps = 6, 3, 6, 2, 2
            d = {"fermion": comb(L, particles), "SYK": 2**(N//2), "kicked_top": 8}[model]
            psi = rng.normal(size=d) + 1j*rng.normal(size=d)
            psi /= np.linalg.norm(psi)
            Q = np.linalg.qr(np.column_stack((psi, np.eye(d))))[0][:, 1:]
            assert np.linalg.norm(Q.conj().T @ psi) < 1e-12
            rho = (1-EPS)*np.outer(psi, psi.conj()) + EPS*np.eye(d)/d
            assert abs(np.trace(rho)-1) < 1e-12 and np.linalg.eigvalsh(rho).min() > 0
            if kind == "probability":
                effects = np.array([np.diag(np.eye(d)[i]) for i in range(d)])
            else:
                B = rng.normal(size=(4,d,d)) + 1j*rng.normal(size=(4,d,d))
                W = B @ B.conj().transpose(0,2,1)
                vals, vecs = np.linalg.eigh(W.sum(axis=0))
                inv = (vecs / np.sqrt(vals)) @ vecs.conj().T
                effects = inv @ W @ inv
                assert np.linalg.norm(effects.sum(axis=0)-np.eye(d)) < 1e-11
                assert np.linalg.eigvalsh(effects).min() > -1e-12
            if model == "fermion":
                dynamics = {str(c): [expm(-1j*fermion(L, particles, c)*0.1)] for c in (0, 0.96)}
            elif model == "SYK":
                H = syk(N, rng)
                assert np.linalg.norm(H-H.conj().T) < 1e-12
                dynamics = {"SYK": [expm(-1j*H*0.1)]}
            else:
                dynamics = {str(k): top(k, substeps) for k in (0.5, 2.5, 4, 5)}
            first = maps(psi, Q, effects, kind == "petz")
            for name, period in dynamics.items():
                assert all(np.linalg.norm(U.conj().T@U-np.eye(d)) < 1e-11 for U in period)
                current_psi, current_Q = psi.copy(), Q.copy()
                count = steps * substeps if model == "kicked_top" else steps
                dt = 1/substeps if model == "kicked_top" else 0.1
                for i in range(1, count+1):
                    U = period[(i-1) % len(period)]
                    current_psi, current_Q = U @ current_psi, U @ current_Q
                    result = optimum(first, maps(current_psi, current_Q, effects, kind == "petz"))
                    result.update(kind=kind, model=model, parameter=name, time=i*dt, dimension=d)
                    if "gain" in result:
                        result["rate"] = float(np.log(result["gain"]) / (i*dt)) if result["gain"] > 0 else "-Infinity"
                    elif result["status"] == "infinite":
                        result["rate"] = "Infinity"
                    all_results.append(result)
    metadata = {"status": "provisional pilot", "command": subprocess.list2cmdline(sys.orig_argv),
                "seeds": {"probability": 23, "petz": 123}, "runs": 1,
                "tolerance_relative_rank_and_leak": TOL, "epsilon": EPS,
                "parameters": {"L": 6, "particles": 3, "N": 6, "j": 3.5, "p": "pi/2",
                               "steps": 2, "top_substeps": 2, "dt_other": 0.1,
                               "fermion_couplings": [0, 0.96], "k": [0.5, 2.5, 4, 5]},
                "source_defaults": {"probability": {"L": 10, "particles": 4, "N": 12, "steps": 10, "top_substeps": 10, "readout": "computational-basis PVM"},
                                    "petz": {"L": 8, "particles": 4, "N": 10, "steps": 70, "top_substeps": 10, "readout": "random four-outcome POVM with Petz recovery"}},
                "deviations": "Pilot dimensions and time grid reduced; generators optimized instead of sampled. Random draw order differs from originals. No entropy/QR frame plots. Probability single-direction rate equals original QR telescoping ratio.",
                "interpretation": "Infinite if numerical initial-kernel leakage exceeds relative tolerance; finite only to tolerance, not an exact proof. Each time optimized independently over all commutator tangents.",
                "python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    if args.output is not None:
        output = args.output
        f = output.open("x", encoding="utf-8")
    else:
        index = 1
        while True:
            output = Path(f"Mateo/optimized_readout_pilot_results_{index}.json")
            try:
                f = output.open("x", encoding="utf-8")
                break
            except FileExistsError:
                index += 1
    metadata["output"] = str(output)
    with f:
        json.dump({"metadata": metadata, "results": all_results}, f, indent=2, allow_nan=False)
    for kind in ("probability", "petz"):
        for model in ("fermion", "SYK", "kicked_top"):
            rows = [r for r in all_results if r["kind"] == kind and r["model"] == model]
            print(kind, model, "counts", {s: sum(r["status"] == s for r in rows) for s in set(r["status"] for r in rows)},
                  "min kernel leakage", min(r["kernel_leak_relative"] for r in rows))
    print("Saved", output)


if __name__ == "__main__":
    main()
