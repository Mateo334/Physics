"""Pure kicked-top preparation tangents and matched six-effect readout pilot."""
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm

OUT = Path("calculations/results/pure_readout_tangent_pilot_20261201.json")
SEED, EPS, TOL, STEPS = 20261201, 1e-6, 2e-7, 12


def classical(x, tangent, k):
    rot = np.array([[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]])
    v, dv = rot @ x, rot @ tangent
    c, s = np.cos(k * v[2]), np.sin(k * v[2])
    twist = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    y = twist @ v
    dy = twist @ dv + np.outer(np.array([-y[1], y[0], 0.]), k * dv[2])
    return y, dy


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    rng = np.random.default_rng(SEED)
    theta, phi = np.arccos(rng.uniform(-.7, .7)), rng.uniform(0, 2*np.pi)
    axes = np.vstack((np.eye(3), -np.eye(3)))
    x0 = np.array([np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)])
    dx0 = np.column_stack(([np.cos(theta)*np.cos(phi), np.cos(theta)*np.sin(phi), -np.sin(theta)],
                           [-np.sin(phi), np.cos(phi), 0.]))
    results, worst = {}, {"fd": 0., "qr": 0., "norm": 0., "trace_derivative": 0., "unitarity": 0.}
    for j in (10, 30, 80):
        m = np.arange(-j, j+1)
        plus = np.diag(np.sqrt(j*(j+1)-m[:-1]*(m[:-1]+1)), -1)
        jy = (plus-plus.T)/(2j)
        jx = (plus+plus.T)/2
        jz = np.diag(m)
        spin = np.array([jx, jy, jz])
        effects = (np.eye(2*j+1)[None, :, :] + np.einsum("ak,kij->aij", axes, spin)/j)/6
        assert np.linalg.norm(effects.sum(axis=0)-np.eye(2*j+1)) < TOL
        assert min(np.linalg.eigvalsh(e).min() for e in effects) > -TOL
        north = np.eye(2*j+1)[:, -1]

        def state(th, ph):
            return np.exp(-1j*ph*m)*(expm(-1j*th*jy) @ north)

        psi = state(theta, phi)
        tang = np.column_stack((-1j*np.exp(-1j*phi*m)*(jy @ (np.exp(1j*phi*m)*psi)),
                                -1j*(m-j*np.cos(theta))*psi/np.sin(theta)))
        # The phi tangent removes an irrelevant phase; its coordinate is arc length.
        shifts = [(EPS, 0), (0, EPS/np.sin(theta))]
        for k in (0, 6):
            u = np.exp(-1j*k*m*m/(2*j))[:, None] * expm(-1j*np.pi*jy/2)
            worst["unitarity"] = max(worst["unitarity"], float(np.linalg.norm(u.conj().T@u-np.eye(2*j+1))))
            states = [state(theta+a, phi+b) for a,b in shifts] + [state(theta-a, phi-b) for a,b in shifts]
            p, t, x, dx = psi.copy(), tang.copy(), x0.copy(), dx0.copy()
            record, product, prev_r = [], np.eye(2), None
            for n in range(STEPS+1):
                probs = np.einsum("i,aij,j->a", p.conj(), effects, p).real
                jac = 2*np.einsum("i,aij,jb->ab", p.conj(), effects, t).real
                cjac = axes @ dx / 6
                cp = (1 + axes @ x)/6
                fd = np.column_stack([(np.einsum("i,aij,j->a", states[a].conj(), effects, states[a]).real -
                                       np.einsum("i,aij,j->a", states[a+2].conj(), effects, states[a+2]).real)/(2*EPS)
                                      for a in range(2)])
                worst["fd"] = max(worst["fd"], float(np.max(abs(fd-jac))))
                worst["norm"] = max(worst["norm"], float(abs(np.vdot(p,p)-1)), float(abs(probs.sum()-1)))
                worst["trace_derivative"] = max(worst["trace_derivative"], float(np.max(abs(jac.sum(axis=0)))))
                assert probs.min() >= -TOL and cp.min() >= -TOL
                if n == 0:
                    _, r0 = np.linalg.qr(jac)
                    _, cr0 = np.linalg.qr(cjac)
                    assert np.linalg.cond(r0) < 1e8
                _, r = np.linalg.qr(jac)
                if n:
                    product = (r @ np.linalg.inv(prev_r)) @ product
                direct = r @ np.linalg.inv(r0)
                worst["qr"] = max(worst["qr"], float(np.linalg.norm(product-direct)))
                qs = np.linalg.svd(jac @ np.linalg.inv(r0), compute_uv=False)
                cs = np.linalg.svd(cjac @ np.linalg.inv(cr0), compute_uv=False)
                record.append({"n": n, "quantum_sv": qs.tolist(), "classical_sv": cs.tolist(),
                               "quantum_rank": int(np.linalg.matrix_rank(jac, tol=1e-10)),
                               "classical_rank": int(np.linalg.matrix_rank(cjac, tol=1e-10)),
                               "probability_mismatch_l2": float(np.linalg.norm(probs-cp))})
                prev_r = r
                p, t = u @ p, u @ t
                states = [u @ z for z in states]
                x, dx = classical(x, dx, k)
            results[f"j{j}_k{k}"] = record
        # One fixed Jz PVM detects only one tangent direction at t=0.
        blind_jac = 2*(psi.conj()[:, None]*tang).real
        assert np.linalg.matrix_rank(blind_jac, tol=1e-10) == 1
    assert max(worst.values()) < TOL, worst
    data = {"status": "provisional finite-time pilot, not asymptotic",
            "command": "python calculations/code/pure_readout_tangent_pilot_20261201.py",
            "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
            "parameters": {"seed": SEED, "theta": theta, "phi": phi, "j": [10,30,80],
                           "k": [0,6], "steps": STEPS, "fd_epsilon": EPS, "check_tolerance": TOL,
                           "rank_absolute_tolerance": 1e-10},
            "method": "Six fixed effects (I +/- J_a/j)/6, with calibrated classical response (1 +/- x_a)/6. Initial tangent coordinates theta and sin(theta)*phi. J_n is 6x2 probability Jacobian; initial thin QR J_0=Q_0 R_0. Singular values of J_n R_0^-1; QR transport R_n R_(n-1)^-1 telescopes. Identical construction for classical map. Single uninterrupted unitary evolution; finite differences propagate independently.",
            "checks": worst, "blind_control_initial_jz_pvm_rank": 1, "results": results,
            "limitations": "One seeded coherent state, one smooth six-outcome detector, no ensemble, no scaling or asymptotic claim. Classical k=6 is a chaotic-regime parameter, not proof this orbit is chaotic. QR transitions require full rank; Jz PVM counterexample fails at initialization."}
    OUT.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps({"parameters": data["parameters"], "checks": worst,
                      "selected": {key: [v[n] for n in (1,3,6,12)] for key,v in results.items()}}, indent=2))


if __name__ == "__main__":
    main()
