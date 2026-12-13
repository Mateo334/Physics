"""Small fixed-particle fermion pilot; output is provisional, not a chaos test."""
import hashlib
import itertools
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import expm

OUT = Path("calculations/results/fermion_readout_pilot_20261204.json")
SEED = 20261204
L, N, M, STATES = 6, 3, 5, 4
END, DTS, TOL = 8.0, (0.2, 0.1), 1e-9


def hamiltonian(nnn, particles=N):
    basis = [sum(1 << i for i in occ) for occ in itertools.combinations(range(L), particles)]
    index = {x: j for j, x in enumerate(basis)}
    h = np.zeros((len(basis), len(basis)), complex)
    for col, b in enumerate(basis):
        for r, coupling in ((1, 1.0), (2, nnn)):
            for i in range(L-r):
                j = i+r
                h[col, col] += coupling * ((b >> i) & 1) * ((b >> j) & 1)
                if ((b >> i) & 1) != ((b >> j) & 1):
                    between = (b >> (i+1)) & ((1 << (r-1))-1)
                    h[index[b ^ (1 << i) ^ (1 << j)], col] -= coupling * (-1)**between.bit_count()
    return h


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    rng = np.random.default_rng(SEED)
    d = int(scipy.special.comb(L, N, exact=True))
    eye = np.eye(d)
    def gaussian(*shape):
        return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/np.sqrt(2)
    raw = gaussian(M, d, d)
    weights = raw @ raw.conj().transpose(0, 2, 1)
    ev, vec = np.linalg.eigh(weights.sum(axis=0))
    invroot = (vec * (1/np.sqrt(ev))) @ vec.conj().T
    effects = invroot @ weights @ invroot
    basis, r = np.linalg.qr(gaussian(d, d))
    basis *= np.exp(-1j*np.angle(np.diag(r)))[None, :]
    checks = {"povm_completeness": float(np.linalg.norm(effects.sum(axis=0)-eye)),
              "povm_min_eigenvalue": float(min(np.linalg.eigvalsh(e).min() for e in effects)),
              "basis_unitarity": float(np.linalg.norm(basis.conj().T@basis-eye)),
              "hamiltonian_hermiticity": 0., "trace": 0., "density_min_eigenvalue": 1.,
              "tangent_trace": 0., "tangent_hermiticity": 0., "scalar_readout_error": 0.,
              "scalar_log_error": 0., "physical_norm_drift": 0.,
              "feedback_normalization": 0., "derivative_error": 0.,
              "pinch_idempotence": 0., "min_probability": 1., "dt_scalar_error": 0.,
              "reconstruction_fixes_rho": 0., "reconstruction_trace_preservation": 0.,
              "feedback_trace_norm_violation": 0., "pinch_gain_violation": 0.,
              "identity_feedback_violation": 0., "repair_relative_size": 0.}
    checks["one_particle_toy_spectrum"] = float(np.max(np.abs(
        np.linalg.eigvalsh(hamiltonian(0., 1)) -
        np.sort([-2*np.cos(np.pi*k/(L+1)) for k in range(1, L+1)]))))
    assert checks["povm_completeness"] < TOL and checks["povm_min_eigenvalue"] >= -TOL
    assert checks["basis_unitarity"] < TOL
    inputs = []
    for _ in range(STATES):
        psi = gaussian(d)
        psi /= np.linalg.norm(psi)
        rho = .7*np.outer(psi, psi.conj()) + .3*eye/d
        root = np.sqrt(.3/d)*eye + (np.sqrt(.7+.3/d)-np.sqrt(.3/d))*np.outer(psi, psi.conj())
        a = gaussian(d, d)
        a = (a+a.conj().T)/2
        a /= np.linalg.norm(a)
        x = -1j*(a@rho-rho@a)
        x /= np.linalg.norm(x)
        inputs.append((rho, root, a, x))
    results = {}
    for nnn in (0., .96):
        h = hamiltonian(nnn)
        checks["hamiltonian_hermiticity"] = max(checks["hamiltonian_hermiticity"], float(np.linalg.norm(h-h.conj().T)))
        e, v = np.linalg.eigh(h)
        for dt in DTS:
            u = expm(-1j*h*dt)
            runs = []
            for rho0, root0, a, x0 in inputs:
                rho, root = rho0.copy(), root0.copy()
                scalar = {"reconstruction": x0.copy(), "pinching": x0.copy()}
                feedback = {"reconstruction": x0.copy(), "pinching": x0.copy()}
                logs = {kind: {mode: 0. for mode in ("scalar", "feedback")} for kind in scalar}
                initial = {}
                trajectory = []
                def maps(rho, root, x):
                    p = np.einsum("aij,ji->a", effects, rho).real
                    checks["min_probability"] = min(checks["min_probability"], float(p.min()))
                    dx = np.einsum("aij,ji->a", effects, x).real
                    rec = np.einsum("a,aij->ij", dx/p, root @ effects @ root)
                    b = basis.conj().T @ x @ basis
                    pin = (basis * np.diag(b)) @ basis.conj().T
                    return {"reconstruction": rec, "pinching": pin}
                first = maps(rho, root, x0)
                checks["reconstruction_fixes_rho"] = max(checks["reconstruction_fixes_rho"],
                    float(np.linalg.norm(maps(rho, root, rho)["reconstruction"]-rho)))
                checks["reconstruction_trace_preservation"] = max(checks["reconstruction_trace_preservation"],
                    float(abs(np.trace(first["reconstruction"])-np.trace(x0))))
                for kind in scalar:
                    initial[kind] = float(np.linalg.norm(first[kind]))
                    assert initial[kind] > 1e-12
                    scalar[kind] /= initial[kind]
                    feedback[kind] /= initial[kind]
                feedback_trace_start = {kind: float(np.abs(np.linalg.eigvalsh(feedback[kind])).sum()) for kind in scalar}
                identity_x = x0.copy()
                for _ in range(10):
                    identity_y = maps(rho, root, identity_x)["reconstruction"]
                    checks["identity_feedback_violation"] = max(checks["identity_feedback_violation"],
                        float(np.abs(np.linalg.eigvalsh(identity_y)).sum() -
                              np.abs(np.linalg.eigvalsh(identity_x)).sum()))
                    identity_x = identity_y
                checks["pinch_idempotence"] = max(checks["pinch_idempotence"],
                    float(np.linalg.norm(maps(rho, root, first["pinching"])["pinching"]-first["pinching"])))
                # The readout is the derivative of the specified fixed-reference reconstruction.
                eps = 1e-6
                up, um = expm(-1j*eps*a), expm(1j*eps*a)
                fd = (up@rho0@up.conj().T-um@rho0@um.conj().T)/(2*eps)
                xraw = -1j*(a@rho0-rho0@a)
                checks["derivative_error"] = max(checks["derivative_error"],
                    float(np.linalg.norm(maps(rho, root, fd)["reconstruction"]-
                                         maps(rho, root, xraw)["reconstruction"])))
                for k in range(1, round(END/dt)+1):
                    rho, root = u@rho@u.conj().T, u@root@u.conj().T
                    checks["trace"] = max(checks["trace"], float(abs(np.trace(rho)-1)))
                    checks["density_min_eigenvalue"] = min(checks["density_min_eigenvalue"],
                                                            float(np.linalg.eigvalsh(rho).min()))
                    ut = (v*np.exp(-1j*e*(k*dt)))@v.conj().T
                    direct = ut@x0@ut.conj().T
                    checks["physical_norm_drift"] = max(checks["physical_norm_drift"], float(abs(np.linalg.norm(direct)-1)))
                    direct_reads = maps(rho, root, direct)
                    for kind in scalar:
                        z = u@scalar[kind]@u.conj().T
                        gain = float(np.linalg.norm(maps(rho, root, z)[kind]))
                        assert gain > 1e-14 and np.isfinite(gain)
                        logs[kind]["scalar"] += np.log(gain)
                        scalar[kind] = z/gain
                        direct_gain = float(np.linalg.norm(direct_reads[kind]))
                        checks["scalar_log_error"] = max(checks["scalar_log_error"],
                            float(abs(logs[kind]["scalar"]-np.log(direct_gain/initial[kind]))))
                        checks["scalar_readout_error"] = max(checks["scalar_readout_error"],
                            float(abs(np.linalg.norm(maps(rho, root, scalar[kind])[kind])-1)))
                        z = u@feedback[kind]@u.conj().T
                        y = maps(rho, root, z)[kind]
                        # Roundoff in an exact traceless tangent otherwise grows under repeated normalization.
                        repaired = (y+y.conj().T)/2
                        repaired -= np.trace(repaired).real*rho
                        checks["repair_relative_size"] = max(checks["repair_relative_size"],
                            float(np.linalg.norm(repaired-y)/np.linalg.norm(y)))
                        y = repaired
                        gain = float(np.linalg.norm(y))
                        assert gain > 1e-14 and np.isfinite(gain)
                        if kind == "pinching" and k > 1:
                            checks["pinch_gain_violation"] = max(checks["pinch_gain_violation"], gain-1)
                        checks["feedback_trace_norm_violation"] = max(checks["feedback_trace_norm_violation"],
                            float(np.abs(np.linalg.eigvalsh(y)).sum() - np.abs(np.linalg.eigvalsh(z)).sum()))
                        logs[kind]["feedback"] += np.log(gain)
                        feedback[kind] = y/gain
                        checks["feedback_normalization"] = max(checks["feedback_normalization"], float(abs(np.linalg.norm(feedback[kind])-1)))
                        checks["tangent_trace"] = max(checks["tangent_trace"], float(abs(np.trace(feedback[kind]))))
                        checks["tangent_hermiticity"] = max(checks["tangent_hermiticity"], float(np.linalg.norm(feedback[kind]-feedback[kind].conj().T)))
                        assert logs[kind]["feedback"] <= np.log(feedback_trace_start[kind])+TOL
                    if k in (round(1/dt), round(4/dt), round(END/dt)):
                        trajectory.append({"time": k*dt, "rates": {kind: {mode: value/(k*dt) for mode, value in vals.items()} for kind, vals in logs.items()}})
                runs.append({"initial_readout": initial, "checkpoints": trajectory})
            results[f"nnn_{nnn}_dt_{dt}"] = runs
        for a1, a2 in zip(results[f"nnn_{nnn}_dt_0.2"], results[f"nnn_{nnn}_dt_0.1"]):
            for kind in scalar:
                z1 = a1["checkpoints"][-1]["rates"][kind]["scalar"]
                z2 = a2["checkpoints"][-1]["rates"][kind]["scalar"]
                checks["dt_scalar_error"] = max(checks["dt_scalar_error"], abs(z1-z2))
    assert checks["min_probability"] > 0 and checks["density_min_eigenvalue"] > 0
    assert max(value for key, value in checks.items() if key not in
               ("povm_min_eigenvalue", "density_min_eigenvalue", "min_probability")) < TOL, checks
    data = {"status": "provisional finite-size pilot; no chaos or asymptotic inference",
            "command": "python calculations/code/fermion_readout_pilot_20261204.py",
            "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
            "parameters": {"seed": SEED, "L": L, "N": N, "dimension": d, "states": STATES,
                           "effects": M, "t": 1, "V": 1, "t_prime_and_V_prime": [0, .96],
                           "time": END, "dt": DTS, "tolerance": TOL},
            "definitions": "Full-rank rho=.7|psi><psi|+.3I/d; X=-i[A,rho], HS normalized. Fixed matched complex Gaussian Wishart-normalized POVM and independent Haar-QR complete rank-one pinching basis. At each step X evolves by U X U†; scalar variant divides X by HS norm of its readout; feedback variant replaces X by the readout divided by its HS norm. Log gains divided by total time. rho and sqrt(rho) evolve unitarily regardless of feedback. Initial X divided by its initial readout norm. Feedback is an intervention, not uninterrupted closed-system response; time-step refinement changes intervention frequency.",
            "checks": checks, "results": results,
            "limitations": "L=6,N=3, four states and one POVM/basis; no symmetry-sector statistics or thermodynamic-limit claim. NNN fermion hopping carries Jordan-Wigner parity (-1) for an occupied intermediate site. Feedback dt comparison changes the protocol, not merely numerical precision. Finite-time scalar endpoint rates telescope and can be visibility dominated. FD tests fixed-reference readout and preparation tangent, not derivative of a rho-dependent map with rho varied. Reconstruction is trace-preserving measure-and-prepare and fixes rho; its feedback may transiently expand HS norm, but trace-norm contraction bounds cumulative gain. Pinching HS gains after the first normalization cannot exceed one. The first uncorrected run failed: normalization amplified tiny trace drift to 1.56; repaired feedback by Hermitizing and subtracting Tr(y) rho before normalization, with maximum relative correction recorded."}
    OUT.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps({"checks": checks, "final_rates": {key: [r["checkpoints"][-1]["rates"] for r in runs] for key, runs in results.items()}}, indent=2))


if __name__ == "__main__":
    main()
