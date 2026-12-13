"""Matched finite-time detector ensemble; see output metadata for protocol."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from fermion_readout_pilot_20261204 import hamiltonian

OUT = Path("calculations/results/fermion_readout_ensemble_20261204")
SEED, BSEED, NS, ND, D, TOL = 20261205, 20261206, 100, 3, 20, 1e-9
TIMES, DTS = (1, 4, 8), (0.2, 0.1)


def main():
    paths = [OUT.with_suffix(".npz"), OUT.with_suffix(".json")]
    if any(p.exists() for p in paths):
        raise FileExistsError(paths)
    rng = np.random.default_rng(SEED)
    def gaussian(*shape):
        return (rng.normal(size=shape) + 1j*rng.normal(size=shape))/np.sqrt(2)
    def basis():
        q, r = np.linalg.qr(gaussian(D, D))
        return q * (np.diag(r)/np.abs(np.diag(r))).conj()
    eye = np.eye(D)
    psi = gaussian(NS, D)
    psi /= np.linalg.norm(psi, axis=1)[:, None]
    project = psi[:, :, None] * psi[:, None, :].conj()
    rho0 = .7*project + .3*eye/D
    root0 = np.sqrt(.3/D)*eye + (np.sqrt(.7+.3/D)-np.sqrt(.3/D))*project
    a = gaussian(NS, D, D)
    a = (a+a.conj().transpose(0, 2, 1))/2
    x0 = -1j*(a@rho0-rho0@a)
    x0 /= np.linalg.norm(x0, axis=(1, 2))[:, None, None]
    families = ("projective", "coarse_projective", "wishart", "weak", "pinching")
    detectors = {}
    checks = dict(completeness=0., min_effect=1., basis_unitarity=0.,
                  hermiticity=0., rho_trace=0., rho_min=1., min_probability=1.,
                  fixes_rho=0., trace_preservation=0., pinching_idempotence=0.,
                  scalar_telescope=0., scalar_dt=0., feedback_trace=0.,
                  feedback_hermiticity=0., repair_relative=0.,
                  trace_norm_violation=0., pinching_gain_violation=0.)
    for j in range(ND):
        q = basis()
        checks["basis_unitarity"] = max(checks["basis_unitarity"], float(np.linalg.norm(q.conj().T@q-eye)))
        p = np.einsum("ia,ja->aij", q, q.conj())
        raw = gaussian(5, D, D)
        w = raw @ raw.conj().transpose(0, 2, 1)
        ev, v = np.linalg.eigh(w.sum(axis=0))
        ir = (v * (1/np.sqrt(ev)))@v.conj().T
        effects = {"projective": p, "coarse_projective": p.reshape(5, 4, D, D).sum(axis=1),
                   "wishart": ir@w@ir, "weak": .8*eye[None, :, :]/D+.2*p,
                   "pinching": p}
        for family, e in effects.items():
            detectors[family, j] = e
            checks["completeness"] = max(checks["completeness"], float(np.linalg.norm(e.sum(axis=0)-eye)))
            checks["min_effect"] = min(checks["min_effect"], float(np.linalg.eigvalsh(e).min()))
    # axes: family, draw, model(identity, 0, .96), interval, state, time, mode
    rates = np.empty((len(families), ND, 3, 2, NS, 3, 2))
    initial = np.empty((len(families), ND, NS))
    hs = [np.zeros((D, D)), hamiltonian(0.), hamiltonian(.96)]
    for h in hs:
        checks["hermiticity"] = max(checks["hermiticity"], float(np.linalg.norm(h-h.conj().T)))
    for fi, family in enumerate(families):
        for draw in range(ND):
            effects = detectors[family, draw]
            def read(rho, root, x):
                dx = np.einsum("aij,sji->sa", effects, x, optimize=True).real
                if family == "pinching":
                    return np.einsum("sa,aij->sij", dx, effects, optimize=True)
                p = np.einsum("aij,sji->sa", effects, rho, optimize=True).real
                checks["min_probability"] = min(checks["min_probability"], float(p.min()))
                prepared = root[:, None] @ effects[None] @ root[:, None]
                return np.einsum("sa,saij->sij", dx/p, prepared, optimize=True)
            first = read(rho0, root0, x0)
            ini = np.linalg.norm(first, axis=(1, 2))
            assert ini.min() > 1e-12
            initial[fi, draw] = ini
            if family != "pinching":
                checks["fixes_rho"] = max(checks["fixes_rho"], float(np.max(np.linalg.norm(read(rho0, root0, rho0)-rho0, axis=(1, 2)))))
            else:
                checks["pinching_idempotence"] = max(checks["pinching_idempotence"], float(np.max(np.linalg.norm(read(rho0, root0, first)-first, axis=(1, 2)))))
            checks["trace_preservation"] = max(checks["trace_preservation"], float(np.max(np.abs(np.trace(first, axis1=1, axis2=2)-np.trace(x0, axis1=1, axis2=2)))))
            for mi, h in enumerate(hs):
                ev, v = np.linalg.eigh(h)
                for di, dt in enumerate(DTS):
                    u = (v*np.exp(-1j*ev*dt))@v.conj().T
                    ud = u.conj().T
                    rho, root = rho0.copy(), root0.copy()
                    scalar = x0/ini[:, None, None]
                    feedback = scalar.copy()
                    logs = np.zeros((NS, 2))
                    for k in range(1, round(8/dt)+1):
                        rho, root = u@rho@ud, u@root@ud
                        scalar, feedback = u@scalar@ud, u@feedback@ud
                        scalar_gain = np.linalg.norm(read(rho, root, scalar), axis=(1, 2))
                        scalar /= scalar_gain[:, None, None]
                        y = read(rho, root, feedback)
                        repaired = (y+y.conj().transpose(0, 2, 1))/2
                        repaired -= np.trace(repaired, axis1=1, axis2=2).real[:, None, None]*rho
                        gain = np.linalg.norm(repaired, axis=(1, 2))
                        assert np.isfinite(gain).all() and gain.min() > 1e-14
                        checks["repair_relative"] = max(checks["repair_relative"], float(np.max(np.linalg.norm(repaired-y, axis=(1, 2))/gain)))
                        if family == "pinching" and k > 1:
                            checks["pinching_gain_violation"] = max(checks["pinching_gain_violation"], float(gain.max()-1))
                        if k in (1, round(4/dt), round(8/dt)):
                            before = np.abs(np.linalg.eigvalsh(feedback)).sum(axis=1)
                            after = np.abs(np.linalg.eigvalsh(repaired)).sum(axis=1)
                            checks["trace_norm_violation"] = max(checks["trace_norm_violation"], float(np.max(after-before)))
                        feedback = repaired/gain[:, None, None]
                        logs += np.stack((np.log(scalar_gain), np.log(gain)), axis=1)
                        if k in [round(t/dt) for t in TIMES]:
                            ti = [round(t/dt) for t in TIMES].index(k)
                            rates[fi, draw, mi, di, :, ti, :] = logs/(k*dt)
                            ut = (v*np.exp(-1j*ev*k*dt))@v.conj().T
                            direct = ut@x0@ut.conj().T
                            endpoint = np.log(np.linalg.norm(read(rho, root, direct), axis=(1, 2))/ini)
                            checks["scalar_telescope"] = max(checks["scalar_telescope"], float(np.max(np.abs(endpoint-logs[:, 0]))))
                            checks["rho_trace"] = max(checks["rho_trace"], float(np.max(np.abs(np.trace(rho, axis1=1, axis2=2)-1))))
                            checks["rho_min"] = min(checks["rho_min"], float(np.linalg.eigvalsh(rho).min()))
                            checks["feedback_trace"] = max(checks["feedback_trace"], float(np.max(np.abs(np.trace(feedback, axis1=1, axis2=2)))))
                            checks["feedback_hermiticity"] = max(checks["feedback_hermiticity"], float(np.max(np.linalg.norm(feedback-feedback.conj().transpose(0, 2, 1), axis=(1, 2)))))
            print(f"completed {family} draw {draw+1}/{ND}", flush=True)
    checks["scalar_dt"] = float(np.max(np.abs(rates[:, :, :, 0, :, :, 0]-rates[:, :, :, 1, :, :, 0])))
    assert checks["min_effect"] > -TOL and checks["rho_min"] > 0 and checks["min_probability"] > 0
    assert max(v for k, v in checks.items() if k not in ("min_effect", "rho_min", "min_probability")) < TOL, checks
    # Predefined: all rate distributions and matched contrasts, two-way bootstrap states and draws.
    brng = np.random.default_rng(BSEED)
    si = brng.integers(NS, size=(1000, NS))
    dj = brng.integers(ND, size=(1000, ND))
    def summary(a):
        boot = np.array([a[dj[b]][:, si[b]].mean() for b in range(1000)])
        conditional = np.array([a[:, si[b]].mean() for b in range(1000)])
        return {"mean": float(a.mean()), "median": float(np.median(a)),
                "q05_q95": np.quantile(a, [.05, .95]).tolist(),
                "conditional_state_bootstrap_95": np.quantile(conditional, [.025, .975]).tolist(),
                "exploratory_crossed_bootstrap_95": np.quantile(boot, [.025, .975]).tolist(),
                "per_detector_mean": a.mean(axis=1).tolist(),
                "per_detector_mean_range": [float(a.mean(axis=1).min()), float(a.mean(axis=1).max())],
                "fraction_positive": float(np.mean(a > 0))}
    summaries = {}
    for fi, family in enumerate(families):
        summaries[family] = {}
        for di, dt in enumerate(DTS):
            for ti, t in enumerate(TIMES):
                for mode in range(2):
                    key = f"dt={dt},T={t},mode={('scalar','feedback')[mode]}"
                    a = rates[fi, :, :, di, :, ti, mode]
                    summaries[family][key] = {
                        "identity": summary(a[:, 0]), "nnn0": summary(a[:, 1]),
                        "nnn096": summary(a[:, 2]), "nnn096_minus_nnn0": summary(a[:, 2]-a[:, 1]),
                        "nnn0_minus_identity": summary(a[:, 1]-a[:, 0]),
                        "nnn096_minus_identity": summary(a[:, 2]-a[:, 0])}
    np.savez_compressed(paths[0], rates=rates, initial_visibility=initial)
    data = {"status": "provisional finite-size finite-time ensemble; not an asymptotic or chaos test",
            "command": "python calculations/code/fermion_readout_ensemble_20261204.py",
            "sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "pilot_sha256": hashlib.sha256(Path("calculations/code/fermion_readout_pilot_20261204.py").read_bytes()).hexdigest(),
            "versions": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
            "parameters": {"seed": SEED, "bootstrap_seed": BSEED, "bootstrap_replicates": 1000,
                           "L": 6, "N": 3, "d": D, "states": NS, "draws_per_family": ND,
                           "times": TIMES, "intervals": DTS, "tolerance": TOL,
                           "models": ["identity", "t=V=1,tprime=Vprime=0", "t=V=1,tprime=Vprime=.96"]},
            "definitions": "Predeclared primary: T=8, dt=.2, all five families and both modes, matched .96 minus 0 and each minus identity; no family selection. T=1,4 and dt=.1 are secondary. Matched states and tangents as pilot. Five detector families: 20 rank-one projectors; five rank-4 coarse projectors from same basis; five normalized complex Gaussian Wishart effects; 20 weak effects .8I/20+.2P; rank-one pinching in the same projective bases. Three independent draws. Reconstruction uses pilot state-dependent CPTP map; pinching uses sum PXP. Scalar and feedback protocols and initial normalization as pilot. Identity control has H=0. Matched contrasts subtract within state and draw. Distributions pool state-draw pairs, not independent samples. Primary CI resamples states jointly across draws conditional on these detectors. Exploratory crossed bootstrap resamples states and detector draws, unreliable with three detectors.",
            "initial_visibility_ranges": {f: [float(initial[i].min()), float(initial[i].max())] for i, f in enumerate(families)},
            "exclusions": 0,
            "absolute_scalar_endpoint_ranges_T8": {f: [float((initial[i, :, None, :, None] * np.exp(rates[i, :, :, :, :, 2, 0].transpose(0, 1, 3, 2)*8)).min()),
                                                        float((initial[i, :, None, :, None] * np.exp(rates[i, :, :, :, :, 2, 0].transpose(0, 1, 3, 2)*8)).max())] for i, f in enumerate(families)},
            "array_axes": ["family", "draw", "model", "interval", "state", "time", "mode"],
            "families": families, "modes": ["scalar", "feedback"],
            "checks": checks, "summaries": summaries,
            "limitations": "Three detector draws per family: detector-bootstrap uncertainty is poorly resolved. Fixed d=20 and pure-plus-white-noise ensemble; no thermodynamic or chaos inference. Intervention interval changes protocol. Trace-norm contractivity checked at selected steps, not all. Unnormalized scalar telescope checked independently at all reported times. Numerical Hermitization and trace subtraction repair each feedback step; maximal relative size reported. Initial visibility array included. Within-draw state results correlated; crossed bootstrap respects shared draws and states but is approximate."}
    paths[1].write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(json.dumps(checks), flush=True)


if __name__ == "__main__":
    main()
