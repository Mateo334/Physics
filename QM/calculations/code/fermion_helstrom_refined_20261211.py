"""Refine finite-pool Helstrom crossings and optimize earlier pure-orbit rates."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import hashlib
import itertools
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize
from fermion_ic_readout_20261211 import basis, gaussian
from fermion_sparse_staged_20261204 import hamiltonian

D, LEVEL, MARGIN, TOL = 20, .5, 1e-8, 1e-9
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_helstrom_refined_20261211"


def main():
    OUT.mkdir(exist_ok=False)
    raw = gaussian(np.random.default_rng(20261211), (800, D))
    ev, q = np.linalg.eigh(raw.T@raw.conj())
    vec = raw@((q/np.sqrt(ev))@q.conj().T).T
    effects = np.einsum("ai,aj->aij", vec, vec.conj())
    full = np.einsum("aij,kji->ak", effects, basis(D), optimize=True).real
    sv = np.linalg.svd(full, compute_uv=False)
    old = json.loads((ROOT/"results"/"fermion_ic_readout_20261211"/"summary.json").read_text())
    prior = json.loads((ROOT/"results"/"fermion_helstrom_ic_opt_20261211"/"summary.json").read_text())
    index = list(itertools.combinations(range(6), 3)).index((0, 1, 2))
    psi = np.eye(D, dtype=complex)[:, index]
    vectors = np.eye(D, dtype=complex)[:, [j for j in range(D) if j != index]]
    tangent = []
    for j in range(19):
        for w in (vectors[:, j], 1j*vectors[:, j]):
            tangent.append((np.outer(w, psi.conj())+np.outer(psi, w.conj()))/np.sqrt(2))
    tangent = np.array(tangent)
    specs = {n: np.linalg.eigh(hamiltonian(6, 3, v).toarray())
             for n, v in (("0", 0), ("0.96", .96))}

    def matrix(spec, t):
        energy, q = spec
        U = (q*np.exp(-1j*energy*t))@q.conj().T
        alpha = vec.conj()@(U@psi)
        beta = vec.conj()@(U@vectors)
        z = np.sqrt(2)*alpha.conj()[:, None]*beta
        return np.stack((z.real, -z.imag), axis=2).reshape(800, 38)

    a0 = matrix(specs["0"], 0)
    _, s, vh = np.linalg.svd(a0, full_matrices=False)
    whiten = vh.T/s
    assert s[-1] > 1e-12
    checks = dict(completeness=float(np.linalg.norm(effects.sum(axis=0)-np.eye(D))),
                  min_effect_eigenvalue=float(np.linalg.eigvalsh(effects).min()),
                  detector_spectrum_replay=float(np.max(np.abs(sv-old["singular_values"]))),
                  tangent_orthonormality=float(np.linalg.norm(np.einsum("kij,lji->kl", tangent, tangent)-np.eye(38))),
                  whitening=float(np.linalg.norm((a0@whiten).T@(a0@whiten)-np.eye(38))),
                  initial_state_trace=float(abs(np.vdot(psi, psi)-1)),
                  initial_state_min_eigenvalue=float(np.linalg.eigvalsh(np.outer(psi, psi.conj())).min()),
                  direct_readout=0., unitary=0., tangent_hs=0., trace_norm_identity=0.,
                  physical_finite_difference=0., generalized_eigen=0., h0_rate=0., ic_bound_violation=0.)
    assert checks["min_effect_eigenvalue"] > -TOL and checks["initial_state_min_eigenvalue"] > -TOL
    assert max(checks[k] for k in ("completeness", "detector_spectrum_replay", "tangent_orthonormality", "whitening")) < TOL
    assert sv[-1] > 0

    candidates, crossing_data = {}, {}
    scan_times = np.arange(1001)*.0001
    for name, spec in specs.items():
        # Reproduce original pool in horizon order: .1, .2, ..., 20.
        xs = []
        for T in np.arange(1, 201)*.1:
            _, _, vh = np.linalg.svd(matrix(spec, T)@whiten, full_matrices=False)
            x = whiten@vh[0]
            xs.append(x/np.linalg.norm(x))
        xs = np.array(xs).T
        candidates[name] = xs
        starts = np.sum(np.abs(a0@xs), axis=0)/np.sqrt(2)
        eligible = starts < LEVEL-MARGIN
        previous = starts.copy()
        brackets = [None]*200
        for i in range(1, len(scan_times)):
            current = np.sum(np.abs(matrix(spec, scan_times[i])@xs), axis=0)/np.sqrt(2)
            ids = np.flatnonzero(eligible & (previous < LEVEL) & (current >= LEVEL))
            for j in ids:
                brackets[j] = (float(scan_times[i-1]), float(scan_times[i]))
                eligible[j] = False
            previous = current
        def visibility(t, x):
            return float(np.sum(np.abs(matrix(spec, t)@x))/np.sqrt(2))
        roots = [None if interval is None else float(brentq(
            lambda t: visibility(t, xs[:, j])-LEVEL, *interval, xtol=1e-10))
            for j, interval in enumerate(brackets)]
        valid = [(r, j) for j, r in enumerate(roots) if r is not None and r > 0]
        earliest = min(valid) if valid else None
        stability = None
        if earliest:
            t, j = earliest
            lo, hi = brackets[j]
            mid = (lo+hi)/2
            b2 = (lo, mid) if visibility(mid, xs[:, j]) >= LEVEL else (mid, hi)
            refined = float(brentq(lambda z: visibility(z, xs[:, j])-LEVEL, *b2, xtol=1e-10))
            stability = dict(half_step_bracket=list(b2), root=refined, difference=abs(refined-t))
        crossing_data[name] = dict(start_visibility=starts.tolist(),
            initially_eligible_count=int(np.sum(starts < LEVEL-MARGIN)),
            initially_excluded_count=int(np.sum(starts >= LEVEL-MARGIN)),
            crossing_count=len(valid), first_crossing_times=roots,
            earliest_time=None if earliest is None else earliest[0],
            earliest_pool_index_zero_based=None if earliest is None else earliest[1],
            earliest_candidate_original_horizon=None if earliest is None else (earliest[1]+1)*.1,
            half_scan_step_stability=stability)
        assert crossing_data[name]["initially_eligible_count"] == prior["selected_threshold"]["models"][name]["start_below"]
    reference = None if any(v["earliest_time"] is None for v in crossing_data.values()) else min(v["earliest_time"] for v in crossing_data.values())
    targets = [] if reference is None else (reference*np.array([.25, .5, .75])).tolist()
    optimized = {}
    for name, spec in specs.items():
        rows = []
        for T in targets:
            grid = np.linspace(0, T, 101)
            mats = np.array([matrix(spec, t) for t in grid])
            end = mats[-1]
            _, singular, vh = np.linalg.svd(end@whiten, full_matrices=False)
            x = whiten@vh[0]
            x /= np.linalg.norm(x)
            def path(y, arr):
                return np.sum(np.abs(arr@y), axis=1)/(np.sqrt(2)*np.linalg.norm(y))
            def rate(y):
                return float(np.log(np.linalg.norm(end@y)/np.linalg.norm(a0@y))/T)
            unrestricted = rate(x)
            max0 = float(path(x, mats).max())
            status, details = "unrestricted global optimum; feasible on 101-point grid", []
            if max0 >= LEVEL-MARGIN:
                peaks = np.max(np.array([np.sum(np.abs(a@candidates[name]), axis=0)/np.sqrt(2) for a in mats]), axis=0)
                starts = np.argsort(peaks)[:3]
                options = []
                gt, g0 = end.T@end, a0.T@a0
                def objective(y):
                    return -.5*np.log((y@gt@y)/(y@g0@y))/T
                def jac(y):
                    return -(gt@y/(y@gt@y)-g0@y/(y@g0@y))/T
                def constraint(y):
                    return LEVEL-MARGIN-np.sum(np.abs(mats@y), axis=1)/np.sqrt(2)
                def constraint_jac(y):
                    return -np.einsum("ta,tak->tk", np.sign(mats@y), mats, optimize=True)/np.sqrt(2)
                for j in starts:
                    res = minimize(objective, candidates[name][:, j], jac=jac, method="SLSQP",
                        constraints=[dict(type="eq", fun=lambda y: y@y-1, jac=lambda y: 2*y),
                                     dict(type="ineq", fun=constraint, jac=constraint_jac)],
                        options=dict(maxiter=60, ftol=1e-9))
                    yy = res.x/np.linalg.norm(res.x)
                    feasible = bool(path(yy, mats).max() < LEVEL-MARGIN/2)
                    details.append(dict(success=bool(res.success), iterations=int(res.nit),
                                        message=str(res.message), grid_feasible=feasible))
                    if feasible:
                        options.append(yy)
                if not options:
                    rows.append(dict(time=T, status="no feasible candidate found", unrestricted_rate=unrestricted,
                                     unrestricted_rmax=max0, solver=details))
                    continue
                x = max(options, key=rate)
                status = "heuristic achieved feasible rate; not certified optimum"
            r = path(x, mats)
            fine_t = np.linspace(0, T, 201)
            fine_r = path(x, np.array([matrix(spec, t) for t in fine_t]))
            v = np.einsum("k,kij->ij", x, tangent)
            energy, q = spec
            U = (q*np.exp(-1j*energy*T))@q.conj().T
            vt = U@v@U.conj().T
            read = lambda y: np.einsum("aij,ji->a", effects, y).real
            checks["unitary"] = max(checks["unitary"], float(np.linalg.norm(U.conj().T@U-np.eye(D))))
            checks["direct_readout"] = max(checks["direct_readout"], float(np.linalg.norm(read(vt)-end@x)))
            checks["tangent_hs"] = max(checks["tangent_hs"], float(abs(np.linalg.norm(vt)-np.linalg.norm(v))))
            checks["trace_norm_identity"] = max(checks["trace_norm_identity"], float(abs(np.linalg.svd(v, compute_uv=False).sum()-np.sqrt(2)*np.linalg.norm(v))))
            w = v@psi
            wn = np.linalg.norm(w)
            def curve(z):
                p = np.cos(z*wn)*psi+np.sin(z*wn)*w/wn
                return np.outer(p, p.conj())
            checks["physical_finite_difference"] = max(checks["physical_finite_difference"],
                float(np.linalg.norm((curve(1e-6)-curve(-1e-6))/(2e-6)-v)))
            checks["generalized_eigen"] = max(checks["generalized_eigen"],
                float(abs(eigh(end.T@end, a0.T@a0, eigvals_only=True)[-1]-singular[0]**2)))
            identity = expm(-1j*T*np.zeros((D, D)))
            checks["h0_rate"] = max(checks["h0_rate"],
                abs(float(np.log(np.linalg.norm(read(identity@v@identity.conj().T))/np.linalg.norm(read(v)))/T)))
            checks["ic_bound_violation"] = max(checks["ic_bound_violation"],
                float(abs(rate(x))-np.log(sv[0]/sv[-1])/T))
            rows.append(dict(time=T, rate=rate(x), unrestricted_rate=unrestricted,
                unrestricted_rmax=max0, status=status, r0=float(r[0]), rmax=float(r.max()),
                endpoint=float(r[-1]), refined_rmax=float(fine_r.max()),
                refined_feasible=bool(fine_r.max() < LEVEL-MARGIN/2),
                boundary_gap=float(LEVEL-fine_r.max()), hs_unit_coefficients=x.tolist(),
                constraint_times=grid.tolist(), constraint_path=r.tolist(),
                refined_times=fine_t.tolist(), refined_path=fine_r.tolist(), solver=details))
        optimized[name] = rows
    assert max(v for k, v in checks.items() if k not in ("min_effect_eigenvalue", "initial_state_min_eigenvalue")) < TOL
    files = [Path(__file__), ROOT/"code"/"fermion_helstrom_ic_opt_20261211.py",
             ROOT/"code"/"fermion_ic_readout_20261211.py", ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional finite-pool crossing and grid-constrained optimization",
        command="python calculations/code/fermion_helstrom_refined_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        seed=20261211, threshold=LEVEL, strict_margin=MARGIN, tolerance=TOL,
        scan_dt=.0001, crossing_brent_xtol=1e-10, window=[0, .1],
        candidate_pool="same 200 unrestricted optima per model at original horizons 0.1..20, zero-based indices",
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
        blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
        crossing_data=crossing_data, reference=reference, target_times=targets, optimized=optimized,
        c=float(sv[-1]), C=float(sv[0]), checks=checks,
        limitation="Earliest crossing is only within finite pool and scan; feasibility is sampled at 101 points and checked at 201, not continuous-time certified.")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["versions"]["matplotlib"] = matplotlib.__version__
        fig, ax = plt.subplots(figsize=(7, 4))
        for n in specs:
            roots = [x for x in crossing_data[n]["first_crossing_times"] if x is not None]
            ax.hist(roots, bins=25, histtype="step", label=n)
        ax.set(xlabel="first sampled-bracket crossing time", ylabel="candidate count")
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT/"crossings.png", dpi=150)
        plt.close(fig)
    except ImportError:
        result["plot"] = "matplotlib unavailable"
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(dict(crossing={k:{x:v[x] for x in ("initially_eligible_count","crossing_count","earliest_time","earliest_pool_index_zero_based","half_scan_step_stability")} for k,v in crossing_data.items()},
                          reference=reference, targets=targets,
                          optimized={k:[{x:y[x] for x in ("time","status","rate","r0","rmax","endpoint","refined_rmax")} if "rate" in y else y for y in v] for k,v in optimized.items()},
                          checks=checks), indent=2))


if __name__ == "__main__":
    main()
