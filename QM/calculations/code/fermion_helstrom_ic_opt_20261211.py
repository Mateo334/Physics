"""Screen readout-visibility crossings and optimize localized pure-orbit tangents."""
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
from scipy.optimize import minimize
from fermion_ic_readout_20261211 import basis, gaussian
from fermion_sparse_staged_20261204 import hamiltonian

D, DT, TOL, MARGIN = 20, .1, 1e-9, 1e-8
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_helstrom_ic_opt_20261211"


def main():
    OUT.mkdir(exist_ok=False)
    raw = gaussian(np.random.default_rng(20261211), (800, D))
    ev, q = np.linalg.eigh(raw.T@raw.conj())
    assert ev.min() > 0
    vec = raw@((q/np.sqrt(ev))@q.conj().T).T
    effects = np.einsum("ai,aj->aij", vec, vec.conj())
    f = np.linalg.svd(np.einsum("aij,kji->ak", effects, basis(D), optimize=True).real, compute_uv=False)
    c, C = float(f[-1]), float(f[0])
    prior = json.loads((ROOT/"results"/"fermion_ic_readout_20261211"/"summary.json").read_text())
    occ = list(itertools.combinations(range(6), 3))
    j0 = occ.index((0, 1, 2))
    psi = np.eye(D, dtype=complex)[:, j0]
    vectors = np.eye(D, dtype=complex)[:, [j for j in range(D) if j != j0]]
    tangent = []
    for j in range(19):
        for w in (vectors[:, j], 1j*vectors[:, j]):
            tangent.append((np.outer(w, psi.conj())+np.outer(psi, w.conj()))/np.sqrt(2))
    tangent = np.array(tangent)
    energies = {name: np.linalg.eigh(hamiltonian(6, 3, nnn).toarray())
                for name, nnn in (("0", 0), ("0.96", .96))}

    def matrices(spec, times):
        energy, q = spec
        out = []
        for t in times:
            U = (q*np.exp(-1j*energy*t))@q.conj().T
            alpha = vec.conj()@(U@psi)
            beta = vec.conj()@(U@vectors)
            z = np.sqrt(2)*alpha.conj()[:, None]*beta
            out.append(np.stack((z.real, -z.imag), axis=2).reshape(800, 38))
        return np.array(out)

    times = np.arange(201)*DT
    matrices_grid = {name: matrices(spec, times) for name, spec in energies.items()}
    a0 = matrices_grid["0"][0]
    _, s, vh = np.linalg.svd(a0, full_matrices=False)
    whiten = vh.T/s
    assert s[-1] > 1e-12
    checks = dict(completeness=float(np.linalg.norm(effects.sum(axis=0)-np.eye(D))),
                  min_effect_eigenvalue=float(np.linalg.eigvalsh(effects).min()),
                  detector_spectrum_replay=float(np.max(np.abs(f-prior["singular_values"]))),
                  tangent_orthonormality=float(np.linalg.norm(np.einsum("kij,lji->kl", tangent, tangent)-np.eye(38))),
                  initial_state_trace=float(abs(np.vdot(psi, psi)-1)),
                  initial_state_min_eigenvalue=float(np.linalg.eigvalsh(np.outer(psi, psi.conj())).min()),
                  whitening=float(np.linalg.norm((a0@whiten).T@(a0@whiten)-np.eye(38))),
                  zero_control_rate=0., pure_tangent_trace_norm_error=0., direct_readout_error=0.,
                  tangent_norm_error=0., generalized_eigen_error=0.)
    assert checks["min_effect_eigenvalue"] > -TOL and checks["initial_state_min_eigenvalue"] > -TOL
    assert c > 0 and checks["completeness"] < TOL and checks["detector_spectrum_replay"] < TOL
    assert checks["tangent_orthonormality"] < TOL and checks["whitening"] < TOL
    candidates, paths = {}, {}
    for name in energies:
        # One exact unrestricted maximizer per positive grid horizon, HS normalized.
        coeffs = []
        for a in matrices_grid[name][1:]:
            _, _, vh = np.linalg.svd(a@whiten, full_matrices=False)
            x = whiten@vh[0]
            coeffs.append(x/np.linalg.norm(x))
        coeffs = np.array(coeffs).T
        candidates[name] = coeffs
        # Each column is one candidate, followed for the whole 0..20 window.
        paths[name] = np.array([np.sum(np.abs(a@coeffs), axis=0)/np.sqrt(2) for a in matrices_grid[name]])

    levels = []
    for level in np.arange(9, 0, -1)/10:
        data = {}
        for name in energies:
            r = paths[name]
            starts = r[0] < level-MARGIN
            crossings = (r[:-1] < level-MARGIN) & (r[1:] >= level)
            # A crossing is eligible only when the initial point is below.
            eligible = crossings & starts[None, :]
            positions = np.argwhere(eligible)
            data[name] = dict(start_below=int(starts.sum()), start_above_or_margin=int((~starts).sum()),
                              candidates_crossing=int(np.any(eligible, axis=0).sum()),
                              first_crossing_time=None if not len(positions) else float(times[positions[:, 0].min()+1]))
        levels.append(dict(threshold=float(level), models=data))
    selected = next((x for x in levels if all(x["models"][n]["candidates_crossing"] > 0 for n in energies)), None)
    targets = [] if selected is None else (min(selected["models"][n]["first_crossing_time"] for n in energies)*np.array([.25, .5, .75])).tolist()
    result_rows = {}
    if selected:
        level = selected["threshold"]
        for name, spec in energies.items():
            rows = []
            for T in targets:
                grid = np.linspace(0, T, int(np.ceil(T/DT))+1)
                fine = np.linspace(0, T, 2*(len(grid)-1)+1)
                arr = matrices(spec, grid)
                end = arr[-1]
                _, singular, vh = np.linalg.svd(end@whiten, full_matrices=False)
                x = whiten@vh[0]
                x /= np.linalg.norm(x)
                def ratio(y, mats):
                    return np.sum(np.abs(mats@y), axis=1)/(np.sqrt(2)*np.linalg.norm(y))
                def rate(y):
                    return float(np.log(np.linalg.norm(end@y)/np.linalg.norm(a0@y))/T)
                unrestricted = rate(x)
                r = ratio(x, arr)
                status = "exact unrestricted maximum feasible on constraint grid"
                solver_details = []
                if r.max() >= level-MARGIN:
                    # Three deterministic starts, chosen by lowest sampled path peak.
                    peaks = np.max(np.array([np.sum(np.abs(a@candidates[name]), axis=0)/np.sqrt(2) for a in arr]), axis=0)
                    starts = np.argsort(peaks)[:3]
                    options = []
                    def obj(y):
                        return -rate(y)
                    def constraints(y):
                        return level-MARGIN-ratio(y, arr)
                    for ix in starts:
                        res = minimize(obj, candidates[name][:, ix], method="SLSQP",
                                       constraints=[{"type": "eq", "fun": lambda y: np.dot(y, y)-1},
                                                    {"type": "ineq", "fun": constraints}],
                                       options={"maxiter": 60, "ftol": 1e-8})
                        yy = res.x/np.linalg.norm(res.x)
                        ok = bool(np.max(ratio(yy, arr)) < level-MARGIN/2)
                        solver_details.append(dict(success=bool(res.success), message=str(res.message),
                                                   iterations=int(res.nit), grid_feasible=ok))
                        if ok:
                            options.append(yy)
                    if not options:
                        rows.append(dict(time=T, status="no feasible candidate found", unrestricted_rate=unrestricted,
                                         unrestricted_r0=float(r[0]), unrestricted_rmax=float(r.max()), solver=solver_details))
                        continue
                    x = max(options, key=rate)
                    r = ratio(x, arr)
                    status = "heuristic feasible lower bound on constraint grid"
                fine_r = ratio(x, matrices(spec, fine))
                v = np.einsum("k,kij->ij", x, tangent)
                checks["pure_tangent_trace_norm_error"] = max(checks["pure_tangent_trace_norm_error"],
                    float(abs(np.linalg.svd(v, compute_uv=False).sum()-np.sqrt(2)*np.linalg.norm(v))))
                eig, q = spec
                u = (q*np.exp(-1j*eig*T))@q.conj().T
                vt = u@v@u.conj().T
                direct = np.einsum("aij,ji->a", effects, vt).real
                checks["direct_readout_error"] = max(checks["direct_readout_error"], float(np.linalg.norm(end@x-direct)))
                checks["tangent_norm_error"] = max(checks["tangent_norm_error"], float(abs(np.linalg.norm(vt)-np.linalg.norm(v))))
                g0, gt = a0.T@a0, end.T@end
                from scipy.linalg import eigh
                checks["generalized_eigen_error"] = max(checks["generalized_eigen_error"],
                    float(abs(eigh(gt, g0, eigvals_only=True)[-1]-singular[0]**2)))
                checks["zero_control_rate"] = max(checks["zero_control_rate"], abs(float(np.log(np.linalg.norm(a0@x)/np.linalg.norm(a0@x))/T)))
                rows.append(dict(time=T, rate=rate(x), unrestricted_rate=unrestricted, status=status,
                                 r0=float(r[0]), grid_rmax=float(r.max()), refined_rmax=float(fine_r.max()),
                                 refined_grid_feasible=bool(fine_r.max() < level-MARGIN/2),
                                 constraint_grid=grid.tolist(), constraint_path=r.tolist(),
                                 refined_grid=fine.tolist(), refined_path=fine_r.tolist(),
                                 hs_unit_coefficients=x.tolist(), solver=solver_details))
            result_rows[name] = rows
    assert max(v for k, v in checks.items() if k not in ("min_effect_eigenvalue", "initial_state_min_eigenvalue")) < TOL
    files = [Path(__file__), ROOT/"code"/"fermion_ic_readout_20261211.py", ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional finite candidate screening; threshold crossing is not plateau or chaos",
                  command="python calculations/code/fermion_helstrom_ic_opt_20261211.py",
                  source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                  seed=20261211, tolerance=TOL, strict_margin=MARGIN, candidate_dt=DT,
                  versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                  blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
                  parameters=dict(L=6, N=3, occupied=[0, 1, 2], tangent_dimension=38, outcomes=800),
                  selection="200 exact unrestricted maximizers per model at horizons .1..20; each tracked across full 0..20 grid; descending thresholds .9.. .1; starts must be below threshold-margin; crossing previous below margin and current >= threshold; choose highest threshold crossed in both; earliest sampled crossing gives common reference",
                  crossing_grid_times=times.tolist(), threshold_screen=levels, selected_threshold=selected,
                  path_visibility_range={n: [float(paths[n].min()), float(paths[n].max())] for n in energies},
                  candidate_count_per_model=200, target_times=targets, optimized=result_rows,
                  full_domain_c=c, full_domain_C=C, checks=checks,
                  continuous_time_certificate="none; constraints and crossings are sampled, final paths additionally checked at half-grid spacing")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["versions"]["matplotlib"] = matplotlib.__version__
        fig, ax = plt.subplots(figsize=(8, 4))
        for name in energies:
            ax.plot(times, paths[name].min(axis=1), label=f"{name} candidate min")
            ax.plot(times, paths[name].max(axis=1), ls="--", label=f"{name} candidate max")
        if selected:
            ax.axhline(selected["threshold"], color="black", ls=":")
        ax.set(xlabel="time", ylabel="Helstrom visibility")
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT/"screen.png", dpi=150)
        plt.close(fig)
    except ImportError:
        result["plot"] = "matplotlib unavailable"
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(dict(selected=selected, targets=targets, optimized=result_rows,
                          range=result["path_visibility_range"], checks=checks), indent=2))


if __name__ == "__main__":
    main()
