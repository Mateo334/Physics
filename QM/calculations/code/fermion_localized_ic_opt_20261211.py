"""Localized Fock-state spreading and initial pure-orbit tangent optimization."""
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
from scipy.linalg import eigh
from fermion_ic_readout_20261211 import basis, gaussian
from fermion_sparse_staged_20261204 import hamiltonian

D, DT, TOL = 20, .05, 1e-10
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_localized_ic_opt_20261211"


def main():
    OUT.mkdir(exist_ok=False)
    rng = np.random.default_rng(20261211)
    raw = gaussian(rng, (800, D))
    ev, q = np.linalg.eigh(raw.T@raw.conj())
    assert ev.min() > 0
    inv = (q/np.sqrt(ev))@q.conj().T
    vec = raw@inv.T
    effects = np.einsum("ai,aj->aij", vec, vec.conj())
    full_basis = basis(D)
    full = np.einsum("aij,kji->ak", effects, full_basis, optimize=True).real
    sv = np.linalg.svd(full, compute_uv=False)
    c, C = float(sv[-1]), float(sv[0])
    assert c > 1e-12

    occ = list(itertools.combinations(range(6), 3))
    index = occ.index((0, 1, 2))
    psi = np.eye(D, dtype=complex)[:, index]
    rho = np.outer(psi, psi.conj())
    tangent = []
    for j in range(D):
        if j != index:
            w = np.eye(D, dtype=complex)[:, j]
            for z in (w, 1j*w):
                tangent.append((np.outer(z, psi.conj())+np.outer(psi, z.conj()))/np.sqrt(2))
    tangent = np.array(tangent)
    def read(x):
        return np.einsum("aij,kji->ak", effects, x, optimize=True).real

    a0 = read(tangent)
    u0, s0, vh0 = np.linalg.svd(a0, full_matrices=False)
    assert s0[-1] > 1e-12
    whitener = vh0.T/s0
    checks = dict(povm_completeness=float(np.linalg.norm(effects.sum(axis=0)-np.eye(D))),
                  povm_min_eigenvalue=float(np.linalg.eigvalsh(effects).min()),
                  basis_orthonormality=float(np.linalg.norm(np.einsum("kij,lji->kl", tangent, tangent)-np.eye(38))),
                  state_trace_error=float(abs(np.trace(rho)-1)),
                  state_min_eigenvalue=float(np.linalg.eigvalsh(rho).min()),
                  initial_whitening_error=float(np.linalg.norm((a0@whitener).T@(a0@whitener)-np.eye(38))),
                  prior_detector_spectrum_error=0., unitary_error=0., state_norm_error=0.,
                  tangent_norm_error=0., readout_direct_error=0., finite_difference_error=0.,
                  eigen_svd_error=0., generalized_eigen_residual=0., gain_bound_violation=0.,
                  zero_control_rate=0.)
    prior = json.loads((ROOT/"results"/"fermion_ic_readout_20261211"/"summary.json").read_text())
    checks["prior_detector_spectrum_error"] = float(np.max(np.abs(sv-prior["singular_values"])))
    assert tangent.shape == (38, D, D)
    assert checks["povm_min_eigenvalue"] > -TOL and checks["prior_detector_spectrum_error"] < TOL
    assert max(checks[k] for k in ("povm_completeness", "basis_orthonormality", "initial_whitening_error")) < TOL

    times = np.arange(801)*DT
    occupancy = np.array([[int(j in x) for j in range(6)] for x in occ])
    distance = occupancy@((np.arange(6)-1)**2)/3
    left = occupancy[:, :3].sum(axis=1)
    right = occupancy[:, 3:].sum(axis=1)
    hs = {"0": hamiltonian(6, 3, 0).toarray(), "0.96": hamiltonian(6, 3, .96).toarray()}
    spectra = {name: np.linalg.eigh(h) for name, h in hs.items()}
    spreading = {}
    for name, (energies, q) in spectra.items():
        amplitudes = (np.exp(-1j*times[:, None]*energies)*(q.conj().T@psi))@q.T
        probs = np.abs(amplitudes)**2
        msd = probs@distance
        populations = np.column_stack((probs@left, probs@right))
        checks["state_norm_error"] = max(checks["state_norm_error"], float(np.max(np.abs(probs.sum(axis=1)-1))))
        # Trapezoidal centered width-2 means, evaluated only on the sampled grid.
        running = np.full(len(times), np.nan)
        for i in range(20, len(times)-20):
            running[i] = np.trapezoid(msd[i-20:i+21], dx=DT)/2
        late = msd[times >= 20]
        reference = float(np.trapezoid(late, dx=DT)/20)
        threshold = .1*abs(reference-msd[0])
        first = persistent = None
        if threshold > 1e-12:
            # At every point in [t,t+4], require proximity and difference
            # of adjacent width-2 means centered at that point +/-1.
            eligible = np.zeros(len(times), dtype=bool)
            for i in range(40, len(times)-40):
                eligible[i] = (abs(running[i]-reference) <= threshold and
                               abs(running[i+20]-running[i-20]) <= threshold)
            candidates = np.flatnonzero(eligible & (times >= 2))
            if len(candidates):
                first = float(times[candidates[0]])
            for i in candidates:
                if i+80 < len(times) and np.all(eligible[i:i+81]):
                    persistent = float(times[i])
                    break
        spreading[name] = dict(msd=msd.tolist(), block_populations=populations.tolist(),
                               running_width2=[None if not np.isfinite(x) else float(x) for x in running],
                               late_reference=reference, late_std=float(np.std(late)),
                               initial=float(msd[0]), threshold=float(threshold),
                               first_crossing=first, saturation_time=persistent)

    sats = [spreading[name]["saturation_time"] for name in hs]
    targets = [] if any(x is None for x in sats) else (min(sats)*np.array([.25, .5, .75])).tolist()
    optimized = {}
    for name in list(hs)+["H_zero"]:
        energies, q = (np.zeros(D), np.eye(D)) if name == "H_zero" else spectra[name]
        rows = []
        for t in targets:
            U = (q*np.exp(-1j*energies*t))@q.conj().T
            checks["unitary_error"] = max(checks["unitary_error"], float(np.linalg.norm(U.conj().T@U-np.eye(D))))
            vt = U@tangent@U.conj().T
            at = read(vt)
            _, ss, vh = np.linalg.svd(at@whitener, full_matrices=False)
            gain = float(ss[0])
            coeff = whitener@vh[0]
            v = np.einsum("k,kij->ij", coeff, tangent)
            propagated = U@v@U.conj().T
            direct_initial, direct_final = read(v[None])[:, 0], read(propagated[None])[:, 0]
            checks["readout_direct_error"] = max(checks["readout_direct_error"],
                abs(float(np.linalg.norm(direct_final)/np.linalg.norm(direct_initial))-gain),
                abs(float(np.linalg.norm(direct_initial))-1))
            checks["tangent_norm_error"] = max(checks["tangent_norm_error"], float(abs(np.linalg.norm(propagated)-np.linalg.norm(v))))
            g0, gt = a0.T@a0, at.T@at
            ge = eigh(gt, g0, eigvals_only=True)[-1]
            checks["eigen_svd_error"] = max(checks["eigen_svd_error"], float(abs(ge-gain**2)))
            checks["generalized_eigen_residual"] = max(checks["generalized_eigen_residual"],
                float(np.linalg.norm(gt@coeff-gain**2*g0@coeff)))
            checks["gain_bound_violation"] = max(checks["gain_bound_violation"], gain-C/c)
            w = v@psi
            wnorm = np.linalg.norm(w)
            eps = 1e-6
            def curve(s):
                p = np.cos(s*wnorm)*psi + np.sin(s*wnorm)*w/wnorm
                return np.outer(p, p.conj())
            fd = (curve(eps)-curve(-eps))/(2*eps)
            checks["finite_difference_error"] = max(checks["finite_difference_error"], float(np.linalg.norm(fd-v)))
            rate = float(np.log(gain)/t)
            if name == "H_zero":
                checks["zero_control_rate"] = max(checks["zero_control_rate"], abs(rate))
            rows.append(dict(time=t, gain=gain, rate=rate, coefficients=coeff.tolist(),
                             initial_hs_norm=float(np.linalg.norm(v)),
                             direct_initial_norm=float(np.linalg.norm(direct_initial)),
                             direct_final_norm=float(np.linalg.norm(direct_final))))
        optimized[name] = rows
    assert checks["state_min_eigenvalue"] > -TOL
    assert max(v for k, v in checks.items() if k != "povm_min_eigenvalue") < TOL
    files = [Path(__file__), ROOT/"code"/"fermion_ic_readout_20261211.py", ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional; optimized initial pure-state orbit directions, no feedback",
                  command="python calculations/code/fermion_localized_ic_opt_20261211.py",
                  source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
                  prior_summary_sha256=hashlib.sha256((ROOT/"results"/"fermion_ic_readout_20261211"/"summary.json").read_bytes()).hexdigest(),
                  seed=20261211, tolerance=TOL, finite_difference_epsilon=1e-6,
                  versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                  blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
                  parameters=dict(L=6, N=3, d=20, occupied=[0, 1, 2], tangent_dimension=38,
                                  nearest_hopping=1, nearest_interaction=1, next_nearest=[0, .96]),
                  heuristic="sample dt=.05; centered trapezoidal width-2 running means; reference trapezoidal mean 20..40; threshold 10% of absolute reference-initial change; first t>=2 for which at every grid point in [t,t+4] both |running-reference| and |running(t+1)-running(t-1)| are <= threshold; t<=35",
                  times=times.tolist(), spreading=spreading, targets=targets,
                  target_status="resolved" if targets else "unresolved: at least one saturation time missing",
                  c=c, C=C, condition=C/c, optimized=optimized, checks=checks)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["versions"]["matplotlib"] = matplotlib.__version__
        fig, ax = plt.subplots(figsize=(8, 4))
        for name in hs:
            ax.plot(times, spreading[name]["msd"], alpha=.4, label=f"coupling {name}")
            ax.plot(times, spreading[name]["running_width2"], lw=2)
            ax.axhline(spreading[name]["late_reference"], ls="--", lw=.8)
            if spreading[name]["saturation_time"] is not None:
                ax.axvline(spreading[name]["saturation_time"], ls=":", lw=.8)
        ax.set(xlabel="time", ylabel="mean squared distance / particle")
        ax.legend()
        fig.tight_layout()
        fig.savefig(OUT/"spreading.png", dpi=150)
        plt.close(fig)
    except ImportError:
        result["plot"] = "matplotlib unavailable"
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(dict(saturation={k: {x: v[x] for x in ("late_reference", "late_std", "threshold", "first_crossing", "saturation_time")} for k, v in spreading.items()},
                          targets=targets, optimized=optimized, checks=checks), indent=2))


if __name__ == "__main__":
    main()
