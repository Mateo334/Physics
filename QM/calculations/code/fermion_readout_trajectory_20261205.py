"""Reproduce the fast experiment while recording every rescaling."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import hashlib
import inspect
import json
import platform
from pathlib import Path
import numpy as np
import scipy
import fermion_readout_fast_20261205 as f

ORIGINAL = Path("calculations/results/fermion_readout_fast_20261205")
OUT = Path("calculations/results/fermion_readout_trajectory_20261205")
EXPECTED = "d92dfd84529e493aa9b19533c65765d30813d458c2e418fc135333aae77d9c5c"


def instrument(fn, family):
    source = inspect.getsource(fn)
    assert source.count("    logs = np.zeros(ns)") == 1
    source = source.replace("    logs = np.zeros(ns)",
                            "    logs = np.zeros(ns)\n    trajectory = []")
    marker = "        logs += np.log(gain)"
    assert source.count(marker) == 1
    scalar = ("np.linalg.norm(physical_dx(q, psi, z), axis=1) if family == 'pinching' "
              "else diag_norm(diagonal_b(family, physical_dx(q, psi, z), p, d), s, alpha, beta)"
              if family == "diagonal" else "norm(direct_dx/p, psi, ep)")
    source = source.replace(marker, marker + "\n"
        + "        endpoint = " + scalar + "\n"
        + "        trajectory.append(np.column_stack((np.log(gain), logs/((k+1)*DT), "
          "np.log(endpoint/initial)/((k+1)*DT))))")
    marker = "    return np.column_stack((np.log(final/initial), logs))/(steps*DT), initial,"
    assert source.count(marker) == 1
    source = source.replace(marker, "    return np.stack(trajectory, axis=1), "
                            "np.column_stack((np.log(final/initial), logs))/(steps*DT), initial,")
    namespace = dict(vars(f))
    exec(compile(source, inspect.getsourcefile(fn), "exec"), namespace)
    return namespace[fn.__name__]


def main():
    assert hashlib.sha256(Path(f.__file__).read_bytes()).hexdigest() == EXPECTED
    OUT.mkdir(exist_ok=True)
    target = OUT / "trajectories.npz"
    meta_path = OUT / "summary.json"
    if target.exists() or meta_path.exists():
        raise FileExistsError("Refusing to overwrite trajectory artifacts")
    psi, z, detectors = f.setup(70, f.NS, f.SEED)
    assert np.max(np.abs(np.sum(abs(psi)**2, axis=1)-1)) < f.TOL
    assert np.max(np.abs(np.sum(psi.conj()*z, axis=1))) < f.TOL
    hs = [np.zeros((70, 70)), f.hamiltonian(8, 4, 0).toarray(),
          f.hamiltonian(8, 4, .96).toarray()]
    units = []
    for h in hs:
        assert np.linalg.norm(h-h.conj().T) < f.TOL
        ev, v = np.linalg.eigh(h)
        u = (v*np.exp(-1j*ev*f.DT))@v.conj().T
        assert np.linalg.norm(u.conj().T@u-np.eye(70)) < f.TOL
        units.append(u)
    diag, wishfn = instrument(f.run_diagonal, "diagonal"), instrument(f.run_wish, "wish")
    # Axes: family, detector, model, state, step, observable.
    data = np.empty((5, 2, 3, 100, 30, 3))
    max_error = 0.
    max_repair = max_trace = 0.
    for fi, family in enumerate(f.FAMILIES):
        for j, (q, wish) in enumerate(detectors):
            e = f.effects_for(family, q, wish)
            assert np.linalg.norm(e.sum(axis=0)-np.eye(70)) < f.TOL
            assert np.linalg.eigvalsh(e).min() > -f.TOL
            with np.load(ORIGINAL / f"{family}_{j}.npz") as saved:
                assert str(saved["code_hash"]) == EXPECTED
                old_rates, old_initial = saved["rates"].copy(), saved["initial"].copy()
            for mi, u in enumerate(units):
                args = (e, u, psi, z, 30) if family == "wishart" else (family, q, u, psi, z, 30)
                tr, rates, initial, checks = (wishfn if family == "wishart" else diag)(*args)
                data[fi, j, mi] = tr
                error = max(np.max(abs(rates-old_rates[mi])),
                            np.max(abs(initial-old_initial)),
                            np.max(abs(tr[:, -1, 1]-old_rates[mi, :, 1])),
                            np.max(abs(tr[:, -1, 2]-old_rates[mi, :, 0])))
                max_error = max(max_error, float(error))
                max_repair = max(max_repair, checks["repair"])
                max_trace = max(max_trace, checks["trace"])
                assert error < f.TOL and checks["trace"] < f.TOL
            print(family, j, "verified", flush=True)
    assert np.isfinite(data).all()
    times = np.arange(1, 31)*f.DT
    assert np.max(abs(data[..., 1]-np.cumsum(data[..., 0], axis=-1)/times)) < f.TOL
    assert np.max(abs(data[:, :, 0, :, :, 2])) < f.TOL
    selected = {}
    for fi, family in enumerate(f.FAMILIES):
        selected[family] = {}
        for mi, model in enumerate(("identity", "nnn0", "nnn096")):
            selected[family][model] = {}
            for k in (0, 4, 9, 19, 29):
                x = data[fi, :, mi, :, k, :].reshape(-1, 3)
                selected[family][model][str(k+1)] = {
                    name: {"mean": float(x[:, a].mean()),
                           "q05_q50_q95": np.quantile(x[:, a], [.05, .5, .95]).tolist()}
                    for a, name in enumerate(("instantaneous_log_gain", "feedback_rate", "scalar_rate"))}
    np.savez_compressed(target, trajectories=data, times=times,
                        families=np.array(f.FAMILIES),
                        models=np.array(("identity", "nnn0", "nnn096")),
                        observables=np.array(("instantaneous_log_gain", "feedback_rate", "scalar_rate")))
    meta = dict(status="provisional finite-size finite-time", command="python calculations/code/fermion_readout_trajectory_20261205.py",
        seed=f.SEED, detector_draws=2, states=100, L=8, N=4, dt=f.DT, steps=30,
        tolerance=f.TOL, original_code_sha256=EXPECTED,
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
        blas_threads=1, max_checkpoint_error=max_error, max_trace=max_trace, max_repair=max_repair,
        shape=list(data.shape), axes=["family","detector","model","state","step","observable"],
        definitions="Instantaneous log gain is dimensionless log(norm after feedback step); feedback rate is cumulative log gain / elapsed time; scalar rate is log(current direct readout norm / initial direct readout norm) / elapsed time. t=0 excluded.",
        quantiles="Pooled over 100 matched states and two fixed detector draws; draws are not independent population replicates.",
        limitations="Same factorized algorithm as original; endpoint checkpoint comparison is independent of trajectory recording, not an independent algorithm. Original dense checks cover one state per branch for five steps. Two detector draws; no asymptotic or chaos inference.",
        selected_steps=selected)
    meta_path.write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
