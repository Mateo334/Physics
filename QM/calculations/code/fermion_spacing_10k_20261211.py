"""Memory-gated, time-bounded reflection-sector shift-invert spacing experiment."""
import argparse
import csv
import ctypes
import hashlib
import itertools
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import numpy as np
import scipy
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import eigsh, splu, LinearOperator
from fermion_sparse_staged_20261204 import hamiltonian

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_spacing_10k_20261211"
SEED, ZERO, SOLVER_TOL = 20261211, 1e-10, 1e-9
K, EXTRA = 400, 416
TIME_BUDGET = 300


def available_memory():
    class MemoryStatus(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong),
                    ("total", ctypes.c_ulonglong), ("available", ctypes.c_ulonglong),
                    ("total_page", ctypes.c_ulonglong), ("available_page", ctypes.c_ulonglong),
                    ("total_virtual", ctypes.c_ulonglong), ("available_virtual", ctypes.c_ulonglong),
                    ("available_extended", ctypes.c_ulonglong)]
    m = MemoryStatus()
    m.length = ctypes.sizeof(m)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
        raise OSError("GlobalMemoryStatusEx failed")
    return int(m.available)


def setup(coupling):
    states = [sum(1 << i for i in occ) for occ in itertools.combinations(range(24), 4)]
    index = {x: j for j, x in enumerate(states)}
    mirror = np.array([index[sum(1 << (23-i) for i in range(24) if (b >> i) & 1)] for b in states])
    assert len(states) == 10626 and np.array_equal(mirror[mirror], np.arange(len(states)))
    rows, cols, values = [], [], []
    for i, j in enumerate(mirror):
        if i <= j:
            rows.append((i, j))
    for col, (i, j) in enumerate(rows):
        if i == j:
            cols.append((i, col, 1.))
        else:
            cols.extend(((i, col, 1/np.sqrt(2)), (j, col, 1/np.sqrt(2))))
    Q = coo_matrix(([v for _, _, v in cols], ([i for i, _, _ in cols], [j for _, j, _ in cols])),
                   shape=(len(states), len(rows))).tocsc()
    h = hamiltonian(24, 4, coupling).tocsr()
    diff = h-h[mirror, :][:, mirror]
    commutator = float(np.linalg.norm(diff.data))
    sector = (Q.T@h@Q).tocsc()
    ortho = Q.T@Q-eye(Q.shape[1], format="csc")
    herm = sector-sector.T
    checks = dict(commutator=commutator, sector_orthonormality=float(np.linalg.norm(ortho.data)),
                  sector_hermiticity=float(np.linalg.norm(herm.data)))
    assert max(checks.values()) < 1e-9
    return sector, checks


def save_json(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2, allow_nan=False)


def worker(coupling, mode):
    start = time.perf_counter()
    h, checks = setup(coupling)
    d = h.shape[0]
    sigma = float(h.diagonal().sum()/d)
    avail = available_memory()
    # A bounded sparse-LU pilot gives only a fill estimate, not a memory guarantee.
    n = min(900, d)
    sample = h[:n, :n]-sigma*eye(n, format="csc")
    sample_lu = splu(sample)
    sample_bytes = sum(x.data.nbytes+x.indices.nbytes+x.indptr.nbytes for x in (sample_lu.L, sample_lu.U))
    estimated = int(sample_bytes*(d/n)**2*2)
    metadata = dict(coupling=coupling, mode=mode, sector_dimension=d, full_dimension=10626,
        target_sector_mean_energy=sigma, sector_nnz=int(h.nnz), available_memory_bytes=avail,
        leading_principal_sample_dimension=n, sample_lu_bytes=int(sample_bytes),
        projected_lu_bytes_conservative_heuristic=estimated, checks=checks)
    del sample_lu, sample
    if estimated > min(int(avail*.45), 2_000_000_000):
        metadata.update(status="blocked by conservative estimated sparse LU memory gate",
                        seconds=time.perf_counter()-start)
        save_json(OUT/f"worker_{coupling}_{mode}.json", metadata)
        return
    t = time.perf_counter()
    lu = splu(h-sigma*eye(d, format="csc"))
    factor_seconds = time.perf_counter()-t
    lu_bytes = sum(x.data.nbytes+x.indices.nbytes+x.indptr.nbytes for x in (lu.L, lu.U))
    metadata.update(lu_bytes=int(lu_bytes), factor_seconds=factor_seconds,
                    lu_nnz=int(lu.L.nnz+lu.U.nnz))
    if lu_bytes > min(int(avail*.55), 2_500_000_000):
        metadata.update(status="blocked after actual LU memory measurement", seconds=time.perf_counter()-start)
        save_json(OUT/f"worker_{coupling}_{mode}.json", metadata)
        return
    k = 8 if mode == "pilot" else int(mode)
    rng = np.random.default_rng(SEED)
    op = LinearOperator((d, d), matvec=lu.solve, dtype=float)
    t = time.perf_counter()
    eigenvalues, vectors = eigsh(h, k=k, sigma=sigma, which="LM", OPinv=op,
                                v0=rng.normal(size=d), ncv=min(d, max(2*k+1, 30)),
                                tol=SOLVER_TOL, maxiter=3000)
    solve_seconds = time.perf_counter()-t
    order = np.argsort(eigenvalues)
    eigenvalues, vectors = eigenvalues[order], vectors[:, order]
    residuals = np.linalg.norm(h@vectors-vectors*eigenvalues, axis=0)
    orth = float(np.linalg.norm(vectors.T@vectors-np.eye(k)))
    assert np.min(np.diff(eigenvalues)) >= -1e-9 and float(residuals.max()) < 1e-6 and orth < 1e-7
    np.savez_compressed(OUT/f"eigenvalues_{coupling}_{mode}.npz", eigenvalues=eigenvalues, residuals=residuals)
    metadata.update(status="success", k=k, ncv=min(d, max(2*k+1, 30)),
                    solver_seconds=solve_seconds, max_residual=float(residuals.max()),
                    orthogonality=orth, seconds=time.perf_counter()-start)
    save_json(OUT/f"worker_{coupling}_{mode}.json", metadata)


def main(resume=False):
    if not resume:
        OUT.mkdir(exist_ok=False)
    provenance = dict(command="python calculations/code/fermion_spacing_10k_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                       [Path(__file__), ROOT/"code"/"fermion_sparse_staged_20261204.py"]},
        seed=SEED, solver_tolerance=SOLVER_TOL, zero_gap_tolerance=ZERO,
        worker_timeout_seconds=TIME_BUDGET, versions=dict(python=platform.python_version(),
        numpy=np.__version__, scipy=scipy.__version__), threads=1,
        parameters=dict(L=24, N=4, dimension=10626, reflection_sector="+", k=K, validation_k=EXTRA),
        caveat="Fixed N changes filling compared with L=12; not matched-filling scaling.")
    if resume:
        previous = json.loads((OUT/"summary.json").read_text())
        assert previous["status"] == "blocked" and previous["runs"]["0.0"]["400"]["status"] == "success"
        provenance["command"] += " --resume"
        provenance["previous_summary_sha256"] = hashlib.sha256((OUT/"summary.json").read_bytes()).hexdigest()
        provenance["gate_repair"] = "resume after actual coupling-0 k=400 timing superseded the pessimistic k=8 projection; individual worker timeouts remain active"
        outcomes = previous["runs"]
        outcomes["0.96"].pop("resource_gate", None)
    else:
        save_json(OUT/"provenance.json", provenance)
        outcomes = {}
    for coupling in (0, .96):
        key = str(float(coupling))
        outcomes.setdefault(key, {})
        for mode in ("pilot", str(K), str(EXTRA)):
            if mode in outcomes[key] and outcomes[key][mode]["status"] == "success":
                continue
            try:
                proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--worker",
                                       key, mode], timeout=TIME_BUDGET, capture_output=True, text=True)
                path = OUT/f"worker_{key}_{mode}.json"
                if proc.returncode != 0 or not path.exists():
                    outcomes[key][mode] = dict(status="worker failure", returncode=proc.returncode,
                                               stderr=proc.stderr[-4000:])
                    break
                meta = json.loads(path.read_text())
                outcomes[key][mode] = meta
                if meta["status"] != "success":
                    break
                if not resume and mode == "pilot" and meta["solver_seconds"]*(K/8)**2 > TIME_BUDGET:
                    outcomes[key]["resource_gate"] = dict(status="projected 400-eigenpair solve exceeds time budget",
                        heuristic_seconds=meta["solver_seconds"]*(K/8)**2,
                        qualification="quadratic extrapolation from k=8; feasibility estimate, not benchmark")
                    break
            except subprocess.TimeoutExpired:
                outcomes[key][mode] = dict(status="worker exceeded time budget")
                break
    status = "complete" if all(str(EXTRA) in outcomes[x] and outcomes[x][str(EXTRA)]["status"] == "success" for x in outcomes) else "blocked"
    result = dict(status=status, provenance=provenance, runs=outcomes)
    if status == "complete":
        from scipy.optimize import linear_sum_assignment
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        result["provenance"]["versions"]["matplotlib"] = matplotlib.__version__
        fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
        records = []
        statistics = {}
        for ax, name in zip(axes, ("0.0", "0.96")):
            values = np.load(OUT/f"eigenvalues_{name}_{K}.npz")["eigenvalues"]
            larger = np.load(OUT/f"eigenvalues_{name}_{EXTRA}.npz")["eigenvalues"]
            matches = np.abs(values[:, None]-larger[None, :])
            i, j = linear_sum_assignment(matches)
            mismatch = matches[i, j]
            central = values[40:360]
            gaps = np.diff(central)
            maxes = np.maximum(gaps[:-1], gaps[1:])
            mins = np.minimum(gaps[:-1], gaps[1:])
            valid = maxes > ZERO
            ranks = np.arange(40, 360)
            fits = {}
            for degree in (3, 4, 5):
                poly = np.polynomial.Polynomial.fit(central, ranks, degree)
                roots = poly.deriv(2).roots()
                points = [central[0], central[-1]]+[float(x.real) for x in roots if abs(x.imag)<1e-10 and central[0]<=x.real<=central[-1]]
                density = float(np.min(poly.deriv()(points)))
                unfolded = np.diff(poly(central)) if density > 0 else None
                fits[str(degree)] = dict(monotonic=density>0, min_derivative=density,
                    coefficients=poly.coef.tolist(), domain=poly.domain.tolist(),
                    mean_unfolded=None if unfolded is None else float(unfolded.mean()),
                    unfolded=None if unfolded is None else unfolded.tolist())
            assert fits["3"]["monotonic"]
            for degree in ("4", "5"):
                if fits[degree]["monotonic"]:
                    fits[degree]["mean_absolute_gap_difference_from_3"] = float(np.mean(np.abs(np.array(fits[degree]["unfolded"])-np.array(fits["3"]["unfolded"]))))
            stats = dict(target=outcomes[name][str(K)]["target_sector_mean_energy"],
                extracted_energy_window=[float(values[0]), float(values[-1])],
                central_energy_window=[float(central[0]), float(central[-1])],
                k_overlap_max_abs_mismatch=float(mismatch.max()),
                k_overlap_count_within_1e_7=int(np.sum(mismatch < 1e-7)),
                nearzero_gaps=int(np.sum(gaps <= ZERO)),
                undefined_double_nearzero_pairs=int(np.sum(~valid)),
                adjacent_gap_ratio_mean=float(np.mean(mins[valid]/maxes[valid])),
                adjacent_gap_ratio_count=int(valid.sum()), fits=fits)
            statistics[name] = stats
            unfolded = np.array(fits["3"]["unfolded"])
            for k, e in enumerate(values):
                records.append([name, k, e, values[k+1]-e if k < len(values)-1 else "",
                                unfolded[k-40] if 40 <= k < 359 else ""])
            edges = np.linspace(0, 4, 21)
            counts, _ = np.histogram(unfolded, edges)
            ax.stairs(counts/(len(unfolded)*np.diff(edges)), edges, fill=True, alpha=.5, color="tab:blue", label="Computed energy spacings")
            x = np.linspace(0, 4, 400)
            ax.plot(x, np.exp(-x), "k--", label="Poisson")
            ax.plot(x, np.pi*x/2*np.exp(-np.pi*x*x/4), "k:", label="GOE")
            ax.set(title="Integrable" if name == "0.0" else "Nonintegrable",
                   xlabel="Energy spacing s", ylabel="Probability density P(s)")
            ax.legend()
        fig.suptitle("L=24, N=4; reflection + sector; polynomial unfolding")
        fig.tight_layout()
        fig.savefig(OUT/"spacing.png", dpi=170)
        plt.close(fig)
        with (OUT/"spectra_gaps.csv").open("x", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["coupling", "index", "energy", "gap_to_next", "central_unfolded_degree3"])
            writer.writerows(records)
        result["statistics"] = statistics
        result["limitation"] = "Single-sector partial spectrum; overlap test does not prove complete multiplicities or contiguity. Sector-mean shift is not spectral midpoint."
    else:
        result["limitation"] = "Resource or feasibility gate blocked full calculation; no spacing distribution computed."
    save_json(OUT/("summary_resumed.json" if resume else "summary.json"), result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", nargs=2)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    if args.worker:
        worker(float(args.worker[0]), args.worker[1])
    else:
        main(args.resume)
