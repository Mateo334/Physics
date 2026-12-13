"""Full reflection-sector L24 spectra and 80-bin spacing histograms."""
import argparse
import csv
import hashlib
import itertools
import json
import os
import platform
import subprocess
import sys
import time
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
from scipy.sparse import coo_matrix, eye
from fermion_sparse_staged_20261204 import hamiltonian
from fermion_spacing_10k_20261211 import available_memory

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_spacing_10k_80bins_20261211"
OLD = ROOT/"results"/"fermion_spacing_10k_20261211"
TOL, ZERO, LIMIT = 1e-8, 1e-10, 900


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)


def sector_matrix(coupling, parity):
    states = [sum(1 << i for i in occ) for occ in itertools.combinations(range(24), 4)]
    index = {x: j for j, x in enumerate(states)}
    mirror = np.array([index[sum(1 << (23-i) for i in range(24) if b & (1 << i))] for b in states])
    assert len(states) == 10626 and np.array_equal(mirror[mirror], np.arange(len(states)))
    rows, cols, values = [], [], []
    count = 0
    for i, j in enumerate(mirror):
        if i > j or (i == j and parity == -1):
            continue
        rows.append(i)
        cols.append(count)
        values.append(1. if i == j else 1/np.sqrt(2))
        if i != j:
            rows.append(j)
            cols.append(count)
            values.append(parity/np.sqrt(2))
        count += 1
    q = coo_matrix((values, (rows, cols)), shape=(len(states), count)).tocsc()
    h = hamiltonian(24, 4, coupling).tocsr()
    commute = h-h[mirror, :][:, mirror]
    hs = (q.T@h@q).tocsc()
    ortho = q.T@q-eye(count, format="csc")
    herm = hs-hs.T
    checks = dict(commutator=float(np.linalg.norm(commute.data)),
                  basis_orthonormality=float(np.linalg.norm(ortho.data)),
                  hermiticity=float(np.linalg.norm(herm.data)))
    assert max(checks.values()) < TOL
    return h, hs, checks


def worker(coupling, parity):
    started = time.perf_counter()
    h, hs, checks = sector_matrix(coupling, parity)
    n = hs.shape[0]
    available = available_memory()
    dense_bytes = n*n*8
    # Reserve 2 GiB and allow four dense-matrix equivalents for LAPACK and copies.
    budget = 4*dense_bytes
    meta = dict(coupling=coupling, parity=parity, dimension=n, sector_nnz=int(hs.nnz),
                available_bytes=available, dense_matrix_bytes=dense_bytes,
                conservative_workspace_budget_bytes=budget, checks=checks)
    name = f"{coupling}_{parity:+d}"
    if available < budget+2*1024**3:
        meta["status"] = "blocked: memory guard"
        save(OUT/f"worker_{name}.json", meta)
        return
    trace = float(hs.diagonal().sum())
    trace2 = float(hs.multiply(hs).sum())
    full_trace = float(h.diagonal().sum())
    del h
    dense = hs.toarray(order="F")
    start = time.perf_counter()
    vals = eigh(dense, eigvals_only=True, overwrite_a=True, driver="evr", check_finite=False)
    elapsed = time.perf_counter()-start
    assert np.min(np.diff(vals)) >= -TOL
    checks["trace_abs_error"] = float(abs(vals.sum()-trace))
    checks["trace_square_relative_error"] = float(abs(vals@vals-trace2)/max(1, abs(trace2)))
    assert checks["trace_abs_error"] < 1e-7 and checks["trace_square_relative_error"] < 1e-10
    np.savez_compressed(OUT/f"spectrum_{name}.npz", energies=vals)
    meta.update(status="complete", seconds=elapsed, wall_seconds=time.perf_counter()-started,
                full_trace=full_trace, sector_trace=trace, sector_trace_square=trace2,
                driver="scipy.linalg.eigh(eigvals_only=True,driver=evr)", checks=checks)
    save(OUT/f"worker_{name}.json", meta)


def main():
    OUT.mkdir(exist_ok=False)
    provenance = dict(command="python calculations/code/fermion_spacing_10k_80bins_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in
                       [Path(__file__), ROOT/"code"/"fermion_sparse_staged_20261204.py",
                        ROOT/"code"/"fermion_spacing_10k_20261211.py"]},
        seed=None, tolerance=TOL, nearzero_tolerance=ZERO, worker_timeout_seconds=LIMIT,
        threads=1, initial_available_bytes=available_memory(),
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__))
    save(OUT/"provenance.json", provenance)
    jobs = {}
    for coupling in (0., .96):
        for parity in (1, -1):
            name = f"{coupling}_{parity:+d}"
            try:
                proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--worker",
                                       str(coupling), str(parity)], capture_output=True, text=True, timeout=LIMIT)
                path = OUT/f"worker_{name}.json"
                if proc.returncode or not path.exists():
                    jobs[name] = dict(status="worker failure", returncode=proc.returncode, stderr=proc.stderr[-3000:])
                    break
                jobs[name] = json.loads(path.read_text())
                if jobs[name]["status"] != "complete":
                    break
            except subprocess.TimeoutExpired:
                jobs[name] = dict(status="worker timeout")
                break
        if len(jobs) < (2 if coupling == 0 else 4) or any(x["status"] != "complete" for x in jobs.values()):
            break
    if len(jobs) != 4 or any(x["status"] != "complete" for x in jobs.values()):
        save(OUT/"summary.json", dict(status="blocked", provenance=provenance, jobs=jobs,
             next_step="Use fewer shift-invert eigenpairs per sector; no full-spectrum distribution produced."))
        print("Resource or solver gate blocked full spectra; see summary.json.")
        return
    edges = np.linspace(0, 4, 81)
    models, rows = {}, []
    for coupling in (0., .96):
        pooled = []
        sectors = {}
        pair = [jobs[f"{coupling}_{p:+d}"] for p in (1, -1)]
        assert sum(x["dimension"] for x in pair) == 10626
        trace_error = abs(sum(x["sector_trace"] for x in pair)-pair[0]["full_trace"])
        assert trace_error < 1e-8
        for parity in (1, -1):
            name = f"{coupling}_{parity:+d}"
            energy = np.load(OUT/f"spectrum_{name}.npz")["energies"]
            n = len(energy)
            trim = int(.1*n)
            central = energy[trim:n-trim]
            gaps = np.diff(central)
            ranks = np.arange(trim, n-trim, dtype=float)
            maxes = np.maximum(gaps[:-1], gaps[1:])
            mins = np.minimum(gaps[:-1], gaps[1:])
            valid = maxes > ZERO
            fit = {}
            for degree in (3, 4, 5):
                p = np.polynomial.Polynomial.fit(central, ranks, degree)
                roots = p.deriv(2).roots()
                points = [central[0], central[-1]]+[float(z.real) for z in roots
                         if abs(z.imag) < 1e-10 and central[0] <= z.real <= central[-1]]
                minimum = float(min(p.deriv()(points)))
                increments = np.diff(p(central)) if minimum > 0 else None
                fit[degree] = dict(monotonic=minimum > 0, minimum_derivative=minimum,
                    coefficients=p.coef.tolist(), domain=p.domain.tolist(), window=p.window.tolist(),
                    rank_rms_error=float(np.sqrt(np.mean((p(central)-ranks)**2))),
                    unfolded=None if increments is None else increments.tolist())
            assert fit[3]["monotonic"]
            # Predeclared rule: use degree 5 only if degree 3's staircase RMS exceeds 0.5% of retained levels.
            chosen = 5 if fit[3]["rank_rms_error"] > .005*len(central) and fit[5]["monotonic"] else 3
            if fit[3]["rank_rms_error"] > .005*len(central) and not fit[5]["monotonic"]:
                raise ValueError(f"{name}: cubic fit inadequate and quintic nonmonotone")
            for degree in (4, 5):
                fit[degree]["mean_absolute_gap_difference_from_3"] = (
                    float(np.mean(np.abs(np.array(fit[degree]["unfolded"])-np.array(fit[3]["unfolded"]))))
                    if fit[degree]["monotonic"] else None)
            selected = np.array(fit[chosen]["unfolded"])
            assert selected.min() >= -TOL
            pooled.extend(selected.tolist())
            previous_overlap = None
            if parity == 1:
                old = np.load(OLD/f"eigenvalues_{coupling}_400.npz")["eigenvalues"]
                distances = np.abs(old[:, None]-energy[None, :])
                a, b = linear_sum_assignment(distances)
                previous_overlap = dict(max_abs_mismatch=float(distances[a, b].max()),
                                        matches_within_1e_7=int(np.sum(distances[a, b] < 1e-7)))
            sectors[str(parity)] = dict(dimension=n, central_start=trim, central_stop_exclusive=n-trim,
                central_level_count=len(central), central_gap_count=len(gaps),
                all_nearzero_gaps=int(np.sum(np.diff(energy) <= ZERO)),
                central_nearzero_gaps=int(np.sum(gaps <= ZERO)),
                ratio_mean=float(np.mean(mins[valid]/maxes[valid])),
                ratio_count=int(np.sum(valid)), undefined_double_nearzero_pairs=int(np.sum(~valid)),
                chosen_degree=chosen, fits=fit, prior_partial_spectrum_overlap=previous_overlap)
            for i, value in enumerate(energy):
                rows.append([coupling, parity, i, value, energy[i+1]-value if i < n-1 else "",
                             selected[i-trim] if trim <= i < n-trim-1 else ""])
        pooled = np.array(pooled)
        counts, _ = np.histogram(pooled, edges)
        outside = int(np.sum((pooled < 0) | (pooled > 4)))
        assert counts.sum()+outside == len(pooled)
        models[str(coupling)] = dict(sectors=sectors, full_sector_trace_sum_error=trace_error,
            retained_gap_count=len(pooled), histogram_counts=counts.tolist(),
            poisson_count_standard_errors=np.sqrt(counts).tolist(),
            histogram_density=(counts/(len(pooled)*np.diff(edges))).tolist(),
            poisson_density_standard_errors=(np.sqrt(counts)/(len(pooled)*np.diff(edges))).tolist(),
            outside_plot_range_count=outside)
    with (OUT/"spectra_gaps.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["coupling", "parity", "index", "energy", "gap_to_next", "central_unfolded_gap"])
        writer.writerows(rows)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    provenance["versions"]["matplotlib"] = matplotlib.__version__
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    for ax, name in zip(axes, ("0.0", "0.96")):
        row = models[name]
        ax.stairs(row["histogram_density"], edges, fill=True, alpha=.5, color="tab:blue",
                  label="Computed energy spacings")
        x = np.linspace(0, 4, 500)
        ax.plot(x, np.exp(-x), "k--", label="Poisson")
        ax.plot(x, np.pi*x/2*np.exp(-np.pi*x*x/4), "k:", label="GOE")
        ax.set(title="Integrable" if name == "0.0" else "Nonintegrable",
               xlabel="Energy spacing s", ylabel="Probability density P(s)")
        ax.legend()
    fig.suptitle("L=24, N=4; reflection sectors unfolded separately")
    fig.tight_layout()
    fig.savefig(OUT/"spacing_80bins.png", dpi=170)
    plt.close(fig)
    save(OUT/"summary.json", dict(status="complete", provenance=provenance, jobs=jobs, models=models,
        histogram_edges=edges.tolist(), histogram_normalization="counts / (all retained gaps * bin width); outside [0,4] not renormalized",
        fit_rule="Fit rank staircase per sector on central levels after floor(0.1*n) trimmed each side; degree 3 unless RMS exceeds 0.5% retained level count, then degree 5 if monotone. Check derivatives analytically on entire interval; degrees 4/5 sensitivity.",
        ratio_rule="min/max of central adjacent raw gaps; omit only both <=1e-10, retain all near-zero gaps elsewhere",
        limitations="Reflection may not resolve all symmetries; fixed N=4 changes filling relative to L=12. Poisson count errors are descriptive independent-count approximations, not a full correlated-spectrum uncertainty analysis."))
    print("Completed full-sector spectra; see summary.json and spacing_80bins.png.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", nargs=2)
    args = parser.parse_args()
    if args.worker:
        worker(float(args.worker[0]), int(args.worker[1]))
    else:
        main()
