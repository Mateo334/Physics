"""Reflection-resolved L=12, N=4 level spacings and smooth unfolding."""
import csv
import hashlib
import itertools
import json
import os
import platform
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import scipy
from scipy.interpolate import PchipInterpolator
from fermion_sparse_staged_20261204 import hamiltonian

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"results"/"fermion_spacing_495_20261211"
TOL, ZERO_TOL = 1e-9, 1e-10
DEGREES = (3, 4, 5)


def main():
    OUT.mkdir(exist_ok=False)
    occupations = list(itertools.combinations(range(12), 4))
    d = len(occupations)
    assert d == 495
    lookup = {state: i for i, state in enumerate(occupations)}
    reflection = np.zeros((d, d))
    sign = (-1)**(4*3//2)
    for j, state in enumerate(occupations):
        reflection[lookup[tuple(sorted(11-i for i in state))], j] = sign
    vals, vecs = np.linalg.eigh(reflection)
    sectors = {name: vecs[:, np.abs(vals-value) < TOL]
               for name, value in (("plus", 1), ("minus", -1))}
    assert sum(q.shape[1] for q in sectors.values()) == d
    checks = dict(reflection_involution=float(np.linalg.norm(reflection@reflection-np.eye(d))),
                  reflection_orthogonality=float(np.linalg.norm(reflection.T@reflection-np.eye(d))),
                  commutator_max=0., hermiticity_max=0., reconstruction_max=0.,
                  eigenvector_residual_max=0., reflection_sector_residual_max=0.)
    edges = np.linspace(0, 4, 21)
    centers = (edges[:-1]+edges[1:])/2
    model_data = {}
    csv_rows = []
    for name, coupling in (("0", 0), ("0.96", .96)):
        h = hamiltonian(12, 4, coupling).toarray()
        checks["commutator_max"] = max(checks["commutator_max"], float(np.linalg.norm(h@reflection-reflection@h)))
        checks["hermiticity_max"] = max(checks["hermiticity_max"], float(np.linalg.norm(h-h.conj().T)))
        full = np.linalg.eigvalsh(h)
        assert np.min(np.diff(full)) >= -TOL
        blocks, concatenated = {}, []
        pooled = {degree: [] for degree in DEGREES}
        for label, q in sectors.items():
            parity = 1 if label == "plus" else -1
            checks["reflection_sector_residual_max"] = max(checks["reflection_sector_residual_max"], float(np.linalg.norm(reflection@q-parity*q)))
            block = q.conj().T@h@q
            energy, u = np.linalg.eigh(block)
            checks["eigenvector_residual_max"] = max(checks["eigenvector_residual_max"],
                float(np.linalg.norm(h@(q@u)-(q@u)*energy)))
            concatenated.extend(energy.tolist())
            n = len(energy)
            raw = np.diff(energy)
            assert raw.min() >= -TOL
            trim = int(np.floor(.1*n))
            central = energy[trim:n-trim]
            central_raw = np.diff(central)
            ranks = np.arange(trim, n-trim, dtype=float)
            pairs_min = np.minimum(central_raw[:-1], central_raw[1:])
            pairs_max = np.maximum(central_raw[:-1], central_raw[1:])
            usable = pairs_max > ZERO_TOL
            ratios = pairs_min[usable]/pairs_max[usable]
            fits = {}
            for degree in DEGREES:
                # Least-squares approximation of the staircase, not level interpolation.
                poly = np.polynomial.Polynomial.fit(central, ranks, degree)
                critical = poly.deriv(2).roots()
                points = [central[0], central[-1]] + [
                    float(x.real) for x in critical
                    if abs(x.imag) < 1e-10 and central[0] <= x.real <= central[-1]]
                min_density = float(np.min(poly.deriv()(points)))
                monotonic = min_density > 0
                unfolded = np.diff(poly(central)) if monotonic else None
                if unfolded is not None:
                    assert unfolded.min() >= -TOL
                    pooled[degree].extend(unfolded.tolist())
                fits[str(degree)] = dict(degree=degree, monotonic=monotonic,
                    minimum_derivative=min_density, polynomial_coefficients=poly.coef.tolist(),
                    polynomial_domain=poly.domain.tolist(), polynomial_window=poly.window.tolist(),
                    staircase_fit_rms=float(np.sqrt(np.mean((poly(central)-ranks)**2))),
                    unfolded_gaps=None if unfolded is None else unfolded.tolist())
            assert fits["3"]["monotonic"], f"degree 3 unfolding nonmonotone for {name}, {label}"
            blocks[label] = dict(dimension=n, energies=energy.tolist(), raw_gaps=raw.tolist(),
                central_level_index_start=trim, central_level_index_stop_exclusive=n-trim,
                central_level_count=len(central), central_gap_count=len(central_raw),
                zero_gap_threshold=ZERO_TOL,
                all_nearzero_gap_count=int(np.sum(raw <= ZERO_TOL)),
                central_nearzero_gap_count=int(np.sum(central_raw <= ZERO_TOL)),
                central_adjacent_gap_ratio_mean=float(np.mean(ratios)) if len(ratios) else None,
                central_adjacent_gap_ratio_count=len(ratios),
                adjacent_pairs_both_nearzero_undefined=int(np.sum(~usable)),
                fits=fits)
            for i, E in enumerate(energy):
                row = [name, label, i, float(E), "" if i == n-1 else float(raw[i]),
                       int(trim <= i < n-trim)]
                for degree in DEGREES:
                    fit = fits[str(degree)]
                    row.append(fit["unfolded_gaps"][i-trim] if
                        fit["monotonic"] and trim <= i < n-trim-1 else "")
                csv_rows.append(row)
        checks["reconstruction_max"] = max(checks["reconstruction_max"], float(np.linalg.norm(np.sort(concatenated)-full)))
        summaries = {}
        for degree in DEGREES:
            both_monotonic = all(b["fits"][str(degree)]["monotonic"] for b in blocks.values())
            if not both_monotonic:
                summaries[str(degree)] = dict(available=False, reason="at least one sector fit is nonmonotonic")
                continue
            values = np.array(pooled[degree])
            counts, _ = np.histogram(values, bins=edges)
            summaries[str(degree)] = dict(available=True, count=len(values),
                mean=float(values.mean()), std=float(values.std()), counts=counts.tolist(),
                overflow_above_4=int(np.sum(values > edges[-1])))
        base = np.array(pooled[3])
        for degree in (4, 5):
            entry = summaries[str(degree)]
            if entry["available"]:
                alt = np.array(pooled[degree])
                assert len(base) == len(alt)
                entry["mean_absolute_gap_difference_from_degree3"] = float(np.mean(np.abs(alt-base)))
                entry["histogram_total_variation_with_overflow"] = float(
                    (np.abs(np.array(entry["counts"])-np.array(summaries["3"]["counts"])).sum()
                     +abs(entry["overflow_above_4"]-summaries["3"]["overflow_above_4"]))/(2*len(base)))
        model_data[name] = dict(full_spectrum=full.tolist(), sectors=blocks, pooled_fits=summaries)
    assert max(checks.values()) < TOL
    with (OUT/"spectra_gaps.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["coupling", "reflection_sector", "level_index_zero_based", "energy",
                         "raw_gap_to_next", "central_level", "unfolded_gap_degree3",
                         "unfolded_gap_degree4", "unfolded_gap_degree5"])
        writer.writerows(csv_rows)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    grid = np.linspace(centers[0], centers[-1], 500)
    ref = np.linspace(0, 4, 500)
    for ax, (name, row) in zip(axes, model_data.items()):
        summary = row["pooled_fits"]["3"]
        counts = np.array(summary["counts"])
        density = counts/(summary["count"]*np.diff(edges))
        guide = PchipInterpolator(centers, density, extrapolate=False)(grid)
        assert guide.min() >= -TOL
        ax.stairs(density, edges, label=f"degree-3 histogram (n={summary['count']})")
        ax.plot(grid, guide, label="PCHIP visual guide")
        ax.plot(ref, np.exp(-ref), "k--", lw=1, label="Poisson reference")
        ax.plot(ref, np.pi*ref/2*np.exp(-np.pi*ref**2/4), "k:", lw=1.5, label="GOE reference")
        ax.set(title=f"next-nearest {name}", xlabel="unfolded within-sector spacing s",
               ylabel="histogram density" if name == "0" else None, xlim=(0, 4))
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT/"spacing.png", dpi=170)
    plt.close(fig)
    files = [Path(__file__), ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional finite-size spacing diagnostics; not chaos classification",
        command="python calculations/code/fermion_spacing_495_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        seed=None, tolerance=TOL, nearzero_gap_tolerance=ZERO_TOL,
        versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, matplotlib=matplotlib.__version__),
        blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
        parameters=dict(L=12, N=4, dimension=d, nearest_hopping=1, nearest_interaction=1, next_nearest=[0, .96]),
        reflection="occupation reflection with fixed-N fermionic reordering sign (-1)^(N(N-1)/2)",
        unfolding="Per sector drop floor(0.1*n) levels at each edge; fit ordinal staircase ranks by least squares polynomial degree 3 in energy. Unfold by polynomial level differences; no additional normalization. Fit degrees 4 and 5 independently as sensitivity checks; accept only if derivative strictly positive throughout retained interval, checking derivative extrema and endpoints.",
        gap_ratios="Central raw gaps only: min(adjacent)/max(adjacent), skipping a pair only when both gaps <=1e-10. Near-zero and degenerate gaps remain in all spectra, histograms and other valid ratio pairs.",
        histogram=dict(edges=edges.tolist(), density="counts divided by all pooled gap count and bin width; overflow is not renormalized", interpolation="PCHIP of histogram bin centers, no extrapolation; visual guide not fitted PDF"),
        limitations="Reflection may not resolve all symmetries; integrability entails further conserved structure. Finite-size estimates and reference curves do not prove chaos.",
        checks=checks, models=model_data)
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(dict(dimensions={k:v.shape[1] for k,v in sectors.items()}, checks=checks,
        models={n:dict(sectors={k:{x:b[x] for x in ("central_level_count","central_gap_count","central_adjacent_gap_ratio_mean","central_adjacent_gap_ratio_count","all_nearzero_gap_count","central_nearzero_gap_count","adjacent_pairs_both_nearzero_undefined")} for k,b in m["sectors"].items()},
                       pooled_fits=m["pooled_fits"]) for n,m in model_data.items()}), indent=2))


if __name__ == "__main__":
    main()
