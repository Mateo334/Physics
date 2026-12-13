"""Small-sector reflection-resolved fermion energy-spacing visualization."""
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
OUT = ROOT/"results"/"fermion_spacing_20261211"
TOL = 1e-10


def main():
    OUT.mkdir(exist_ok=False)
    occupations = list(itertools.combinations(range(6), 3))
    lookup = {state: i for i, state in enumerate(occupations)}
    reflection = np.zeros((20, 20))
    sign = (-1)**(3*2//2)
    for j, state in enumerate(occupations):
        reflection[lookup[tuple(sorted(5-i for i in state))], j] = sign
    rvals, rvecs = np.linalg.eigh(reflection)
    sectors = {name: rvecs[:, np.abs(rvals-value) < TOL]
               for name, value in (("plus", 1), ("minus", -1))}
    assert sum(q.shape[1] for q in sectors.values()) == 20
    assert np.linalg.norm(reflection@reflection-np.eye(20)) < TOL
    checks = {"reflection_involution": float(np.linalg.norm(reflection@reflection-np.eye(20))),
              "reflection_orthogonality": float(np.linalg.norm(reflection.T@reflection-np.eye(20))),
              "commutator_max": 0., "hamiltonian_hermiticity_max": 0.,
              "eigenvector_residual_max": 0., "reconstruction_max": 0.,
              "sector_reflection_residual_max": 0.}
    data = {}
    for name, coupling in (("0", 0), ("0.96", .96)):
        h = hamiltonian(6, 3, coupling).toarray()
        checks["hamiltonian_hermiticity_max"] = max(checks["hamiltonian_hermiticity_max"], float(np.linalg.norm(h-h.conj().T)))
        checks["commutator_max"] = max(checks["commutator_max"], float(np.linalg.norm(h@reflection-reflection@h)))
        energies = np.linalg.eigvalsh(h)
        gaps = np.diff(energies)
        assert gaps.min() >= -TOL
        blocks, pooled = {}, []
        block_energies = []
        for label, q in sectors.items():
            value = 1 if label == "plus" else -1
            checks["sector_reflection_residual_max"] = max(checks["sector_reflection_residual_max"], float(np.linalg.norm(reflection@q-value*q)))
            block = q.conj().T@h@q
            vals, eigenvectors = np.linalg.eigh(block)
            spacing = np.diff(vals)
            mean = float(spacing.mean())
            assert spacing.min() >= -TOL and mean > TOL
            scaled = spacing/mean
            checks["eigenvector_residual_max"] = max(checks["eigenvector_residual_max"], float(np.linalg.norm(h@(q@eigenvectors)-(q@eigenvectors)*vals)))
            pooled.extend(scaled.tolist())
            block_energies.extend(vals.tolist())
            blocks[label] = dict(dimension=q.shape[1], energies=vals.tolist(),
                                 gaps=spacing.tolist(), mean_raw_gap=mean,
                                 normalized_gaps=scaled.tolist())
        checks["reconstruction_max"] = max(checks["reconstruction_max"], float(np.linalg.norm(np.sort(block_energies)-energies)))
        data[name] = dict(coupling=coupling, energies=energies.tolist(), raw_gaps=gaps.tolist(),
                          sectors=blocks, pooled_normalized_gaps=pooled)
    assert max(checks.values()) < TOL
    maximum = max(max(row["pooled_normalized_gaps"]) for row in data.values())
    edges = np.linspace(0, maximum*1.001, 7)
    mids = (edges[:-1]+edges[1:])/2
    for row in data.values():
        counts, _ = np.histogram(row["pooled_normalized_gaps"], bins=edges)
        density = counts/(len(row["pooled_normalized_gaps"])*np.diff(edges))
        curve_x = np.linspace(mids[0], mids[-1], 300)
        curve = PchipInterpolator(mids, density, extrapolate=False)(curve_x)
        assert counts.sum() == 18 and np.min(curve) > -TOL
        row["histogram_counts"] = counts.tolist()
        row["histogram_density"] = density.tolist()
        row["histogram_pchip_min"] = float(curve.min())

    with (OUT/"spacings.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["coupling", "kind", "sector", "gap_index_1based", "gap", "normalized_gap"])
        for name, row in data.items():
            for i, gap in enumerate(row["raw_gaps"], 1):
                writer.writerow([name, "full_spectrum", "", i, gap, ""])
            for label, block in row["sectors"].items():
                for i, (gap, normalized) in enumerate(zip(block["gaps"], block["normalized_gaps"]), 1):
                    writer.writerow([name, "within_sector", label, i, gap, normalized])

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
    colors = {"0": "tab:blue", "0.96": "tab:orange"}
    for name, row in data.items():
        x = np.arange(1, 20)
        smooth_x = np.linspace(1, 19, 361)
        ax1.plot(smooth_x, PchipInterpolator(x, row["raw_gaps"])(smooth_x), color=colors[name], alpha=.7)
        ax1.plot(x, row["raw_gaps"], "o", ms=3, color=colors[name], label=f"next-nearest {name}")
        ax2.stairs(row["histogram_density"], edges, color=colors[name], alpha=.5)
        ax2.plot(curve_x, PchipInterpolator(mids, row["histogram_density"])(curve_x),
                 color=colors[name], label=f"next-nearest {name}: 18 gaps")
        ax2.plot(mids, row["histogram_density"], ".", color=colors[name])
    sx = np.linspace(0, max(3, edges[-1]), 400)
    ax2.plot(sx, np.exp(-sx), "k--", lw=1, label="Poisson reference")
    ax2.plot(sx, np.pi*sx/2*np.exp(-np.pi*sx*sx/4), "k:", lw=1.5, label="GOE reference")
    ax1.set(xlabel="ordered full-spectrum gap index", ylabel="raw energy gap",
            title="Full-spectrum gaps; PCHIP guide")
    ax2.set(xlabel="within-sector gap / sector mean", ylabel="histogram density",
            title="Reflection sectors; mean-normalized proxy")
    ax1.legend(fontsize=8)
    ax2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT/"spacing.png", dpi=170)
    plt.close(fig)
    files = [Path(__file__), ROOT/"code"/"fermion_sparse_staged_20261204.py"]
    result = dict(status="provisional visualization; mean normalization is not local unfolding",
        command="python calculations/code/fermion_spacing_20261211.py",
        source_sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
        seed=None, tolerance=TOL, versions=dict(python=platform.python_version(), numpy=np.__version__,
            scipy=scipy.__version__, matplotlib=matplotlib.__version__),
        blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"),
        parameters=dict(L=6, N=3, d=20, hopping=1, interaction=1, next_nearest=[0, .96]),
        reflection="occupation reflection with physical fixed-N fermionic reordering sign (-1)^(N(N-1)/2)",
        unfolding="No reliable local unfolding attempted with only 10 levels per reflection sector; each sector's gaps divided by its own global mean, then pooled within sectors only.",
        limitations="Raw full-spectrum gaps include crossings across sectors. Reflection alone may leave additional symmetries; 18 pooled gaps per model cannot establish a spacing distribution or chaos.",
        histogram=dict(edges=edges.tolist(), midpoint_interpolation="PCHIP, no extrapolation; visual guide, not new data",
                       midpoints=mids.tolist(), bins=6, density_normalized=True),
        raw_gap_interpolation="PCHIP through 19 ordered full-spectrum gap values; visual guide, not new levels",
        checks=checks, models=data)
    (OUT/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(dict(dimensions={k:v.shape[1] for k,v in sectors.items()}, checks=checks,
                          histogram_edges=edges.tolist(),
                          models={k:dict(sector_mean_gaps={s:b["mean_raw_gap"] for s,b in v["sectors"].items()},
                                         histogram_counts=v["histogram_counts"]) for k,v in data.items()}), indent=2))


if __name__ == "__main__":
    main()
