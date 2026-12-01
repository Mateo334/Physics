"""Two-start PGA pilot; execute from projects/chaos, refusing output overwrite."""
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq

import canonical_instantaneous_obsen_coefficient as pga

OUT = Path("calculations/results/obsen_random_start_alignment_20261126.json")
SEED = 20261126
ITERATIONS = 1000


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_one(d, rng):
    A, alpha = pga.random_povm(2, rng)
    initial = pga.objective(A, alpha, d)[0]
    status = "iteration limit"
    for step in range(ITERATIONS):
        R, G, g, *_ = pga.objective(A, alpha, d)
        norm = np.sqrt(np.linalg.norm(G)**2 + (d-2)*np.linalg.norm(g)**2)
        eta = min(.4, 2/max(norm, 1e-12))
        for _ in range(25):
            X = pga.project_A(A + eta*G)
            a = pga.simplex(alpha + eta*g)
            trial = pga.objective(X, a, d)
            if trial is not None and trial[0] > R + 1e-12:
                break
            eta *= .5
        else:
            status = "no improving step"
            break
        A, alpha = X, a
    R, G, g, *_ = pga.objective(A, alpha, d)
    p = brentq(lambda x: (2*x-1)*np.log((d-1)*x/(1-x))-2,
               .5, 1-1e-14, xtol=1e-14)
    u = np.array([np.sqrt(p), np.sqrt(1-p)])
    P = np.outer(u, u)
    target = 2*np.sqrt(p*(1-p))*np.log((d-1)*p/(1-p))
    distances = [np.sqrt(np.linalg.norm(A[i]-P)**2
                         + (d-2)*alpha[i]**2) for i in range(2)]
    i = int(np.argmin(distances))
    mineig = min(np.linalg.eigvalsh(A).min(), alpha.min()) if d > 2 else np.linalg.eigvalsh(A).min()
    completeness = np.sqrt(np.linalg.norm(A.sum(axis=0)-np.eye(2))**2
                           + (d-2)*(alpha.sum()-1)**2)
    assert mineig > -1e-8 and completeness < 1e-9
    assert R >= initial-1e-10 and R <= target+1e-7
    return dict(d=d, start_rate=initial, coefficient=R, exact_coefficient=target,
                gap=target-R, p_star=p, selected_outcome=i,
                effect_frobenius_distance=distances[i],
                pair_frobenius_distance=np.sqrt(2)*distances[i],
                effect_overlap=float(np.real(u @ A[i] @ u)),
                projected_gradient_residual=pga.residual(A, alpha, G, g, d),
                min_effect_eigenvalue=float(mineig), completeness_error=completeness,
                status=status, iterations=step+1,
                effect_blocks_real=A.real.tolist(), effect_blocks_imag=A.imag.tolist(),
                complement_weights=alpha.tolist())


def main():
    if OUT.exists():
        raise FileExistsError(OUT)
    rng = np.random.default_rng(SEED)
    rows = [run_one(d, rng) for d in (2, 21) for _ in range(2)]
    summary = dict(status="provisional pilot", seed=SEED, rng="numpy default_rng PCG64",
                   command="python calculations/code/check_obsen_random_start_alignment_20261126.py",
                   m=2, iterations_limit=ITERATIONS, projection_tol=1e-10,
                   residual_step=.03, improvement_threshold=1e-12,
                   python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                   check_script_sha256=digest(__file__), optimizer_sha256=digest(pga.__file__),
                   results=rows)
    with OUT.open("x") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
