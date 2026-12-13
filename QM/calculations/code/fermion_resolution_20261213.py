"""Add lambda H_NN to H(.96), dividing by 1+lambda to compare local spacings."""
import csv
import fermion_spacing_10k_80bins_20261211 as chain
import numpy as np
from scipy.special import ndtr

old = chain.OUT
out = old.parent / "fermion_resolution_20261213"
out.mkdir(exist_ok=True)
chain.OUT = out
rows = []
for g in (.96, .24, .06, .015, 0.0):
    folder = old if g in (0., .96) else out
    path = folder / f"spectrum_{g}_+1.npz"
    if not path.exists():
        assert folder == out
        chain.worker(g, 1)
    e = np.load(path)["energies"]
    assert len(e) == 5346 and np.all(np.diff(e) >= 0)
    k = len(e)//10
    e = e[k:-k]
    gaps = np.diff(e)
    lo = np.minimum(gaps[:-1], gaps[1:])
    hi = np.maximum(gaps[:-1], gaps[1:])
    ok = hi > chain.ZERO
    r = np.mean(lo[ok]/hi[ok])
    for degree in (3, 5):
        rank = np.polynomial.Polynomial.fit(e, np.arange(len(e)), degree)
        s = np.diff(rank(e))
        assert s.min() >= -1e-10 and abs(s.mean()-1) < .02
        for sigma in (.1, .2, .4):
            p = ndtr(np.maximum(s, 0)/(2*sigma))
            row = (round(.96/g-1, 6) if g else np.inf, g, degree, sigma,
                   len(s), r, p.mean(), np.mean(p > .9))
            rows.append(row)
            if sigma == .2 and degree == 3:
                print(row, flush=True)
with (out/"summary.csv").open("x", newline="") as f:
    w = csv.writer(f)
    w.writerow("lambda,g,degree,sigma,gaps,r,mean_success,fraction_above_90".split(","))
    w.writerows(rows)
