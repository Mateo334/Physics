"""Phase-only pure-state perturbation in even-parity SYK; project-root invocation."""
import csv
from itertools import combinations
from math import factorial
from pathlib import Path
import numpy as np
from four_model_setup import majorana

N = 16
basis = [b for b in range(1 << (N//2)) if b.bit_count()%2 == 0]
idx = {b:i for i,b in enumerate(basis)}
times = np.arange(1001)/10
out = Path(__file__).resolve().parents[1]/'results'/'pure_syk_diagonal.csv'
with out.open('w',newline='') as f:
    rows = csv.writer(f)
    rows.writerow(('q','seed','time_rms','visibility','raw_rms'))
    for q in (2,4):
        for seed in (20261118,20261119,20261120):
            rng = np.random.default_rng(seed)
            h = np.zeros((len(basis),len(basis)),complex)
            for sites in combinations(range(N),q):
                a = rng.normal(scale=np.sqrt(factorial(q-1)/N**(q-1)))
                for col,b in enumerate(basis):
                    z = a*(1j if q==2 else 1)
                    for site in reversed(sites):
                        b,c = majorana(site,b)
                        z *= c
                    h[idx[b],col] += z
            assert np.max(abs(h-h.conj().T)) < 1e-12
            e,v = np.linalg.eigh(h)
            width = e.std()
            phase = np.exp(-1j*np.outer((e-e.mean())/width,times))
            A,B = [v@(v[row,:].conj()[:,None]*phase) for row in (idx[0],idx[3])]
            dp = -(A.conj()*B).imag
            eps = 1e-5
            fd = (abs(A+np.exp(1j*eps)*B)**2-abs(A+np.exp(-1j*eps)*B)**2)/(4*eps)
            vis = np.sum(abs(dp),axis=0)
            assert np.max(abs(dp-fd)) < 1e-9 and np.max(abs(dp.sum(axis=0))) < 1e-12
            assert vis[0] < 1e-12 and max(vis) <= 1+1e-12
            rows.writerows((q,seed,t,x,width) for t,x in zip(times,vis))
            print(q,seed,*(round(x,5) for x in [vis[1],vis[10],vis[50],vis[200:].mean()]))
