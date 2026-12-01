"""Visibility of an initially off-diagonal azimuth tangent in Jz populations."""
import csv
import numpy as np
from scipy.linalg import expm
from kicked_top_instantaneous_povm_pga import spin, J, D, OUT

m, jy, psi = spin()
rho = .8*np.outer(psi, psi.conj()) + .2*np.eye(D)/D
x = -1j*(m[:, None]-m)*rho
assert np.max(abs(x.diagonal())) == 0
norm = np.abs(np.linalg.eigvalsh(x)).sum()
r = expm(-1j*np.pi*jy/2)
eps = 1e-5
with (OUT/'mixed_top_diagonal.csv').open('w', newline='') as f:
    w = csv.writer(f)
    w.writerow(('k','kick','population_visibility'))
    for k in (0, 1, 2, 3, 4, 6):
        u = np.exp(-1j*k*m*m/(2*J))[:, None]*r
        y = x.copy()
        plus, minus = [psi*np.exp(-1j*s*eps*m) for s in (1,-1)]
        v = []
        for n in range(1001):
            dp = y.diagonal().real
            fd = .8*(abs(plus)**2-abs(minus)**2)/(2*eps)
            assert max(abs(dp-fd)) < 2e-8 and abs(sum(dp)) < 1e-10
            v.append(abs(dp).sum()/norm)
            assert v[-1] <= 1+1e-10
            if k == 0 and n%4 == 0:
                assert v[-1] < 1e-10
            w.writerow((k,n,v[-1]))
            y = u@y@u.conj().T
            plus, minus = u@plus, u@minus
        print(k, *(round(a,5) for a in (v[1],v[2],v[10],np.mean(v[1:]),max(v))))
