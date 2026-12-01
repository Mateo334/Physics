"""Stroboscopic directional Benettin test; run from projects/chaos."""
import csv
import numpy as np
from scipy.linalg import expm
from kicked_top_instantaneous_povm_pga import spin, classical, J, D, PHI, OUT, herm

m, jy, psi = spin()
rot = expm(-1j*np.pi*jy/2)
phase = np.exp(-1j*PHI*m)
gen = phase[:, None]*jy*phase.conj()  # changes the coherent-state polar angle
rho = .8*np.outer(psi, psi.conj()) + .2*np.eye(D)/D
x0 = -1j*(gen@rho-rho@gen)
root0 = np.sqrt(.2/D)*np.eye(D) + (
    np.sqrt(.8+.2/D)-np.sqrt(.2/D))*np.outer(psi, psi.conj())

def tn(a):
    return np.abs(np.linalg.eigvalsh(herm(a))).sum()

def reconstruct(s, x):
    q = np.sum(np.abs(s)**2, axis=0)
    assert q.min() >= .2/D-1e-11
    return (s*(x.diagonal().real/q))@s

out = OUT/'mixed_top_reconstruction.csv'
with out.open('w', newline='') as f:
    rows = csv.writer(f)
    rows.writerow(('k','kick','visibility','log_gain','readout_rate','classical_rate_at_checkpoint'))
    for k in (0, 1, 2, 3, 4, 6):
        u = np.exp(-1j*k*m*m/(2*J))[:, None]*rot
        classical_rates = dict(classical(k, steps=1000))
        s, x = root0.copy(), x0.copy()
        y0 = tn(reconstruct(s,x))
        x /= y0
        total = 0.
        for n in range(1,1001):
            s = herm(u@s@u.conj().T)
            x = herm(u@x@u.conj().T)
            gain = tn(reconstruct(s,x))
            assert gain > 1e-12
            vis = gain/tn(x)
            assert vis <= 1+1e-10
            total += np.log(gain)
            x /= gain
            assert abs(total-np.log(vis*tn(x0)/y0)) < 1e-9
            if k == 0 and n%4 == 0:
                assert abs(total) < 1e-9
            rows.writerow((k,n,vis,np.log(gain),total/n,classical_rates.get(n,'')))
            if n in (1, 4, 10, 100, 1000):
                print(k,n,round(total/n,7),classical_rates.get(n,''))
