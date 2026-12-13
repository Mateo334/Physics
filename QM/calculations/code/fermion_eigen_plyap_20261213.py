"""Uninterrupted local phase-kick tangent; no feedback into the dynamics."""
import fermion_readout_fast_20261205 as f
import numpy as np
import csv
from itertools import combinations

d = 70
kick = np.array([0 in c for c in combinations(range(8), 4)], float)
times = np.arange(f.STEPS+1)*f.DT
detectors = f.setup(d, f.NS, f.SEED)[2]
rows = []
for g in (0., .96):
    h = f.hamiltonian(8, 4, g).toarray()
    e, q = np.linalg.eigh(h)
    for j in range(14, 56):
        psi = q[:, j]
        z = -1j*(kick - kick@psi**2)*psi
        w = (np.exp(-1j*np.outer(times, e-e[j]))*(q.T@z))@q.T
        assert np.max(abs(w@psi)) < 1e-10
        assert np.max(abs(np.linalg.norm(w, axis=1)-np.linalg.norm(z))) < 1e-10
        assert np.max(abs(2*((w@q)*(psi@q)).real)) < 1e-10
        P = np.outer(psi, psi)
        root = np.sqrt(f.ALPHA)*np.eye(d)+(np.sqrt(f.ALPHA+f.BETA)-np.sqrt(f.ALPHA))*P
        for draw, (basis, wish) in enumerate(detectors):
            for name in f.FAMILIES[:-1]:
                E = f.effects_for(name, basis, wish)
                a = E@psi
                p = (a@psi).real
                dp = 2*(w@a.conj().T).real
                assert min(p)>0 and np.max(abs(dp.sum(axis=1))) < 1e-10
                if j == 14:
                    pure = (dp/p)@(P@E@P).reshape(len(p), -1)
                    assert np.max(abs(pure)) < 1e-9
                prob = np.linalg.norm(dp, axis=1)
                mixed = f.ALPHA*E.trace(axis1=1,axis2=2).real+f.BETA*p
                coeff = f.BETA*dp/mixed
                recovered = coeff@(root@E@root).reshape(len(p), -1)
                assert np.max(abs(recovered.reshape(-1,d,d).trace(axis1=1,axis2=2))) < 1e-9
                petz = np.linalg.norm(recovered,axis=1)
                for method, v in [('prob',prob),('petz_mixed',petz)]:
                    assert min(v)>1e-12
                    rows.append((g,j,draw,name,method,*np.log(v/v[0])))
with (f.RESULTS/'fermion_eigen_plyap_20261213.csv').open('x',newline='') as file:
    writer = csv.writer(file)
    writer.writerow(['g','index','draw','family','method',*times])
    writer.writerows(rows)
for g in (0., .96):
    for name in f.FAMILIES[:-1]:
        for method in ('prob','petz_mixed'):
            x = np.array([r[5:] for r in rows if (r[0],r[3],r[4])==(g,name,method)])
            print(g,name,method, np.round(np.median(x,axis=0)[::5],3),
                  'positive',sum(x[:,-1]>0))
