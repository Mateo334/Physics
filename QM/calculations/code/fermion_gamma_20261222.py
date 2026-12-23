"""Paper A survival fits; run from projects/chaos with L and dt."""
import csv
import sys
import numpy as np
from fermion_sparse_staged_20261204 import hamiltonian, OUT

L, dt = int(sys.argv[1]), float(sys.argv[2])
t = np.arange(0, 20 + dt/2, dt)
h = hamiltonian(L, L//2, 0).toarray()
b = hamiltonian(L, L//2, 1).toarray() - h
v = np.diag(np.diag(b))
sectors = []
# Reflection reverses the order of sites, not the combinations list.
from itertools import combinations
states = list(combinations(range(L), L//2))
idx = {s:i for i,s in enumerate(states)}
r = np.array([idx[tuple(L-1-j for j in s[::-1])] for s in states])
assert np.array_equal(h[r][:,r], h) and np.array_equal(b[r][:,r], b)
for sign in [1,-1]:
    i = np.flatnonzero(np.arange(len(r)) <= r if sign==1 else np.arange(len(r)) < r)
    q = np.eye(len(r))[:,i]
    q += sign*q[r]
    q /= np.linalg.norm(q, axis=0)
    e,u = np.linalg.eigh(q.T@h@q)
    unique = np.minimum(np.diff(e,prepend=-np.inf),np.diff(e,append=np.inf))>1e-10
    print(sign,len(e),unique.sum())
    u = q@u
    sectors.append((e, u.T@(b-v)@u, u.T@v@u,unique))

def scan(x,y):
    ws, ns, floors, variances = [], [], [], []
    for e,a,d,unique in sectors:
        j = np.argsort(np.where(unique,abs(e-e.mean()),np.inf))[:8]
        assert unique[j].all()
        m = x*a+y*d
        variances.extend((np.sum(m*m,axis=0)-np.diag(m)**2)[j])
        E,U = np.linalg.eigh(np.diag(e)+m)
        assert not (x or y) or np.min(np.diff(E)) > 1e-10
        weights = U[j]**2
        floors.extend(np.sum(weights**2,axis=1))
        ws.extend(abs(weights@np.exp(-1j*np.outer(E,t)))**2)
        ns.append((E,U,j))
    w = np.mean(ws,axis=0)
    floor = np.mean(floors)
    row = [x,y,np.sqrt(np.mean(variances)),floor]
    if not (x or y):
        assert np.max(abs(w-1)) < 1e-10
        return row+[0,np.nan,np.nan,np.nan,np.nan]
    z = (w-floor)/(1-floor)
    if z.min() > .2:
        return row+[np.nan]*5
    lo,mid,hi = [np.flatnonzero(z<=c)[0] for c in (.8,.4,.2)]
    assert lo+3 <= mid <= hi-3
    s = slice(lo,hi+1)
    p = []
    for E,U,j in ns:
        amp = U @ (U[j].T[:,:,None]*np.exp(-1j*np.outer(E,t[s]))[:,None,:]).reshape(len(E),-1)
        assert np.max(abs(np.sum(abs(amp)**2,axis=0)-1)) < 1e-10
        p.extend((1/np.sum(abs(amp)**4,axis=0)).reshape(len(j),-1))
    def rate(i,k):
        return -np.polyfit(t[i:k+1],np.log(z[i:k+1]),1)[0]
    g = rate(lo,hi)
    slope = np.polyfit(t[s],np.log(np.mean(p,axis=0)),1)[0]
    return row+[g,rate(mid,hi)/rate(lo,mid),slope/(2*g),t[lo],t[hi]]

grid = [0,.12,.24,.48,.72,.96]
rows = [scan(x,y) for x in grid for y in grid]
with (OUT/f'gamma_20261222_L{L}_{dt}.csv').open('x',newline='') as f:
    out = csv.writer(f)
    out.writerow('tp Vp rms_sigma floor gamma late_over_early npc_over_2gamma start stop'.split())
    out.writerows(rows)
for row in rows:
    if row[0]==row[1] or set(row[:2])=={0,.96}:
        print(np.round(row,4))
