"""C, compare at first passage of the same increase in physical participation."""
import sys
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import jv
from fermion_sparse_staged_20261204 import OUT, hamiltonian

def blocks(L):
    states = list(combinations(range(L),L//2))
    idx = {s:i for i,s in enumerate(states)}
    r = np.array([idx[tuple(L-1-i for i in s[::-1])] for s in states])
    h = hamiltonian(L,L//2,0)
    b = hamiltonian(L,L//2,1)-h
    d = b.diagonal()
    b.setdiag(0)
    for sign in (1,-1):
        j = np.flatnonzero(np.arange(len(r))<=r if sign==1 else np.arange(len(r))<r)
        q = np.eye(len(r))[:,j]
        q += sign*q[r]
        q /= np.linalg.norm(q,axis=0)
        yield q,q.T@(h@q),q.T@(b@q),q.T@(d[:,None]*q)

def ratio(sectors,x,y):
    rs = []
    for _,h,b,d in sectors:
        e = np.linalg.eigvalsh(h+x*b+y*d)
        k = len(e)//10
        gaps = np.diff(e[k:-k])
        a = np.minimum(gaps[:-1],gaps[1:])
        z = np.maximum(gaps[:-1],gaps[1:])
        rs.extend(a[z>1e-10]/z[z>1e-10])
    return np.mean(rs)

m = int(sys.argv[1])
L = 8+2*m
sectors = list(blocks(8))
starts = []
for q,h,_,_ in sectors:
    e,u = np.linalg.eigh(h)
    unique = np.minimum(np.diff(e,prepend=-np.inf),np.diff(e,append=np.inf))>1e-10
    j = np.argsort(np.where(unique,abs(e-e.mean()),np.inf))[:8]
    starts.append((q@u)[:,j])
states = list(combinations(range(L),4))
idx = {s:i for i,s in enumerate(states)}
core = range(m,m+8)
inside = [idx[s] for s in combinations(core,4)]
initial = np.zeros((len(states),86))
initial[inside] = np.column_stack(starts+[np.eye(70)])
occ = np.zeros((L,len(states)))
occ[np.array(states).T,np.arange(len(states))] = 1
free = hamiltonian(L,4,0)
free.setdiag(0)
v = np.sum(occ[m:m+7]*occ[m+1:m+8],axis=0)
w = np.sum(occ[m:m+6]*occ[m+2:m+8],axis=0)
edges = []
for k,s in enumerate(states):
    for i in s:
        if i in core and i+2 in core and i+2 not in s:
            dest = tuple(sorted((set(s)-{i})|{i+2}))
            edges.append((k,idx[dest],1 if i+1 in s else -1))
rows,cols,data = zip(*edges)
hop = coo_matrix((data,(rows,cols)),shape=free.shape).tocsr()
hop = hop+hop.T
t = np.linspace(0,2,101)

def evolve(x,y):
    H = free+x*hop
    H.setdiag(v+y*w if y>=0 else np.zeros(len(states)))
    if x==y:
        assert np.max(abs(H[inside][:,inside]-hamiltonian(8,4,x)))<1e-10
    # Real Chebyshev recurrence; absolute row sum bounds the spectral radius.
    scale = abs(H).sum(axis=1).max()
    H = H/scale
    n = np.arange(100)
    coeff = 2*(-1j)**n*jv(n,scale*t[:,None])
    coeff[:,0] *= .5
    assert abs(coeff[:,-4:]).max()<1e-15
    out = np.empty((len(t),86,2))
    for i in range(0,86,16):
        sl = slice(i,i+16)
        a = initial[:,sl].copy()
        poly = np.empty((len(n),*a.shape))
        poly[0],poly[1] = a,H@a
        for k in n[2:]:
            poly[k] = 2*(H@poly[k-1])-poly[k-2]
        p = sum((c[:,s]@poly[s].reshape(len(n)//2,-1))**2 for c,s in
                [(coeff.real,slice(None,None,2)),(coeff.imag,slice(1,None,2))])
        p = p.reshape(len(t),*a.shape)
        assert np.max(abs(p.sum(axis=1)-1))<1e-10
        out[:,sl,0] = 16/np.sum((occ@p)**2,axis=1)
        out[:,sl,1] = 1/np.einsum('tij,tij->tj',p,p)
    return out

grid = [0,.24,.48,.72,.96] if m==5 else [0,.96]
models = [(x,y) for x in grid for y in [-1]+grid]
curves = np.array([evolve(x,y) for x,y in models])
ref = np.loadtxt(OUT/'fermion_escape_20261222.csv',delimiter=',',skiprows=1).reshape(2,3,101,7)
if m==5:
    assert np.max(abs(curves[[0,1,-1],::2,:16,1].mean(axis=2)-ref[0,:,:51,5]))<1e-8
spectra = np.array([ratio(sectors,x,y) if y>=0 else np.nan for x,y in models])
with (OUT/f'matched_20261222_m{m}.npz').open('xb') as f:
    np.savez_compressed(f,t=t,models=models,curves=curves,r=spectra)
