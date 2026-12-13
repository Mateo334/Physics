"""Matched classical coherent-symbol probabilities vs exact scalar pinching; no feedback."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.stats import binom
from top_matched_max_20261207 import n0, frame, classical, theta, phi


def classical_signal(n,v,N):
    # d Bin(N,p)[r]/dp = N (Bin(N-1,p)[r-1] - Bin(N-1,p)[r]), valid also at p=0,1.
    p=np.clip((1+n)/2,0,1)
    b=binom.pmf(np.arange(N)[None,:],N-1,p[:,None])
    deriv=-np.diff(np.pad(b,((0,0),(1,1))),axis=1)*N/6
    return (deriv[:,:,None]*v[:,None,:]).reshape(-1,2)


def run(j,k):
    m=np.arange(-j,j+1); N=2*j
    plus=np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)),-1)
    spin=np.array([(plus+plus.T)/2,(plus-plus.T)/(2j),np.diag(m)])
    bases=[np.linalg.eigh(s)[1] for s in spin]
    signal=lambda x:np.concatenate([np.diagonal(q.conj().T@x@q,axis1=1,axis2=2).real.T/3 for q in bases])
    psi=np.exp(-1j*phi*m)*expm(-1j*theta*spin[1])[:,-1]
    proj=np.outer(psi,psi.conj())
    g=np.einsum('ai,ijk->ajk',np.cross(n0,frame.T),spin)
    x=-.8j*(g@proj-proj@g)
    u=np.exp(-1j*k*m*m/(2*j))[:,None]*expm(-.5j*np.pi*spin[1])
    n,v=n0.copy(),frame.copy()
    initial=.8*classical_signal(n,v,N)
    assert np.max(abs(initial-signal(x)))<1e-11
    G=initial.T@initial
    assert eigvalsh(G)[0]>1e-8
    rate=lambda a,t:.5*np.log(eigvalsh(a.T@a,G)[-1])/t
    ell=0.;rows=[]
    for t in range(1,4097):
        n,v=classical(n,v,k); n/=np.linalg.norm(n);v-=np.outer(n,n@v)
        scale=np.linalg.svd(v,compute_uv=False)[0];v/=scale;ell+=np.log(scale)
        if t<=64:
            x=u@x@u.conj().T
        if t in (1,2,4,8,16,32,64,256,1024,4096):
            c=ell/t+rate(.8*classical_signal(n,v,N),t)
            q=rate(signal(x),t) if t<=64 else None
            if k==0: assert abs(c)<1e-10 and (q is None or abs(q)<1e-10)
            rows.append((j,k,t,ell/t,c,q))
    return rows


if __name__=='__main__':
    rows=[row for j in (10,20,40) for k in (0,2.01,6) for row in run(j,k)]
    with Path('calculations/results/top_classical_probability_20261208.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(('j','k','kicks','classical_tangent','classical_probability','quantum_scalar_pinching'));w.writerows(rows)
