"""Volume-balanced pinching on real traceless Hermitian space."""
import sys
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import eigvals, helmert
from fermion_sparse_staged_20261204 import hamiltonian

out = Path(__file__).resolve().parents[1]/'results'
seed = 20261216


def step(u, x, alpha, beta):
    y = (u@x)@u.conj().T
    i = np.arange(len(u))
    y[...,i,i] *= beta/alpha
    return alpha*y


def dense(u, alpha, beta):
    # HS orthonormal coordinates: Helmert diagonals, real and imaginary pairs.
    d = len(u)
    m = d*d-1
    f = helmert(d)
    i = np.arange(d)
    j,k = np.triu_indices(d,1)
    mat = np.empty((m,m),order='F')
    for lo in range(0,m,64):
        ids = np.arange(lo,min(lo+64,m))
        x = np.zeros((len(ids),d,d),complex)
        diag = ids < d-1
        x[diag] = f[ids[diag],:,None]*np.eye(d)
        a = ids[~diag]-d+1
        b = a%len(j)
        x[~diag,j[b],k[b]] = np.where(a<len(j),1,1j)/np.sqrt(2)
        x[~diag,k[b],j[b]] = x[~diag,j[b],k[b]].conj()
        y = step(u,x,alpha,beta)
        z = np.sqrt(2)*y[:,j,k]
        mat[:,ids] = np.hstack((y[:,i,i].real@f.T,z.real,z.imag)).T
    return mat


def system(L,g,dt,basis):
    h = hamiltonian(L,L//2,g).toarray()
    d = len(h)
    e,v = np.linalg.eigh(h)
    if basis.startswith('random'):
        rng = np.random.default_rng(seed+int(basis[-1]))
        q,_ = np.linalg.qr(rng.normal(size=h.shape)+1j*rng.normal(size=h.shape))
        v = q.conj().T@v
    elif basis=='energy':
        v = np.eye(d)
    elif basis=='identity':
        e *= 0
    u = (v*np.exp(-1j*dt*e))@v.conj().T
    assert np.linalg.norm(u.conj().T@u-np.eye(d)) < 1e-10
    return u,v


def spectrum(L,g,basis):
    dt = .2
    u,v = system(L,g,dt,basis)
    d = len(u)
    a,b = np.exp(dt/d),np.exp(-dt)
    mat = dense(u,a,b)
    if L==4:
        sv = np.linalg.svd(mat,compute_uv=False)
        assert np.max(abs(sv-np.r_[np.full(d*d-d,a),np.full(d-1,b)]))<1e-10
    rates = np.sort(np.log(abs(eigvals(mat,overwrite_a=L>4)))/dt)[::-1]
    assert abs(rates.sum()) < 1e-8 and rates[0] <= 1/d+1e-10
    print(L,g,basis,'max, sum, saturated, positive, quantiles',rates[0],rates.sum(),
          sum(abs(rates-1/d)<1e-10),sum(rates>1e-10),np.quantile(rates,[0,.1,.5,.9]),flush=True)
    data = {'rates':rates}
    if L==4:
        q,_ = np.linalg.qr(np.random.default_rng(seed).normal(size=mat.shape))
        logs = np.zeros(len(mat))
        for n in range(1,10001):
            q,r = np.linalg.qr(mat@q)
            logs += np.log(abs(r.diagonal()))
            if n in (100,1000,10000):
                qr = np.sort(logs/(n*dt))[::-1]
                assert abs(qr.sum())<1e-9
                data[f'qr{n}'] = qr
                print(n,'qr max, worst sorted error',qr[0],max(abs(qr-rates)))
    with (out/f'amplify_{L}_{g}_{basis}_20261216.npz').open('xb') as f:
        np.savez(f,**data)


if __name__=='__main__':
    for g in (0.,.96):
        spectrum(int(sys.argv[1]),g,sys.argv[2])
