"""Matched angular plane; readout-only pinching and separate Petz feedback."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh
from top_matched_max_20261207 import n0, frame, classical, theta, phi


def gram(x):
    a = x.reshape(2,-1)
    return (a.conj()@a.T).real


def run(k,j):
    m=np.arange(-j,j+1)
    d=len(m)
    plus=np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)),-1)
    spin=np.array([(plus+plus.T)/2,(plus-plus.T)/(2j),np.diag(m)])
    rot=expm(-.5j*np.pi*spin[1])
    u=np.exp(-1j*k*m*m/(2*j))[:,None]*rot
    psi=np.exp(-1j*phi*m)*expm(-1j*theta*spin[1])[:,-1]
    gen=np.einsum('ai,ijk->ajk',np.cross(n0,frame.T),spin)
    proj=np.outer(psi,psi.conj())
    x=-1j*(gen@proj-proj@gen)/np.sqrt(j)
    assert np.max(abs(gram(x)-np.eye(2)))<1e-11
    y=x.copy()
    diag=lambda b:np.diagonal(b,axis1=1,axis2=2).real
    # Two distinct readouts of the same untouched tangent, not sequential pinchings.
    visible=lambda b:gram(diag(b))+gram(diag(rot.conj().T@b@rot))
    initial=visible(x)
    assert eigvalsh(initial)[0]>1e-8
    n,v=n0.copy(),frame.copy()
    logc=logp=0.
    row=dict(k=k,j=j)
    for t in range(1,4097):
        n,v=classical(n,v,k)
        n/=np.linalg.norm(n)
        v-=np.outer(n,n@v)
        g=np.linalg.svd(v,compute_uv=False)[0]
        v/=g
        logc+=np.log(g)
        if t in (16,64,256,1024,4096):
            row[f'classical_{t}']=logc/t
        if t<=64:
            psi=u@psi
            x=u@x@u.conj().T  # No pinching feedback.
            z=diag(u@y@u.conj().T).copy()
            z-=z.mean(axis=1)[:,None]
            a=.2/d
            root=np.sqrt(a)*np.eye(d)+(np.sqrt(a+.8)-np.sqrt(a))*np.outer(psi,psi.conj())
            y=(root[None,:,:]*(z/(a+.8*abs(psi)**2))[:,None,:])@root
            g=np.sqrt(eigvalsh(gram(y))[-1])
            assert g>1e-12
            y/=g
            logp+=np.log(g)
            if t in (16,64):
                row[f'z_physical_{t}']=.5*np.log(eigvalsh(gram(diag(x)))[-1])/t
                row[f'zx_visible_{t}']=.5*np.log(eigvalsh(visible(x),initial)[-1])/t
                row[f'petz_feedback_{t}']=logp/t
    if k==0:
        assert abs(row['zx_visible_64'])<1e-11 and abs(row['classical_4096'])<1e-11
    return row


if __name__=='__main__':
    rows=[run(i/10,10) for i in range(61)]
    with Path('calculations/results/top_boundary_20261207.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
