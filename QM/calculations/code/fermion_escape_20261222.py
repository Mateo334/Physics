"""C: release the 16 L8 starts of A into two empty free leads."""
from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
import matplotlib.pyplot as plt
from fermion_sparse_staged_20261204 import OUT, hamiltonian

def basis(L):
    return list(combinations(range(L),4))

h0 = hamiltonian(8,4,0).toarray()
core = basis(8)
r = np.array([core.index(tuple(7-j for j in s[::-1])) for s in core])
starts = []
for sign in (1,-1):
    i = np.flatnonzero(np.arange(70)<=r if sign==1 else np.arange(70)<r)
    q = np.eye(70)[:,i]
    q += sign*q[r]
    q /= np.linalg.norm(q,axis=0)
    e,u = np.linalg.eigh(q.T@h0@q)
    unique = np.minimum(np.diff(e,prepend=-np.inf),np.diff(e,append=np.inf))>1e-10
    j = np.argsort(np.where(unique,abs(e-e.mean()),np.inf))[:8]
    x = q@u[:,j]
    assert unique[j].all() and np.max(abs(h0@x-x*e[j]))<1e-10
    starts.append(x)

t = np.linspace(0,4,101)
def run(m):
    states = basis(8+2*m)
    idx = {s:i for i,s in enumerate(states)}
    inside = [idx[tuple(k+m for k in s)] for s in core]
    initial = np.zeros((len(states),16),complex)
    initial[inside] = np.column_stack(starts)
    pos = np.array(states)-m
    dist = np.maximum(0,np.maximum(-pos,pos-7))
    obs = np.array([(dist**2).mean(axis=1),(dist>0).mean(axis=1)])
    free = hamiltonian(8+2*m,4,0)
    free.setdiag(0)
    results = []
    for interaction,g in [(0,0),(1,0),(1,.96)]:
        entries = []
        for col,s in enumerate(states):
            diag = 0
            for i in s:
                if not m<=i<m+8:
                    continue
                diag += interaction*(i+1<m+8 and i+1 in s)
                if i+2<m+8:
                    if i+2 in s:
                        diag += g
                    elif g:
                        dest = tuple(sorted((set(s)-{i})|{i+2}))
                        k = idx[dest]
                        a = g if i+1 in s else -g
                        entries.extend([(k,col,a),(col,k,a)])
            entries.append((col,col,diag))
        rows,cols,data = zip(*entries)
        H = free+coo_matrix((data,(rows,cols)),shape=free.shape).tocsr()
        if interaction:
            assert np.max(abs(H[inside][:,inside]-hamiltonian(8,4,g)))<1e-10
        assert (H-H.T).nnz==0
        psi = initial
        curve = []
        for k in range(len(t)):
            if k:
                psi = expm_multiply(-1j*t[1]*H,psi)
            p = abs(psi)**2
            assert np.max(abs(p.sum(axis=0)-1))<1e-10
            R2,F = obs@p.mean(axis=1)
            npc = 1/(p*p).sum(axis=0)
            dp = 2*(psi.conj()*(H@psi)).imag
            dn = -2*npc**2*(p*dp).sum(axis=0)
            curve.append([np.sqrt(R2),F,npc.mean(),dn.mean()/npc.mean()])
        results.append(curve)
    return np.array(results)

short = run(5)
long = run(7)
assert np.max(abs(long[:,0,[0,1,3]]))<1e-10
assert np.max(abs(np.gradient(np.log(long[:,:,2]),t,axis=1)[:,1:-1]-long[:,1:-1,3]))<.05
prefix = OUT/'fermion_escape_20261222'
with prefix.with_suffix('.csv').open('x') as f:
    np.savetxt(f,np.vstack([np.column_stack((np.full(len(t),m),np.full(len(t),i),t,c))
                            for m,data in [(5,short),(7,long)] for i,c in enumerate(data)]),
               delimiter=',',header='lead,model,time,R,F,Npc,gamma',comments='')
fig,axes = plt.subplots(2,2,figsize=(10,6.6),sharex=True)
for j,(ax,title) in enumerate(zip(axes.flat,['RMS distance outside','Escaped particle fraction',
                                            'Mean participation (log scale)','Growth rate of mean participation'])):
    for i,(label,color) in enumerate(zip(['Free','NN core','NN + NNN core (0.96)'],['#596780','#00877b','#cb4c18'])):
        ax.plot(t,long[i,:,j],label=label,color=color,lw=2)
        ax.plot(t,short[i,:,j],color=color,ls=':',lw=1.2)
    ax.set_title(title)
    ax.grid(alpha=.2)
    if j==2:
        ax.set_yscale('log')
    if j>=2:
        ax.set_xlabel('Time (inverse hopping)')
axes[0,0].legend(frameon=False)
fig.suptitle('Release of four fermions  |  8-site core, 16 starts  |  7 (solid) or 5 (dotted) sites per lead')
fig.tight_layout()
with prefix.with_suffix('.png').open('xb') as f:
    fig.savefig(f,dpi=165)
print(long[:,::25].round(4))
for end in (51,76,101):
    print(t[end-1],abs(long[:,:end]-short[:,:end]).max(axis=(0,1)))
