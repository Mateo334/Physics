"""Plot absolute probability-tangent norms per unit angular displacement, not rates."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm
from top_classical_probability_20261208 import classical_signal, classical, frame, n0, theta, phi

j=20
m=np.arange(-j,j+1)
plus=np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)),-1)
spin=np.array([(plus+plus.T)/2,(plus-plus.T)/(2j),np.diag(m)])
bases=[np.linalg.eigh(s)[1] for s in spin]
rot=expm(-.5j*np.pi*spin[1])
psi=np.exp(-1j*phi*m)*expm(-1j*theta*spin[1])[:,-1]
proj=np.outer(psi,psi.conj())
gens=np.einsum('ai,ijk->ajk',np.cross(n0,frame.T),spin)
x0=-.8j*(gens@proj-proj@gens)
out=Path('calculations/results')
fig,axes=plt.subplots(2,3,figsize=(12,6.6),sharex=True)
rows=[]
for col,(k,title) in enumerate([(0,'Integrable'),(2.01,'Near crossover'),(6,'Chaotic orbit')]):
    n,v,x=n0.copy(),frame.copy(),x0.copy()
    u=np.exp(-1j*k*m*m/(2*j))[:,None]*rot
    c,q=[],[]
    for t in range(65):
        dc=.8*classical_signal(n,v,2*j)
        dq=np.concatenate([np.diagonal(b.conj().T@x@b,axis1=1,axis2=2).real.T/3 for b in bases])
        if t==0: assert np.max(abs(dc-dq))<1e-11
        c.append(np.linalg.norm(dc,axis=0));q.append(np.linalg.norm(dq,axis=0))
        rows.append((k,t,*c[-1],*q[-1]))
        if k==0: assert np.max(abs(c[-1]-q[-1]))<1e-11
        n,v=classical(n,v,k);n/=np.linalg.norm(n);v-=np.outer(n,n@v)
        x=u@x@u.conj().T
    for a in range(2):
        ax=axes[a,col]
        ax.semilogy(range(65),np.array(c)[:,a],label='Classical',color='#145da0',lw=2)
        ax.semilogy(range(65),np.array(q)[:,a],label='Quantum',color='#bd4314',ls='--',lw=1.6)
        if k==0: ax.set_ylim(.1,1)
        ax.grid(alpha=.22);ax.set_xlim(0,64)
        if a==0: ax.set_title(f'{title} · k = {k}')
        if a==1: ax.set_xlabel('Kick')
        if col==0: ax.set_ylabel(('Polar' if a==0 else 'Azimuthal')+' tangent\nProbability norm')
fig.suptitle('Probability response per unit initial angular displacement · spin 20')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='lower center',ncol=2)
fig.tight_layout(rect=(0,.06,1,.95))
fig.savefig(out/'top_probability_norms_j20.png',dpi=180)
with (out/'top_probability_norms_j20.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(('k','kick','classical_polar','classical_azimuth_unit','quantum_polar','quantum_azimuth_unit'));w.writerows(rows)
