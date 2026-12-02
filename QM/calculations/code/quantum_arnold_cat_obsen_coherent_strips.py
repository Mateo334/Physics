"""Fixed coherent-state strip POVM and observational entropy for the quantum cat.

An exact finite-Weyl coherent POVM replaces the torus coherent-state integral
by its N-by-N grid quadrature. No measurement backaction is applied.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT=Path(__file__).resolve().parents[1]/'results'
STEM='quantum_arnold_cat_N64_four_qstrips_isotropic_coherent_obsen_30'
N=64;M=4;STEPS=30
Q0=P0=N//4


def coherent_vacuum():
    q=np.arange(N)/N
    # |g(q)|² ~ exp(-2*pi*N*q²), hence Var(q)=hbar/2=1/(4*pi*N).
    g=sum(np.exp(-np.pi*N*(q+k)**2) for k in range(-2,3))
    g=np.asarray(g,complex)
    return g/np.linalg.norm(g)


def cat_propagator():
    # A=[[2,1],[1,1]], even-N Fresnel kernel (Allocca et al., arXiv:2506.10067v2,
    # quantum cat-map details). Output Q, input Q': (Q²-2QQ'+2Q'²)/2.
    Q=np.arange(N,dtype=float)
    U=np.exp(1j*np.pi/N*(Q[:,None]**2-2*Q[:,None]*Q[None,:]
                        +2*Q[None,:]**2))/np.sqrt(N)
    assert np.linalg.norm(U.conj().T@U-np.eye(N))<1e-11
    return U


def strip_povm(g):
    # |a,b>=Z^b X^a|g>, q(a,b)=(a/N,b/N).  E_i=(1/N)sum_{a in Ai,b}|a,b><a,b|.
    # Summing over all b exactly removes q!=q' matrix elements.
    effects=np.empty((M,N))
    for i in range(M):
        effects[i]=sum(abs(np.roll(g,a))**2 for a in range(i*N//M,(i+1)*N//M))
    assert np.max(abs(effects.sum(axis=0)-1))<1e-12
    assert np.min(effects)>0
    assert np.allclose(effects.sum(axis=1),N/M,atol=1e-12)
    # Independently verify the one-a momentum twirl against the derived diagonal.
    h=np.roll(g,3)
    grid=np.arange(N)
    family=np.exp(2j*np.pi*grid[:,None]*grid[None,:]/N)*h[None,:]
    direct=family.T@family.conj()/N
    assert np.linalg.norm(direct-np.diag(abs(h)**2))<1e-12
    return effects


def main():
    OUT.mkdir(exist_ok=True)
    paths=[OUT/f'{STEM}.{ext}' for ext in ('png','csv','npz','json')]
    if any(p.exists() for p in paths):
        raise FileExistsError('Refusing to overwrite existing cat-map data')
    g=coherent_vacuum();U=cat_propagator();E=strip_povm(g)
    q=np.arange(N)
    psi=np.roll(g,Q0)*np.exp(2j*np.pi*P0*q/N)
    psi/=np.linalg.norm(psi)
    probability=[];S=[];norm_errors=[]
    for n in range(STEPS+1):
        norm_errors.append(abs(np.vdot(psi,psi).real-1))
        p=E@abs(psi)**2
        assert np.min(p)>0 and abs(p.sum()-1)<1e-11
        V=E.sum(axis=1)
        entropy=float(-p@(np.log(p)-np.log(V)))
        assert -1e-10<=entropy<=np.log(N)+1e-10
        probability.append(p);S.append(entropy)
        if n<STEPS:
            psi=U@psi
    S=np.array(S);probability=np.array(probability)
    n=np.arange(STEPS+1)
    fig,ax=plt.subplots(figsize=(10,5))
    ax.plot(n,S,'o-',markersize=3,lw=1.3,label=r'$S_{\rm obs}$, fixed four-strip POVM')
    ax.axhline(np.log(N),ls='--',color='0.5',label=r'$\log 64$')
    ax.set(xlabel='Complete cat-map iterations n',ylabel='Observational entropy (nats)',
           title=r'Quantum Arnold cat map: coherent-state $q$-strip POVM ($N=64$)')
    ax.set_xticks(np.arange(0,STEPS+1,5));ax.grid(alpha=.3);ax.legend()
    fig.tight_layout();fig.savefig(paths[0],dpi=180);plt.close(fig)
    with paths[1].open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['n','S_obs_nats']+[f'p_{i+1}' for i in range(M)])
        for k in range(STEPS+1):
            writer.writerow([k,f'{S[k]:.12g}']+[f'{x:.12g}' for x in probability[k]])
    np.savez_compressed(paths[2],iterations=n,entropy=S,probabilities=probability,
                        effects_diagonal=E,coherent_fiducial=g,unitary=U)
    summary={'N':N,'classical_map':[[2,1],[1,1]],'hbar':1/(2*np.pi*N),
             'initial_center':[Q0/N,P0/N],'m':M,'partition':'four equal vertical q strips',
             'povm':'discrete torus Weyl-coherent quadrature E_i=(1/N)sum_(a,b) in Ai |a,b><a,b|',
             'effects_volume':E.sum(axis=1).tolist(),'entropy_nats':S.tolist(),
             'initial_entropy':float(S[0]),'final_entropy':float(S[-1]),
             'entropy_min':float(S.min()),'entropy_max':float(S.max()),
             'unitarity_frobenius_error':float(np.linalg.norm(U.conj().T@U-np.eye(N))),
             'max_povm_sum_error':float(np.max(abs(E.sum(axis=0)-1))),
             'max_state_norm_error':float(max(norm_errors)),
             'classical_initial_center_period':'3 iterations: A^3(1/4,1/4)=(1/4,1/4) modulo 1',
             'reference_url':'https://arxiv.org/html/2506.10067v2'}
    paths[3].write_text(json.dumps(summary,indent=2))
    print(json.dumps({k:v for k,v in summary.items() if k!='entropy_nats'},indent=2))
    print('saved',*[str(p) for p in paths],sep='\n')


if __name__=='__main__':
    main()
