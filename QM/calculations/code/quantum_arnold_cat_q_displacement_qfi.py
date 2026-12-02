"""Cat-map QFI for a POST-evolution continuous q-displacement of each state.

rho_n(delta)=exp(-i delta P/hbar) rho_n exp(+i delta P/hbar),
FQ=4 Var(P/hbar); P has branch m/N, m=0,...,N-1. The Weyl POVM is NOT
involved in pure-state quantum Fisher information. No overwrite of results.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from quantum_arnold_cat_obsen_coherent_strips import N,STEPS,Q0,P0,coherent_vacuum,cat_propagator

OUT=Path(__file__).resolve().parents[1]/'results'
STEM='quantum_arnold_cat_N64_post_q_displacement_qfi_30'


def qfi_from_state(psi, generator):
    weight=abs(np.fft.fft(psi,norm='ortho'))**2
    assert abs(weight.sum()-1)<1e-11
    mean=np.dot(generator,weight)
    return 4*float(np.dot(generator**2,weight)-mean**2)


def main():
    OUT.mkdir(exist_ok=True)
    files=[OUT/f'{STEM}.{ext}' for ext in ('png','csv','npz','json')]
    if any(p.exists() for p in files):
        raise FileExistsError('Refusing to overwrite previous QFI results')
    U=cat_propagator()
    q=np.arange(N)
    g=coherent_vacuum()
    psi=np.roll(g,Q0)*np.exp(2j*np.pi*P0*q/N)
    psi/=np.linalg.norm(psi)
    # Position translation psi(q)->psi(q-delta) at delta=integer/N via
    # exp(-i delta G), G=2*pi*m. The branch m=0,...,N-1 fixes a continuous
    # interpolation, not a unique canonical torus momentum observable.
    m=np.arange(N)
    G=2*np.pi*m
    qfi=[];norm_error=0.
    for k in range(STEPS+1):
        norm_error=max(norm_error,abs(np.vdot(psi,psi)-1))
        qfi.append(qfi_from_state(psi,G))
        if k<STEPS:
            psi=U@psi
    qfi=np.array(qfi)
    assert qfi.min()>-1e-9
    # Check that the selected generator reproduces exactly the one-site Weyl
    # translation at delta=1/N (even though intermediate deltas are branch-dependent).
    test=np.roll(g,Q0)*np.exp(2j*np.pi*P0*q/N)
    shifted=np.fft.ifft(np.exp(-1j*G/N)*np.fft.fft(test,norm='ortho'),norm='ortho')
    shift_error=float(np.linalg.norm(shifted-np.roll(test,1)))
    assert shift_error<1e-12
    # Independent finite-difference fidelity-QFI check for a nonsingular small
    # displacement; 4*(1-|<psi|exp(-i eps G)|psi>|²)/eps² -> 4 Var(G).
    p0=abs(np.fft.fft(test,norm='ortho'))**2
    eps=1e-5
    fidelity_qfi=4*(1-abs(np.dot(p0,np.exp(-1j*eps*G)))**2)/eps**2
    check_error=float(abs(fidelity_qfi-qfi[0])/qfi[0])
    assert check_error<1e-5
    fig,ax=plt.subplots(figsize=(10,5))
    ax.plot(np.arange(STEPS+1),qfi,'o-',markersize=3,lw=1.35,
            label=r'$F_Q^{(q)}=4\mathrm{Var}(P/\hbar)$')
    ax.set(xlabel='Complete cat-map iterations n',ylabel=r'QFI for displacement $\delta q$ (unit-torus coordinate)$^{-2}$',
           title=r'Quantum Arnold cat map: post-evolution $q$-displacement QFI ($N=64$)')
    ax.grid(alpha=.3);ax.set_xticks(np.arange(0,STEPS+1,5));ax.legend()
    fig.tight_layout();fig.savefig(files[0],dpi=180);plt.close(fig)
    with files[1].open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['n','QFI_for_post_q_displacement'])
        writer.writerows((k,f'{fq:.12g}') for k,fq in enumerate(qfi))
    np.savez_compressed(files[2],iterations=np.arange(STEPS+1),qfi=qfi,
                        momentum_branch_m=m,translation_generator_eigenvalues=G)
    report={'N':N,'hbar':1/(2*np.pi*N),'classical_map':[[2,1],[1,1]],
            'initial_center':[Q0/N,P0/N],'parameter':'q-displacement delta applied after n iterations',
            'family':'rho_n(delta)=exp(-i delta P/hbar)rho_n exp(i delta P/hbar)',
            'momentum_branch':'P|m>=(m/N)|m>, m=0,...,63, G=P/hbar=2*pi*m',
            'qfi_at_selected_iterations':{str(k):float(qfi[k]) for k in (0,1,2,3,5,10,20,30)},
            'qfi_max':float(qfi.max()),'qfi_min':float(qfi.min()),
            'max_norm_error':float(norm_error),'single_site_translation_error':shift_error,
            'initial_fidelity_qfi_relative_error':check_error,
            'warning':'Post-evolution displacement; torus momentum branch affects continuous-parameter QFI; not time-translation or POVM Fisher information.'}
    files[3].write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    print('Saved:',*[str(f) for f in files],sep='\n')


if __name__=='__main__':
    main()
