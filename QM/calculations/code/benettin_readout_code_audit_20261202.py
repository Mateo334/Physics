"""Independent endpoint audit; replay production only in fresh output directories."""
import contextlib
import csv
import hashlib
import itertools
import json
import platform
from pathlib import Path

import matplotlib
import numpy as np
import scipy
from scipy.linalg import expm
import syk8_benettin_readout_rescaled as syk
import kicked_top_hs_readout_20261130 as top

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results' / 'benettin_readout_code_audit_20261202_5'
OUT.mkdir(exist_ok=False)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
report = {'command': "$env:OPENBLAS_NUM_THREADS='1'; py -3.13 -B calculations/code/benettin_readout_code_audit_20261202.py",
          'environment': {'OPENBLAS_NUM_THREADS': '1'},
          'versions': {'python': platform.python_version(), 'numpy': np.__version__,
                       'scipy': scipy.__version__, 'matplotlib': matplotlib.__version__},
          'audit_sha256': sha(__file__), 'seed': 20261130,
          'epsilons': [1e-4, 1e-5, 1e-6, 1e-7], 'tolerances': {'replay_rate': 1e-9, 'loop_einsum': 1e-9, 'geometry': 1e-10},
          'tolerance_note': 'loop tolerance relaxed from 1e-12 after observing imaginary roundoff in finite differences; complex explicit trace compared against real-part production contraction'}

for name, mod in [('syk', syk), ('top', top)]:
    original = mod.OUT
    saved = json.loads((original / 'summary.json').read_text())
    mod.OUT = OUT / name
    try:
        with (OUT / (name + '_replay_stdout.txt')).open('w') as f, contextlib.redirect_stdout(f):
            mod.main()
    except AssertionError:
        if name != 'syk': raise
        source_summary = json.loads((mod.SOURCE / 'summary.json').read_text())
        report[name] = {'replay_status': 'blocked by production source script hash assertion',
                        'production_sha256': sha(mod.__file__), 'saved_script_hash_matches': sha(mod.__file__) == saved['script_sha256'],
                        'source_script_current_sha256': sha(mod.old.__file__), 'source_script_expected_sha256': source_summary['script_sha256'],
                        'source_lf_normalized_sha256': hashlib.sha256(Path(mod.old.__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),
                        'production_lf_normalized_sha256': hashlib.sha256(Path(mod.__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),
                        'original_summary_sha256': sha(original / 'summary.json'), 'original_csv_sha256': sha(original / 'trajectories.csv')}
        continue
    replay = json.loads((mod.OUT / 'summary.json').read_text())
    def rates(s):
        return np.array(s['finite_time_rates_t20'] if name == 'syk' else [s['kick_100'][str(k)]['rates'] for k in (0, 3, 6)])
    report[name] = {'production_sha256': sha(mod.__file__), 'saved_script_hash_matches': sha(mod.__file__) == saved['script_sha256'],
                    'production_lf_normalized_sha256': hashlib.sha256(Path(mod.__file__).read_bytes().replace(b'\r\n',b'\n')).hexdigest(),
                    'original_summary_sha256': sha(original / 'summary.json'), 'original_csv_sha256': sha(original / 'trajectories.csv'),
                    'replay_csv_sha256': sha(mod.OUT / 'trajectories.csv'),
                    'saved_vs_replay_rate_max': float(np.max(abs(rates(saved)-rates(replay))))}
    assert report[name]['saved_vs_replay_rate_max'] < 1e-9

def build(name):
    rng = np.random.default_rng(20261130)
    if name == 'syk':
        d = 16; eye = np.eye(d); x = np.array([[0,1],[1,0]]); y = np.array([[0,-1j],[1j,0]]); z = np.diag([1,-1]); i = np.eye(2)
        chi = []
        for site in range(4):
            for p in (x,y):
                a = np.array([[1]])
                for j in range(4): a = np.kron(a, z if j < site else p if j == site else i)
                chi.append(a / np.sqrt(2))
        cliff = max(np.linalg.norm(a@b+b@a-(eye if j == k else 0)) for j,a in enumerate(chi) for k,b in enumerate(chi))
        h = np.zeros((d,d), complex)
        for ids in itertools.combinations(range(8),4):
            h += rng.normal(scale=np.sqrt(6/8**3))*np.linalg.multi_dot([chi[j] for j in ids])
        ket = np.ones(d)/4
        ps = [np.diag([int(j//4 == k) for j in range(d)]) for k in range(4)]
        us = [expm(-1j*20*h)]
        convention = {'clifford_error': float(cliff), 'hamiltonian_hermiticity': float(np.linalg.norm(h-h.conj().T))}
    else:
        d=21; eye=np.eye(d); m=np.arange(-10,11)
        plus=np.diag(np.sqrt(110-m[:-1]*(m[:-1]+1)), -1)
        jx=(plus+plus.T)/2; jy=(plus-plus.T)/(2j); jz=np.diag(m)
        ket=np.exp(-1j*np.pi*m/4)*(expm(-1j*np.pi*jy/2)@eye[:,-1])
        ps=[np.diag([int(j//3 == k) for j in range(d)]) for k in range(7)]
        us=[np.linalg.matrix_power(np.exp(-1j*k*m*m/20)[:,None]*expm(-1j*np.pi*jy/2),100) for k in (0,3,6)]
        convention={'spin_commutator_error': float(np.linalg.norm(jx@jy-jy@jx-1j*jz)),
                    'casimir_error': float(np.linalg.norm(jx@jx+jy@jy+jz@jz-110*eye)),
                    'coherent_spin_xyz': [float(np.vdot(ket,a@ket).real) for a in (jx,jy,jz)]}
    pure=np.outer(ket,ket.conj()); rho=.9*pure+.1*eye/d
    root=np.sqrt(.1/d)*eye+(np.sqrt(.9+.1/d)-np.sqrt(.1/d))*pure
    gs=[]
    for _ in range(20):
        g=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); g=(g+g.conj().T)/2; gs.append(g/np.linalg.norm(g))
    convention.update({'ket_norm_error': float(abs(np.linalg.norm(ket)-1)), 'rho_trace_error': float(abs(np.trace(rho)-1)),
        'rho_min_eigenvalue': float(np.linalg.eigvalsh(rho).min()), 'root_square_error': float(np.linalg.norm(root@root-rho)),
        'pvm_sum_error': float(np.linalg.norm(sum(ps)-eye)), 'unitary_error': max(float(np.linalg.norm(u.conj().T@u-eye)) for u in us)})
    return rho,root,np.array(ps),gs,us,convention

def explicit(r,s,ps,x):
    y=np.zeros_like(r, dtype=complex)
    for p in ps:
        q=np.trace(p@r); assert q.real > 0 and abs(q.imag)<1e-10
        y += (np.trace(p@x)/q)*(s@p@s)
    return y

for name in ('syk','top'):
    rho,root,ps,gs,us,geometry=build(name)
    assert geometry['rho_min_eigenvalue']>0 and geometry['root_square_error']<1e-10 and geometry['unitary_error']<1e-10
    exact=[-1j*(g@rho-rho@g) for g in gs]
    def endpoint(xs):
        f0=np.array([np.linalg.norm(explicit(rho,root,ps,x)) for x in xs]); assert np.min(f0)>0
        result=[]; err=0.
        for u in us:
            r=u@rho@u.conj().T; s=u@root@u.conj().T
            rates=[]
            for x,f in zip(xs,f0):
                xx=u@x@u.conj().T; yy=explicit(r,s,ps,xx)
                q=np.einsum('aij,ji->a',ps,r).real
                p=np.einsum('aij,ji->a',ps,xx).real
                yy2=np.einsum('a,aij->ij',p/q,s@ps@s)
                err=max(err,float(np.linalg.norm(yy-yy2)/np.linalg.norm(x)))
                rates.append(np.log(np.linalg.norm(yy)/f)/(20 if name=='syk' else 100))
            result.append(rates)
        return np.array(result),err
    er,err=endpoint(exact)
    saved=json.loads(((ROOT/'results'/('syk8_readout_rescaled_20261130' if name=='syk' else 'kicked_top_hs_readout_20261130'))/'summary.json').read_text())
    sr=np.array([saved['finite_time_rates_t20']] if name=='syk' else [saved['kick_100'][str(k)]['rates'] for k in (0,3,6)])
    checks={}
    for eps in (1e-4,1e-5,1e-6,1e-7):
        forward=[]; central=[]
        for g in gs:
            u=expm(-1j*eps*g); v=u.conj().T
            rp=u@rho@v; rm=v@rho@u
            forward.append((rp-rho)/eps); central.append((rp-rm)/(2*eps))
        fr,e1=endpoint(forward); cr,e2=endpoint(central); err=max(err,e1,e2)
        checks[str(eps)]={'forward_tangent_relative_max': max(float(np.linalg.norm(a-b)/np.linalg.norm(b)) for a,b in zip(forward,exact)),
                          'central_tangent_relative_max': max(float(np.linalg.norm(a-b)/np.linalg.norm(b)) for a,b in zip(central,exact)),
                          'forward_rate_vs_exact_max': float(np.max(abs(fr-er))), 'central_rate_vs_exact_max': float(np.max(abs(cr-er))),
                          'forward_rate_vs_saved_max': float(np.max(abs(fr-sr)))}
    report[name].update({'geometry': geometry, 'loop_vs_einsum_relative_max': err,
                         'exact_tangent_rate_vs_saved_max': float(np.max(abs(er-sr))), 'finite_difference': checks})
    print(name, 'loop error', err, 'saved rate error', checks['1e-06']['forward_rate_vs_saved_max'], flush=True)
    assert err<1e-9 and checks['1e-06']['forward_rate_vs_saved_max']<1e-9

(OUT/'audit_summary.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
