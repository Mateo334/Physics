"""Largest stretch of the same two preparation directions; run from projects/chaos."""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm

theta, phi = 1.1, .7
times = (1, 4, 8, 16, 32, 64)
n0 = np.array([np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)])
ep = np.array([-np.sin(phi), np.cos(phi), 0.])
frame = np.column_stack((np.cross(ep, n0), ep))
rot = np.array([[0., 0., 1.], [0., 1., 0.], [-1., 0., 0.]])


def classical(n, v, k):
    p, w = rot@n, rot@v
    c, s = np.cos(k*p[2]), np.sin(k*p[2])
    twist = np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])
    return twist@p, twist@(w + k*np.outer([-p[1], p[0], 0.], w[2]))


def classical_rates(k):
    n, v, logscale, rates = n0.copy(), frame.copy(), 0., {}
    eps = 1e-6
    for i in range(2):
        x = frame[:, i]
        ends = [classical(n*np.cos(eps)+sign*x*np.sin(eps), v, k)[0] for sign in (1,-1)]
        assert np.linalg.norm((ends[0]-ends[1])/(2*eps)-classical(n,v,k)[1][:, i]) < 2e-8
    for t in range(1, 4097):
        n, v = classical(n, v, k)
        n /= np.linalg.norm(n)
        v -= np.outer(n, n@v)  # Remove radial roundoff; both columns keep the same scale.
        gain = np.linalg.svd(v, compute_uv=False)[0]
        v /= gain
        logscale += np.log(gain)
        if t in times+(256,1024,4096):
            rates[t] = logscale/t
    return rates


def stretch(x):
    # Columns are images of two real, orthonormal tangent directions in HS geometry.
    b = x.reshape(2,-1)
    return np.sqrt(np.linalg.eigvalsh((b.conj()@b.T).real)[-1])


def quantum(j, k):
    m = np.arange(-j,j+1)
    d = len(m)
    plus = np.diag(np.sqrt((j-m[:-1])*(j+m[:-1]+1)), -1)
    spin = np.array([(plus+plus.T)/2, (plus-plus.T)/(2j), np.diag(m)])  # 2j here is Python's 2*i.
    ry = lambda angle: expm(-1j*angle*spin[1])
    psi = np.exp(-1j*phi*m)*ry(theta)[:, -1]
    assert np.max(abs(np.einsum('i,aij,j->a',psi.conj(),spin,psi)/j-n0)) < 1e-11
    u = np.exp(-1j*k*m*m/(2*j))[:,None]*ry(np.pi/2)
    proj = np.outer(psi,psi.conj())
    gens = np.einsum('ai,ijk->ajk',np.cross(n0,frame.T),spin)
    x = -.8j*(gens@proj-proj@gens)/(.8*np.sqrt(j))
    assert np.max(abs(x.reshape(2,-1).conj()@x.reshape(2,-1).T-np.eye(2))) < 1e-11
    modes = ('pinch_feedback','petz_feedback','pinch_endpoint','petz_endpoint')
    tangents = {mode:x.copy() for mode in modes}
    logs = dict.fromkeys(modes,0.)
    out = {}
    for t in range(1,max(times)+1):
        psi = u@psi
        assert abs(np.linalg.norm(psi)-1)<1e-11
        proj = np.outer(psi,psi.conj())
        alpha = .2/d
        root = np.sqrt(alpha)*np.eye(d)+(np.sqrt(alpha+.8)-np.sqrt(alpha))*proj
        p = alpha+.8*abs(psi)**2
        current = {}
        for mode, old in tangents.items():
            evolved = u@old@u.conj().T
            dx = np.diagonal(evolved,axis1=1,axis2=2).real.copy()
            dx -= dx.mean(axis=1)[:,None]  # Enforce exact trace-zero condition against roundoff.
            if mode.startswith('pinch'):
                y = np.array([np.diag(row) for row in dx])
            else:
                y = (root[None,:,:]*(dx/p)[:,None,:])@root
            g = stretch(y)
            assert g>1e-14
            if mode.endswith('feedback'):
                logs[mode] += np.log(g)
                tangents[mode] = y/g  # A common factor preserves the maximization over the initial plane.
                current[mode] = logs[mode]/t
            else:
                tangents[mode] = evolved
                current[mode] = np.log(g)/t  # Physical HS input norm; not an initial-visibility denominator.
        if t in times:
            out[t] = current
    return out


if __name__ == '__main__':
    result = dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  seed=None, theta=theta, phi=phi, times=times, classical={}, quantum={})
    for k in (0,6):
        result['classical'][k] = classical_rates(k)
        result['quantum'][k] = {j:quantum(j,k) for j in (5,10,20)}
    with Path('calculations/results/top_matched_max_20261207.json').open('x') as f:
        json.dump(result,f,indent=2)
