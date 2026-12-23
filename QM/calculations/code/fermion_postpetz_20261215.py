"""Petz feedback followed by two-block spectral pinching of the tangent."""
import csv
from fermion_adaptive_20261214 import (np, RESULTS, setup, SEED, DT, STEPS, eye,
                                       ALPHA, BETA, hamiltonian, detector)


def trajectory(u, psi, z, kind, frozen):
    x = -1j*(np.outer(z, psi.conj())-np.outer(psi, z.conj()))/np.sqrt(2)
    log_gain = 0.
    for k in range(STEPS+1):
        if k:
            psi, x = u@psi, u@x@u.conj().T
        p = np.outer(psi, psi.conj())
        rho = ALPHA*eye + BETA*p
        root = np.sqrt(ALPHA)*(eye-p) + np.sqrt(ALPHA+BETA)*p
        if not k or not frozen:
            q, labels = detector(kind, rho)
        prob = np.bincount(labels, weights=np.diag(q.conj().T@rho@q).real)
        dx = np.bincount(labels, weights=np.diag(q.conj().T@x@q).real)
        assert min(prob)>0 and abs(prob.sum()-1)<1e-9 and abs(dx.sum())<1e-9
        r = root@q
        y = (r*(dx/prob)[labels])@r.conj().T
        assert abs(y.trace()) < 1e-9
        y -= y.trace().real*rho
        out = p@y@p + (eye-p)@y@(eye-p)
        gain, before = np.linalg.norm(out), np.linalg.norm(y)
        assert 1e-12 < gain <= before+1e-9
        assert np.linalg.norm(p@out-out@p) < 1e-9 and abs(out.trace()) < 1e-9
        if not k:
            baseline = gain
            assert np.linalg.norm(p@x@p+(eye-p)@x@(eye-p)) < 1e-9
            continue
        x = out/gain
        log_gain += np.log(gain)
        yield k, before, gain, log_gain, log_gain-np.log(baseline)


if __name__ == '__main__':
    states, tangents, _ = setup(70, 100, SEED)
    old = np.loadtxt(RESULTS/'fermion_adaptive_20261214.csv', delimiter=',',
                     skiprows=1, usecols=8).reshape(2,2,2,32,STEPS)
    rows = []
    for m, g in enumerate((0., .96)):
        e, v = np.linalg.eigh(hamiltonian(8,4,g).toarray())
        u = (v*np.exp(-1j*DT*e))@v.T
        for j, kind in enumerate(('pair','field')):
            for frozen in (False, True):
                samples = []
                for i, (psi, z) in enumerate(zip(states[:32], tangents[:32])):
                    a = np.array(list(trajectory(u, psi, z, kind, frozen)))
                    assert abs(a[0,1]-old[m,j,int(frozen),i,0]) < 1e-9
                    samples.append(a)
                    rows.extend((g,kind,frozen,i,*row) for row in a)
                a = np.array(samples)
                print(g, kind, frozen, 'median first HS, retained, rate, later max, count>1',
                      np.median(a[:,0,2]), np.median(a[:,0,2]/a[:,0,1]),
                      np.median(a[:,-1,4])/(STEPS*DT), a[:,1:,2].max(),
                      (a[:,1:,2]>1+1e-9).sum())
    with (RESULTS/'fermion_postpetz_20261215.csv').open('x', newline='') as f:
        writer = csv.writer(f)
        writer.writerow('g kind frozen sample step before after log_raw log_feedback'.split())
        writer.writerows(rows)
