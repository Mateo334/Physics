"""Shared reference PVMs, with and without Petz tangent feedback."""
import csv
import itertools
from fermion_readout_fast_20261205 import (np, RESULTS, setup, SEED, DT, STEPS,
                                          ALPHA, BETA, hamiltonian, physical_dx)

bits = np.array([sum(1 << i for i in occ) for occ in itertools.combinations(range(8), 4)])
eye = np.eye(70)
field = bits / 256  # A = sum_i 2^(i-8) n_i, nondegenerate on the sector
left = np.where(bits % 4 == 1)[0]
right = np.where(bits % 4 == 2)[0]
assert np.array_equal(bits[left] >> 2, bits[right] >> 2)


def detector(kind, rho):
    if kind == "field":
        w, q = np.linalg.eigh(rho * (field[:, None] + field))
        assert np.min(np.diff(w)) > 1e-12
        return q, np.arange(70)
    # Only the one-particle block of the two-site marginal can rotate.
    pair = np.array([left, right])
    block = rho[pair[:, None, :], pair[None, :, :]].sum(axis=2)
    w, v = np.linalg.eigh(block)
    assert w[1] - w[0] > 1e-12
    q = eye.astype(complex)
    q[pair[:, None, :], pair[None, :, :]] = v[:, :, None]
    return q, bits % 4


def trajectory(u, psi, z, kind, frozen):
    log_gain = 0.
    for k in range(STEPS + 1):
        if k:
            psi, z = u @ psi, u @ z
        pure = np.outer(psi, psi.conj())
        rho = ALPHA * eye + BETA * pure
        root = np.sqrt(ALPHA)*eye + (np.sqrt(ALPHA+BETA)-np.sqrt(ALPHA))*pure
        if not k or not frozen:
            q, labels = detector(kind, rho)
        p = np.bincount(labels, weights=np.diag(q.conj().T @ rho @ q).real)
        dx = np.bincount(labels, weights=physical_dx(q, psi, z))
        assert min(p) > 0 and abs(p.sum()-1) < 1e-9 and abs(dx.sum()) < 1e-9
        if not k:
            prob0 = np.linalg.norm(dx)
            assert prob0 > 1e-12
        # k=0 is a baseline only; first input is the physical unit-HS tangent.
        if k > 1:
            uq = u.conj().T @ q
            dx_fb = np.bincount(labels, weights=np.diag(uq.conj().T @ x @ uq).real)
        else:
            dx_fb = dx
        r = root @ q
        y = (r * (dx_fb/p)[labels]) @ r.conj().T
        assert abs(y.trace()) < 1e-9
        y -= y.trace().real*rho
        gain = np.linalg.norm(y)
        assert gain > 1e-12
        if not k:
            hs0 = gain
            continue
        x = y/gain
        log_gain += np.log(gain)
        yield k, np.log(np.linalg.norm(dx)/prob0), log_gain-np.log(hs0), log_gain, gain


if __name__ == "__main__":
    states, tangents, _ = setup(70, 100, SEED)
    rows = []
    for g in (0., .96):
        e, v = np.linalg.eigh(hamiltonian(8, 4, g).toarray())
        u = (v*np.exp(-1j*DT*e)) @ v.T
        for kind in ("pair", "field"):
            for frozen in (False, True):
                samples = []
                for i, (psi, z) in enumerate(zip(states[:32], tangents[:32])):
                    a = np.array(list(trajectory(u, psi, z, kind, frozen)))
                    if not i:
                        static = next(trajectory(eye, psi, z, kind, frozen))
                        assert max(abs(static[1]), abs(static[2])) < 1e-9
                    samples.append(a)
                    rows.extend((g, kind, frozen, i, *row) for row in a)
                a = np.array(samples)
                print(g, kind, frozen, 'median logs t=.2,1,6 [prob,feedback,raw]',
                      np.median(a[:, [0,4,-1], 1:4], axis=0).round(3),
                      'positive ever', (a[:,:,1:4].max(axis=1)>1e-9).sum(axis=0),
                      'max later step', a[:,1:,4].max())
    with (RESULTS/'fermion_adaptive_20261214.csv').open('x', newline='') as f:
        writer = csv.writer(f)
        writer.writerow('g kind frozen sample step log_prob log_feedback log_raw step_HS'.split())
        writer.writerows(rows)
