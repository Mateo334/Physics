"""Outcome-Gram feedback spectra, with first-step SVD gauge and checkpoints."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import argparse
import hashlib
import json
import platform
import time
from pathlib import Path
import numpy as np
import scipy
from fermion_readout_fast_20261205 import setup, effects_for, SEED, BSEED, DT, FAMILIES
from fermion_sparse_staged_20261204 import hamiltonian

OUT = Path("calculations/results/fermion_spectra_gram_20261205")
TOL = 1e-12


def gram_factor(g, r):
    val, v = np.linalg.eigh((g+g.T)/2)
    val, v = val[::-1], v[:, ::-1]
    if val[r-1] <= TOL**2*val[0]:
        raise ArithmeticError("Gram rank unresolved")
    root = np.sqrt(val[:r])
    return root[:, None]*v[:, :r].T, v[:, :r]/root


class Readout:
    def __init__(self, family, q, e, u):
        self.family, self.q, self.e, self.u = family, q, e, u
        self.d, self.m = len(q), len(e)
        self.r = self.m-1
        self.alpha, self.beta = .3/self.d, .7
        self.a = np.sqrt(self.alpha)
        self.b = np.sqrt(self.alpha+self.beta)-self.a
        self.pinching = family == "pinching"
        self.wish = family == "wishart"
        if self.wish:
            self.tr = np.trace(e, axis1=1, axis2=2).real
            self.base = np.einsum("aij,bji->ab", e, e).real
            self.f = u@e@u.conj().T
            self.cross = np.einsum("aij,bji->ab", e, self.f).real
        else:
            self.w = np.eye(self.d)
            if family == "weak":
                self.w = .8/self.d + .2*self.w
            elif family == "coarse_projective":
                self.w = self.w.reshape(5, self.d//5, self.d).sum(axis=1)
            self.tr = self.w.sum(axis=1)
            self.base = self.w@self.w.T
            self.M = q.conj().T@u@q
        self.ag = self.base-np.outer(self.tr, self.tr)/self.d

    def data(self, psi):
        a, b = self.alpha, self.beta
        if self.wish:
            ep = np.einsum("aij,j->ai", self.e, psi, optimize=True)
            ee = np.einsum("i,ai->a", psi.conj(), ep).real
            overlap = (ep.conj()@ep.T).real
            info = ep
        else:
            info = self.q.conj().T@psi
            s = np.abs(info)**2
            ee = self.w@s
            overlap = (self.w*s[None, :])@self.w.T
        p = a*self.tr+b*ee
        if self.pinching:
            gram = self.ag
        else:
            k = a*a*self.base+2*a*b*overlap+b*b*np.outer(ee, ee)
            h = a*a*self.tr+(2*a*b+b*b)*ee
            gram = k/np.outer(p, p)-h[:, None]/p[:, None]-h[None, :]/p[None, :]
            gram += a*a*self.d+2*a*b+b*b
        return p, info, ee, gram

    def transition(self, old, new, psi_new):
        pold, oldinfo, _, _ = old
        pnew, newinfo, ee, _ = new
        if self.wish:
            fp = np.einsum("aij,j->ai", self.f, psi_new, optimize=True)
            ff = np.einsum("i,ai->a", psi_new.conj(), fp).real
            overlap = (newinfo.conj()@fp.T).real
            k = self.a**2*self.cross+2*self.a*self.b*overlap+self.b**2*np.outer(ee, ff)
        elif self.pinching:
            return self.w@(np.abs(self.M)**2)@self.w.T-np.outer(self.tr, self.tr)/self.d
        else:
            v = self.a*self.M+self.b*np.outer(newinfo, oldinfo.conj())
            k = self.w@(np.abs(v)**2)@self.w.T
        return k/pold[None, :]-pnew[:, None]


def spectrum(ro, psi0, steps, validate=False):
    r = ro.r
    psi = ro.u@psi0
    old = ro.data(psi)
    rb, inverse = gram_factor(old[3], r)
    first_gram = rb@ro.ag@rb.T
    values, left = np.linalg.eigh((first_gram+first_gram.T)/2)
    values, left = values[::-1], left[:, ::-1]
    if values[-1] <= TOL**2*values[0]:
        raise ArithmeticError("first-step rank unresolved")
    logs = .5*np.log(values)
    product = np.diag(np.sqrt(values))
    orient = left
    errors = []
    for k in range(1, steps):
        psi = ro.u@psi
        new = ro.data(psi)
        rn, next_inverse = gram_factor(new[3], r)
        t = rn@ro.transition(old, new, psi)@inverse@orient
        orient, rr = np.linalg.qr(t)
        diag = np.abs(np.diag(rr))
        if diag.min() <= TOL*diag.max():
            raise ArithmeticError("QR step rank unresolved")
        logs += np.log(diag)
        product = rr@product
        if validate:
            errors.append(abs(np.linalg.slogdet(t)[1]-np.log(diag).sum()))
        old, inverse = new, next_inverse
    singular = np.linalg.svd(product, compute_uv=False)
    valid = singular > TOL*singular[0]
    sv = np.full(r, np.nan)
    sv[valid] = np.log(singular[valid])/(steps*DT)
    if validate and valid.all():
        errors.append(abs(np.log(singular).sum()-logs.sum()))
    return logs/(steps*DT), sv, max(errors, default=0.)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--validate", action="store_true")
    p.add_argument("--states", type=int, default=100)
    p.add_argument("--draws", type=int, default=2)
    p.add_argument("--batch", type=int, default=10)
    p.add_argument("--families", nargs="+", choices=FAMILIES, default=list(FAMILIES))
    args = p.parse_args()
    assert 1 <= args.states <= 100 and 1 <= args.draws <= 2 and args.batch > 0
    d, L, N = (20, 6, 3) if args.validate else (70, 8, 4)
    steps = 5 if args.validate else 30
    psi, _, detectors = setup(d, 100, SEED)
    units = []
    for h in [np.zeros((d,d)), hamiltonian(L,N,0).toarray(), hamiltonian(L,N,.96).toarray()]:
        ev, v = np.linalg.eigh(h)
        units.append((v*np.exp(-1j*ev*DT))@v.conj().T)
    OUT.mkdir(exist_ok=True)
    sha = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    meta = dict(command="python "+" ".join(__import__("sys").argv), code_sha256=sha,
                source_sha256=hashlib.sha256(Path("calculations/code/fermion_readout_fast_20261205.py").read_bytes()).hexdigest(),
                seed=SEED, bootstrap_seed=BSEED, L=L, N=N, states=args.states,
                draws=args.draws, steps=steps, dt=DT, rank_tolerance=TOL,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                threads=1, basis="first-step right singular vectors, descending singular values, followed by kernel; first-step deflation",
                nulls="d^2-1-(m-1) exact kernel rates -inf if rank m-1 verified; NaN singular rates numerically unresolved",
                status="provisional finite-time; no asymptotic inference")
    start = time.perf_counter()
    for family in args.families:
        for j, (q,wish) in enumerate(detectors[:args.draws]):
            e = effects_for(family,q,wish)
            assert np.linalg.norm(e.sum(axis=0)-np.eye(d)) < 1e-9
            assert np.linalg.eigvalsh(e).min() > -1e-9
            ros = [Readout(family,q,e,u) for u in units]
            for lo in range(0,args.states,args.batch):
                hi = min(lo+args.batch,args.states)
                name = f"{'validation' if args.validate else 'l8'}_{family}_{j}_{lo}_{hi}.npz"
                path = OUT/name
                if path.exists():
                    with np.load(path) as old:
                        if str(old["sha"]) != sha:
                            raise RuntimeError(f"checkpoint hash mismatch {path}")
                    continue
                qr = np.empty((3,hi-lo,len(e)-1))
                sv = np.empty_like(qr)
                err = 0.
                for h,ro in enumerate(ros):
                    for i in range(lo,hi):
                        qr[h,i-lo],sv[h,i-lo],check = spectrum(ro,psi[i],steps,args.validate)
                        err = max(err,check)
                assert err < 1e-8
                np.savez_compressed(path, qr=qr, singular=sv, sha=sha,
                                    metadata=json.dumps(meta), check=err)
                print(name, "elapsed", round(time.perf_counter()-start,2),
                      "QR positive sums", np.maximum(qr,0).sum(axis=2).mean(axis=1),
                      "SV unresolved", int(np.isnan(sv).sum()), flush=True)
    meta["seconds_this_run"] = time.perf_counter()-start
    meta_path = OUT/("metadata_"+sha[:12]+".json")
    if not meta_path.exists():
        meta_path.write_text(json.dumps(meta,indent=2))


if __name__ == "__main__":
    main()
