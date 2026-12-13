"""Numerical SVD rank audit of each step transition, ten states per draw."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
import hashlib
import argparse
import json
import time
from pathlib import Path
import numpy as np
import fermion_spectra_gram_20261205 as f


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--states", type=int, default=100)
    args = parser.parse_args()
    assert 1 <= args.states <= 100
    psi, _, detectors = f.setup(70, 100, f.SEED)
    units = []
    for h in [np.zeros((70,70)), f.hamiltonian(8,4,0).toarray(),
              f.hamiltonian(8,4,.96).toarray()]:
        ev,v = np.linalg.eigh(h)
        units.append((v*np.exp(-1j*ev*f.DT))@v.conj().T)
    qr = np.linalg.qr
    ratios = []
    def checked(a):
        s = np.linalg.svd(a,compute_uv=False)
        ratios.append(float(s[-1]/s[0]))
        return qr(a)
    np.linalg.qr = checked
    start = time.perf_counter()
    result = {}
    for family in f.FAMILIES:
        ratios.clear()
        for q,w in detectors:
            e = f.effects_for(family,q,w)
            for u in units:
                ro = f.Readout(family,q,e,u)
                for state in psi[:args.states]:
                    f.spectrum(ro,state,30)
        result[family] = dict(transition_count=len(ratios),
                              min_smin_over_smax=min(ratios),
                              unresolved_count=sum(x <= f.TOL for x in ratios))
        print(family,result[family],flush=True)
    target = f.OUT/f"rank_audit_{args.states}.json"
    if target.exists():
        raise FileExistsError(target)
    target.write_text(json.dumps(dict(command=f"python calculations/code/fermion_spectra_rank_audit_20261205.py --states {args.states}",
        audit_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        spectra_sha256=hashlib.sha256(Path(f.__file__).read_bytes()).hexdigest(),
        seed=f.SEED, states=args.states, draws=2, dt=f.DT, steps=30,
        tolerance=f.TOL, seconds=time.perf_counter()-start, results=result),indent=2))


if __name__ == "__main__":
    main()
