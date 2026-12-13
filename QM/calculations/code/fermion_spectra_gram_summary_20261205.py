"""Aggregate complete outcome-Gram checkpoints; bootstrap states jointly."""
import hashlib
import json
from pathlib import Path
import numpy as np

OUT = Path("calculations/results/fermion_spectra_gram_20261205")
FAMILIES = ("projective", "coarse_projective", "wishart", "weak", "pinching")
LABELS = ("identity", "nnn0", "nnn096")


def describe(x, ind):
    b = x[:, ind].mean(axis=(0, 2))
    return dict(mean=float(x.mean()), per_detector_mean=x.mean(axis=1).tolist(),
                state_conditional_bootstrap95=np.quantile(b, [.025,.975]).tolist(),
                min=float(x.min()), max=float(x.max()))


def main():
    indices = np.random.default_rng(20261206).integers(100, size=(1000,100))
    summary, shas = {}, set()
    for family in FAMILIES:
        qr_draws, sv_draws = [], []
        for j in range(2):
            qr, sv = [], []
            for lo in range(0,100,10):
                with np.load(OUT/f"l8_{family}_{j}_{lo}_{lo+10}.npz") as a:
                    qr.append(a["qr"])
                    sv.append(a["singular"])
                    shas.add(str(a["sha"]))
            qr_draws.append(np.concatenate(qr,axis=1))
            sv_draws.append(np.concatenate(sv,axis=1))
        qr = np.stack(qr_draws)
        sv = np.stack(sv_draws)
        assert qr.shape[:3] == sv.shape[:3] == (2,3,100)
        # Unresolved values are below 1e-12 times the largest singular value.
        upper = sv[...,0]+np.log(1e-12)/(30*.2)
        if np.any(np.isnan(sv).any(axis=-1) & (upper > 0)):
            raise RuntimeError("unresolved singular values may affect positive sum")
        sums = {"qr": np.maximum(qr,0).sum(axis=-1),
                "singular": np.nansum(np.maximum(sv,0),axis=-1),
                "first_qr_rate": qr[...,0],
                "largest_singular_rate": sv[...,0]}
        item = dict(exact_kernel_dimension=70**2-1-qr.shape[-1],
                    unresolved_singular_count=int(np.isnan(sv).sum()),
                    total_nonzero_singular_slots=int(sv.size), rates={})
        for kind,x in sums.items():
            item["rates"][kind] = {label: describe(x[:,h],indices)
                                    for h,label in enumerate(LABELS)}
            for h1,h0,label in [(2,1,"nnn096_minus_nnn0"),
                                 (1,0,"nnn0_minus_identity"),
                                 (2,0,"nnn096_minus_identity")]:
                item["rates"][kind][label] = describe(x[:,h1]-x[:,h0],indices)
        item["largest_qr_rate"] = float(qr.max())
        item["largest_resolved_singular_rate"] = float(np.nanmax(sv))
        summary[family] = item
    assert len(shas) == 1
    target = OUT/"summary_complete.json"
    if target.exists():
        raise FileExistsError(target)
    target.write_text(json.dumps(dict(
        status="provisional finite-size finite-time; no asymptotic conclusion",
        command="python calculations/code/fermion_spectra_gram_summary_20261205.py",
        summary_code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        spectra_code_sha256=next(iter(shas)), bootstrap_seed=20261206,
        bootstrap_resamples=1000, states=100, detector_draws=2,
        uncertainty="paired state bootstrap conditional on two detector draws",
        definitions="QR gauge: first-step right singular vectors. Singular rates are finite-time product singular values. Positive sums discard exact -inf kernel rates.",
        data=summary),indent=2))
    for f,x in summary.items():
        print(f, "kernel",x["exact_kernel_dimension"],"unresolved",x["unresolved_singular_count"],
              "max QR/SV",x["largest_qr_rate"],x["largest_resolved_singular_rate"])
        for mode, v in x["rates"].items():
            print(" ",mode,[(k,round(v[k]["mean"],7),v[k]["state_conditional_bootstrap95"])
                            for k in ("identity","nnn0","nnn096","nnn096_minus_nnn0")])


if __name__ == "__main__":
    main()
