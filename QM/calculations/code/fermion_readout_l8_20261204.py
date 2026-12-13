"""Adapt the preserved dense ensemble without modifying it; see its output metadata."""
import hashlib
import os
from pathlib import Path

source = Path("calculations/code/fermion_readout_ensemble_20261204.py")
text = source.read_text(encoding="utf-8")
pilot = os.environ.get("FERMION_L8_PILOT") == "1"
changes = [
    ("from fermion_readout_pilot_20261204 import hamiltonian",
     "from fermion_sparse_staged_20261204 import hamiltonian as sparse_hamiltonian\n"
     "def hamiltonian(nnn):\n    return sparse_hamiltonian(8, 4, nnn).toarray()"),
    ('OUT = Path("calculations/results/fermion_readout_ensemble_20261204")',
     f'OUT = Path("calculations/results/fermion_readout_l8_20261204_{"pilot" if pilot else "ensemble"}")'),
    ("SEED, BSEED, NS, ND, D, TOL = 20261205, 20261206, 100, 3, 20, 1e-9",
     f"SEED, BSEED, NS, ND, D, TOL = 20261205, 20261206, {2 if pilot else 100}, {1 if pilot else 2}, 70, 1e-9"),
    ("TIMES, DTS = (1, 4, 8), (0.2, 0.1)", "TIMES, DTS = (6,), (0.2,)"),
    ("p.reshape(5, 4, D, D)", "p.reshape(5, 14, D, D)"),
    ("rates = np.empty((len(families), ND, 3, 2, NS, 3, 2))",
     "rates = np.empty((len(families), ND, 3, len(DTS), NS, len(TIMES), 2))"),
    ("prepared = root[:, None] @ effects[None] @ root[:, None]\n"
     "                return np.einsum(\"sa,saij->sij\", dx/p, prepared, optimize=True)",
     "weighted = np.einsum(\"sa,aij->sij\", dx/p, effects, optimize=True)\n"
     "                return root @ weighted @ root"),
    ("round(8/dt)+1", "round(6/dt)+1"),
    ('checks["scalar_dt"] = float(np.max(np.abs(rates[:, :, :, 0, :, :, 0]-rates[:, :, :, 1, :, :, 0])))',
     'del checks["scalar_dt"]  # Only one intervention interval was run.'),
    ('"L": 6, "N": 3, "d": D', '"L": 8, "N": 4, "d": D'),
    ('rates[i, :, :, :, :, 2, 0]', 'rates[i, :, :, :, :, 0, 0]'),
    ('*8)).min()', '*6)).min()'),
    ('*8)).max()', '*6)).max()'),
    ('"absolute_scalar_endpoint_ranges_T8"', '"absolute_scalar_endpoint_ranges_T6"'),
    ('"command": "python calculations/code/fermion_readout_ensemble_20261204.py"',
     '"command": "python calculations/code/fermion_readout_l8_20261204.py",\n'
     '            "adapter_sha256": "' + hashlib.sha256(Path(__file__).read_bytes()).hexdigest() + '",\n'
     '            "adapter_pilot": ' + str(pilot)),
]
for old, new in changes:
    expected = 2 if old == 'rates[i, :, :, :, :, 2, 0]' else 1
    if text.count(old) != expected:
        raise RuntimeError(f"Expected {expected} occurrences, found {text.count(old)}: {old}")
    text = text.replace(old, new)
text = text.replace(
    '"definitions": "Predeclared primary: T=8, dt=.2, all five families and both modes, matched .96 minus 0 and each minus identity; no family selection. T=1,4 and dt=.1 are secondary. Matched states and tangents as pilot. Five detector families: 20 rank-one projectors; five rank-4 coarse projectors from same basis; five normalized complex Gaussian Wishart effects; 20 weak effects .8I/20+.2P; rank-one pinching in the same projective bases. Three independent draws. Reconstruction uses pilot state-dependent CPTP map; pinching uses sum PXP. Scalar and feedback protocols and initial normalization as pilot. Identity control has H=0. Matched contrasts subtract within state and draw. Distributions pool state-draw pairs, not independent samples. Primary CI resamples states jointly across draws conditional on these detectors. Exploratory crossed bootstrap resamples states and detector draws, unreliable with three detectors."',
    '"definitions": "T=6, dt=.2, 30 interventions; all families and both modes. 70 rank-one projectors, five rank-14 coarse projectors, five Wishart effects, weak effects .8I/70+.2P, and projective pinching. Two matched independent draws in full run. Full-rank pure-plus-white-noise states and unitary-orbit tangents. Reconstruction is state-dependent measure-and-prepare CPTP; pinching is a different channel. Scalar rescaling telescopes; feedback is an intervention. H=0 control; contrasts matched by state and draw. Conditional bootstrap resamples states jointly across fixed detectors; crossed bootstrap with only two draws is unreliable."')
text = text.replace(
    '"limitations": "Three detector draws per family: detector-bootstrap uncertainty is poorly resolved.',
    '"limitations": "Two detector draws per family (one in pilot): detector-bootstrap uncertainty is poorly resolved.')
text = text.replace('Fixed d=20', 'Fixed d=70')
exec(compile(text, str(source), "exec"), {"__name__": "__main__", "__file__": str(source)})
