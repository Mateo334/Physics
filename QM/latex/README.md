# LaTeX retrieval guide

Do not read every TeX file to recover research context. Start with `../notes/INDEX.md` and the topic note; it identifies the relevant deliverable and assumptions.

## Original manuscript
- `Matejs_notes.tex`: user's primary notebook, unchanged. It contains two concatenated documents; consult `../notes/matejs-notes-research-map.md` for section/line retrieval. Never delete user notes.

## Lyapunov work: current status matters
- `quantum-lyapunov-research-archive.tex`: analytical exact finite-time golden-braid outcome for a generic spectral pair, paired detector-relative rates, and scoped intrinsic no-go results; prior classical reconstructions remain in the linked research notes. Updated 2026-11-26. Structure checked, **not compile-tested**.
- `observable_sensitivity_closed_dynamics.tex`: exact lifted readout dynamics, bounds and counterexamples; **not** a solved golden-braid construction.
- `readout_dynamics_closure.tex`: autonomous linear-readout closure theorem.
- `readout_jacobian_method.tex`: earlier method sketch. Read with `../notes/open-problems/quantum-lyapunov-programme.md`; retaining rho does not require autonomous readout closure, and response singular values are not automatically classical Lyapunov exponents.
- `quantum_hamiltonian_tangent_geometry.tex`: exact geometry and limits; user did not accept it as solving the target.

## Other deliverables
- Current OE optimum: `all_outcome_obsen_global_maximum.tex`; the newer binary proof is also retained.
- The Cogno introduction and source collection moved to `../../neuroscience/`.

## Summary of removed older LaTeX

The following documents, older than 72 hours by last modification on 2026-11-25, were removed at the user's request. These are brief records of their stated results; consult the preserved research notes for assumptions, evidence and status.

- `binary_shift_alf.tex`: tracial binary shift gives local ALF rate ln 2; the unrestricted entropy has this as a lower bound.
- `classical_chaos_characterizations.tex`: survey of classical chaos and quantum indicators, not a new theorem.
- `current_results_summary.tex`: historical snapshot of OE–QFI bounds, binary-shift ALF and QFI protocols; no general quantum OE/Pesin identity.
- `fixed_povm_relative_entropy_derivative.tex`: fixed and optimized measured-relative-entropy derivatives, including invariance under common unitary evolution for the optimized quantity.
- `kicked_top_random_projective_povms.tex`: measurement design and averaging for kicked-top simulations.
- `k_property_positive_alf_foundations.tex`: a sufficient extra condition gives ALF entropy at least ln 2; whether the K-property alone suffices remains open.
- `obsen_instantaneous_unrestricted_reduction.tex`: pure-state instantaneous POVM optimization reduces to small blocks; the reported numerical value was a lower bound, not a certified optimum.
- `observational_entropy_qfi_pesin_concise.tex` and `observational_entropy_qfi_tangent_pesin.tex`: OE-rate/Fisher-speed bounds and classical examples; no general quantum OE/Pesin correspondence established.

No pdflatex or tectonic found on 2026-11-25. Do not infer compilation success from a `.tex` file's existence. Older research notes may still reference removed files.
