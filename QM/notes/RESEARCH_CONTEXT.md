# Current research context

## Scope and priority
Thesis: **Quantum Kolmogorov–Sinai Entropy**. Latest explicit goal (26 November 2026): find a **finite-time paired quantum Lyapunov spectrum** from an exactly closed finite-dimensional unitary system, preferably an autonomous Hamiltonian base flow plus its physical initial-condition derivative (the classical “golden braid”). Require a regular time-independent physically calibrated geometry, a stated exponential time window and measurability; final measurements on independent copies are allowed, but conditioning, backaction-generated dynamics, nonlinear QM and semiclassical approximation are not. Investigation must be analytical and not depend on specific physical models or numerical simulations. A no-go under precise hypotheses is a legitimate result; do not silently replace this finite-time target by the easier asymptotic zero-rate claim, or describe detector visibility as intrinsic chaos. The user requests results and failed routes in the same compact `latex/quantum-lyapunov-research-archive.tex`.

Original notebook: `latex/Matejs_notes.tex`, containing two concatenated documents. Never overwrite it. [Notebook map](matejs-notes-research-map.md) preserves source lines; [decision ledger](open-problems/quantum-lyapunov-programme.md) preserves the latest discussion and rejected shortcuts.

## Current conclusions (2026-11-26)
- Any Hamiltonian with a nonzero spectral gap has an invariant two-level state manifold with an exact Hamiltonian base/tangent braid and a **paired finite-time Fisher spectrum** under a fixed, anisotropic, final-only detector; this is bounded detector-visibility gain under an isometric rotation, not intrinsic instability. For an exactly closed preparation tag measured by its best tag-only tests, even finite-time rates vanish. A full pure-state POVM Fisher metric compatible with the physically normalized symplectic form is necessarily unitarily invariant (Gill–Massar bound). Precise assumptions, proofs, caveats and source locations are in the [decision ledger](open-problems/quantum-lyapunov-programme.md).
- Exact rho and its initial-state tangent obey the same unitary conjugation; invariant state-space lengths do not grow. This is NOT a proof of no quantum chaos.
- Fixed-probability/readout tangents can grow by changing visibility. The proposed normalized response spectrum is **unvalidated**, overlaps existing notebook work, and is not an established golden braid.
- Keeping rho underneath makes readout nonclosure acceptable. Requiring autonomous readout equations is an additional goal, not a prerequisite for observing sensitivity.
- Neither nonlinearity nor noninvertibility supplies instability. CPTP evolution is linear; conditional measurement is generally nonlinear but changes the physical problem. TDVP/mean-field can give classical-style tangent equations, but generally approximates exact dynamics.
- Classical Liouville evolution is also linear. One candidate route uses a specified preparation/detector geometry with derivative-controlled classical correspondence; none established here, and it is not the only permitted route.
- Classical-first constructions now have explicit horseshoe arguments: [coherent reconstruction](theorems/coherent-reconstruction-chaos.md) changes the effective flow, while [stationary current parcels](theorems/stationary-current-chaos.md) use an autonomous 18-dimensional quantum source but vary auxiliary positions. The latter's exact revival excludes a locally resolving preparation/readout tag on its hyperbolic directions. Both full horseshoe arguments retain [Candidate proof] status; neither solves the requested physical quantum-tangent problem.

## Established results / boundaries
- [OE optimum](theorems/all-outcome-obsen-global-maximum.md): binary optimality for every finite outcome count >=2, pure-state instantaneous rate; not a chaos theorem.
- [Relative-entropy derivatives](theorems/fixed-povm-relative-entropy-derivative.md): vary initial rho in both preparations; optimized measurements restore unitary invariance. Value bounds do not automatically bound derivatives.
- [Binary shifts](papers/binary-shift-alf.md): explicit ALF partition with rate log 2, including zero-CNT cases; general [K ⇒ positive ALF](open-problems/k-property-positive-alf.md) remains unresolved here.
- Final-only readouts, discarded backaction and conditioned histories are different experiments. No probability-based Pesin identity established.

## Retrieval and operations
Start with [INDEX](INDEX.md), then only the relevant note. Full inventories: `notes/CATALOG.md`, `calculations/CATALOG.md`. Preserve original paths for papers, code, data and manuscripts. Read archives only for historical specifics.
No pdflatex/tectonic was found on 2026-11-25; generated TeX must not be called compile-tested. Do not restore deliberately removed material to `latex/fixed_povm_relative_entropy_derivative.tex`.
GitHub: `Mateo334/Physics`, branch `main`, workspace maps to `QM/`; use `github-sync` for bulk push/pull. No research-context or checkpoint-note loading required.
