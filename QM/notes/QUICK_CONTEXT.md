# Lyapunov programme overview — on demand only

- **plyap / plyaps** = the user's shorthand for **probabilistic Lyapunov exponent(s)**: a classical–quantum probability-readout sensitivity construction, not a typo for ordinary Lyapunov exponents. Classical readouts use a Markov kernel; quantum readouts use POVM probabilities. The full underlying state and its tangent remain available; readout closure is not required. A POVM alone does not specify post-measurement dynamics. See [plyap context](theorems/observable-sensitivity-closed-dynamics.md#classical-gaussian-coordinate-readout--2026-12-01).
- **Programme target:** see [scope and priority](RESEARCH_CONTEXT.md#scope-and-priority). This is not a request to resume shelved work.
- **Do not conflate** detector-dependent finite-time visibility gain with intrinsic chaos, or assume classical and quantum probability-tangent growth agree. Preserve the finite-time question rather than replacing it with an asymptotic zero-rate result.
- **Quick route checks — why they did not solve the target:**
  - Unitary state tangents preserve invariant norms; this is a fixed-system obstruction, not a universal quantum-chaos no-go. Nonlinearity or noninvertibility alone does not fix it.
  - A fixed anisotropic POVM gives exactly paired finite-time rates even for a regular rotating two-level system: detector visibility, not intrinsic instability. Plyaps remain a readout construction, not a validated intrinsic spectrum.
  - Conditional measurement can produce stretching, but changes the dynamics; engineered metrics can manufacture finite-time pairs without physical calibration.
  - Coherent reconstruction produces a different classical flow; current-parcel examples perturb auxiliary positions, not independently resolved quantum preparation tangents. Their horseshoe arguments remain candidate proofs.
  - History/protocol constructions must account for accumulated resources or exponentially rare postselection; examples tested so far do not solve the closed-system target.
- **Still open:** identify a physically meaningful exact object and perturbation, or prove a no-go under explicit hypotheses. A dimension-growing classical correspondence is a separate candidate comparison, not the fixed-system solution.
- **Research navigation:** [current context](RESEARCH_CONTEXT.md), [decision ledger](open-problems/quantum-lyapunov-programme.md), [research index](INDEX.md). Check the relevant source note for exact definitions, assumptions, evidence and status; this summary is not a proof.
