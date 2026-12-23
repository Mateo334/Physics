# Conversation context

Brief pointers for future conversations; consult the linked project files for details.

## Brainstorming and wave-function spreading

- Matej wants the primary agent to discuss possibilities directly, not outsource brainstorming. Use the literature investigator for substantive source checks during investigations.
- Fixed-basis spreading, papers A–D, approach C (free leads), definitions and shelved diagnostic: see [spreading decisions](projects/chaos/notes/calculations/fermion-povm-pinching-pilot.md). The evolving-basis relative echo was set aside separately.

## GitHub and commits

- For commits and pushes use `github-sync`: `projects/chaos/` maps to `QM/` in `Mateo334/Physics` on `main`; shared agents, skills, configuration, instructions and non-neuroscience memory map to the repository root. Commit alone does not authorize push.
- Default primary: `Wallace's worst nightmare` (formerly `quantum-research`), the user's brainstorming partner.
- On 2026-12-01, commits `2598b17` and `53a3c5b` were pushed to `main`.
- Latest pull: `2a32cdc` on `main`; merged the local and remote `notes/INDEX.md`, preserving both sets of entries.
- 2026-12-23: pushed `QM/` to `main` at `f319e4b` from `%TEMP%\opencode\physics-qm-20261223` before expanding sync to shared files.

## Copyable LaTeX preference

- When requesting LaTeX source, the user says: "in line eqs write in $$, out of line write with \[ \] and never leave any spaces except for the out of line, where each \[ is on another line and the equation is tabbed in between them." Interpret `$$` as a pair of dollar delimiters for inline mathematics; display opening and closing delimiters go on separate lines, with the equation indented. Avoid spaces inside equations except the display indentation. They report that rendered LaTeX blocks are difficult to copy; provide literal source in a plain text code block.

## Current: level repulsion and stability

- Level repulsion: a small gap slows relative phase drift, not necessarily sensitivity to perturbations. Every invariant subspace stays invariant; slow drift within it needs a narrow energy range. Neither fact alone diagnoses chaos.

## Berry–Tabor and experimental distinguishability

- User wants short brainstorming replies, finite-dimensional closed systems. Current question: can level repulsion suppress spectroscopically indistinguishable neighbouring energy eigenstates? User calls two states “far” if identification succeeds with probability strictly above b. Proposed setup: equal priors, fixed observation time T and restricted measurement, 1/2 < b < 1. Optimal decision on its outcomes gives success (1 + total variation distance)/2.
- Gaussian resolution tested: distinguishable fraction is a spacing survival function, not an independent mechanism. No universal discrimination time; ideal measurements separate orthogonal states. See `projects/chaos/notes/calculations/fermion-povm-pinching-pilot.md` (crossover and eigenstate kick), `projects/chaos/notes/open-problems/quantum-lyapunov-programme.md` (level repulsion) and `projects/chaos/notes/theorems/all-outcome-obsen-global-maximum.md` (directional response).

## Shelved: probability Lyaps (plyap), SYK and kicked top

- The user names this promising classical–quantum construction **probabilistic lyaps**, or **plyap** for short. They want memorable names for major promising constructions; use this name when discussing the probability-readout Lyapunov programme below.
- Agree on the approach before coding. Earlier full-rank unitary perturbations: scalar Benettin rescaling telescopes, so finite-time HS visibility gains don't establish instability. See the controls below.
- SYK details: `projects/chaos/notes/calculations/syk8-benettin-readout.md`. Kicked-top results, controls and proposed classical–quantum discrimination test: `projects/chaos/notes/calculations/mixed-top-reconstruction.md`. Broader scope and analytical constraints: `projects/chaos/notes/open-problems/quantum-lyapunov-programme.md` and `projects/chaos/notes/theorems/observable-sensitivity-closed-dynamics.md`. The proposed robust comparison has not yet been run.

## Classical probability readouts and Pesin

- User prefers incremental explanations, not unsolicited rewriting. Evolve full phase point and tangent, then apply the readout derivative. Uniform two-sided tangent bounds suffice for equal asymptotic rates, not finite-time equality. Pesin still needs its usual hypotheses; no independent probability-space entropy result.
- User's T assigns separate normalized continuous position and momentum distributions (fixed-width Gaussians, combined L²). Markov kernel, not feedback or necessarily one PVM. General observable expectation vectors include basis probabilities τ. Quantum tangent matching remains open.
- Six-outcome spin POVM: exact classical tangent isometry up to scale, later quantum mismatch in a pure coherent-state pilot. See `projects/chaos/notes/theorems/observable-sensitivity-closed-dynamics.md` for controls, prior art and Gaussian result; `projects/chaos/latex/classical_probability_lyapunov.tex` (not compile-tested).

## Fermion Benettin feedback

- 2026-12-14: User reopened Petz and probabilistic lyaps. **Finite-time growth is the target**, not asymptotic positivity. Use projectors chosen anew from the reference alone and shared by both trajectories (no basis derivative). Adaptive vs frozen pilot in `projects/chaos/notes/calculations/fermion-povm-pinching-pilot.md`.

- Eight-site pilot: sampled feedback rates negative, scalar rates mixed. Feedback changes the tangent. Energy-scale control untested. See `projects/chaos/notes/calculations/fermion-povm-pinching-pilot.md`.
- For the single-tangent Benettin code the user wants every line annotated with matrix shapes and algorithmic meaning. Annotated `projects/chaos/calculations/code/fermion_readout_fast_20261205.py`; start with `dense_read` and the dense validation loop in `run_diagonal`. Executable syntax unchanged, but the whole-file hash no longer matches old checkpoints.

- 2026-12-15: Spectral pinching **after** Petz left nonzero tangents but no chaos-specific growth. Separate visibility experiment: “indistinguishable” means under the chosen POVM. Finite phase partners, fixed occupation PVM, TV divided by conserved trace distance, no feedback. Most initial speed difference disappeared on matching hopping scales. User is interested in measurement-induced geometry, not just tangent lengths.

## Coherence amplification and population contraction

- 2026-12-16: User's volume-preserving auxiliary Benettin map amplifies coherences and contracts populations after unitary transport. Not Petz or the physical unitary derivative. Distinguish finite-time random-direction rates, optimized singular rates and asymptotic spectrum; user explicitly requested all-time convergence and spectral-radius validation here.
- L8 N4 occupation basis: reflection gives maximal rate γ/70 at every horizon for both couplings, also attained by identity. Integrable random-start rates initially larger in the default run; gap shrank with time and energy-scale matching. Full spectra differed, including larger positive sums for g=0 in occupation and one random basis; no established chaos diagnostic. Direct eigenvalues L8, QR check L4. See `projects/chaos/notes/calculations/fermion-povm-pinching-pilot.md` (Dec 15–16 sections), plot `projects/chaos/calculations/results/amplify_20261216.png`.

## Quantum points and tangent spaces — possibility sets and Bures cones

- 2026-12-16: User wants to understand the quantum point and infinitesimal displacement before testing more Lyapunov models; the space need not be a manifold. Their proposal: one point is the **whole set** `z_P = {ρ : Tr(ρP) > 0}` for a nonzero outcome projector P. Possibility only, not certainty or spectral inclusion. All full-rank states belong to every such set; its complement consists of states supported in ker P.
- 2026-12-16 clarification: general classical–quantum tangent geometry, **not the cat map**. Give equal weight to alternative points and alternative tangents of ordinary states. Measurable responses/transformations count even without a new preparation. Exact finite closed systems first; limits for comparison only. Geometry first, no Lyapunov tests requested.
- Review and source locations: `projects/chaos/notes/theorems/quantum-hamiltonian-tangent-geometry.md` (Dec 16). Exact set evolution `Φ_t(z_P) = z_{U_t P U_t†}`. Possibility alone does not calibrate speed. With calibrated probabilities, fixed-rank proposition motion maps ran P into ker P; for P=support of ρ this is the support component of state motion. The Bures metric cone additionally detects rank opening even when the ordinary matrix derivative vanishes. This is a nearby state alternative, not a new velocity generated by unitary evolution. Excluded-face distance and explicit cone decomposition are candidate proofs.
- **Unresolved:** which physically justified notion of point and equivalence of infinitesimal changes should be privileged? No escape from unitary isometry established, nor a universal no-go for all geometries.
- User rejected artificial amplification (identity already maximizes growth) and detector braids (auxiliary tangent, regular counterexample). Related screens: `projects/chaos/notes/open-problems/quantum-lyapunov-programme.md`, Dec 16 entries.

## Overleaf and Cunlu

- Overleaf: the user requested inline comments on incorrect claims, not source rewrites. Posted 22 comments without editing the manuscript. Local revision-tracked copy: `projects/chaos/latex/overleaf-69c51de37265710e5f86d28f/`.
- Overleaf access in OpenCode: use Overleaf Web MCP via CLI, not Git or a ZIP. Verified 2026-12-14: `npx.cmd --offline --yes overleaf-web-mcp@1.5.0 tree <projectId>` and `files read <projectId> main.tex` with the same prefix worked even with no registered MCP server and web fetch returning 403. If the saved session expires, use `login` with the same prefix for user sign-in. Read the latest revision before edits.
- Cunlu Zhou presentation: live project `6847331c4f6bba32d0bac7e3`, `main.tex`, “Quantum chaos” (six slides when checked). Read access verified; no edits yet. User wants images, personal background and tools used. Prefer the live deck over local drafts.
