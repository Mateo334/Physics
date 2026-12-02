# Complete research catalog — load selectively

The full pre-cleanup index is retained here. Start with `INDEX.md`; use this catalog only to locate a task-specific note. Historical entries are retained for provenance, not all are current recommendations. The all-outcome OE proof supersedes earlier numerical optimality conjectures; the probability-response proposal is not an established Lyapunov theory.

## Core research
- [Current Lyapunov decision ledger](open-problems/quantum-lyapunov-programme.md) — authoritative November 25 synthesis and corrections; read before presenting probability response, noninvertibility or conditional maps as new solutions.
- [Additional finite-time candidates](open-problems/additional-finite-time-candidates.md) — stellar roots, transport geometry, reduced spectra and Krylov screening; novelty relative to the notebook and exact obstructions.
- [Matej's notebook research map](matejs-notes-research-map.md) — primary user ideas, golden-braid priority, parameter-space geometry, conditional tangents, generating history cones, OE gaps and K-property; source-section/line pointers and explicit status caveats.
- [Current results summary](../latex/current_results_summary.tex) — standalone concise LaTeX summary with definitions, proved results, numerical checks and open gaps; not compile-tested (2026-11-22).
- [OpenCode LaTeX rendering fix](opencode-latex-fix.md) — concise cross-PC workaround for the obsolete `yogaNode` API; user-confirmed working.
- [Current research context](RESEARCH_CONTEXT.md) — scope, conclusions and boundaries; [workspace operations](workspace-operations.md) holds sync checkpoints and technical history.

## Definitions and theorem notes

- [Coherent reconstruction and classical chaos](theorems/coherent-reconstruction-chaos.md) — driven-sphere horseshoe argument, projection-strain identity and exact spin-1 derivative counterexample; not an exact quantum factor.
- [Stationary current and classical chaos](theorems/stationary-current-chaos.md) — uniform-density 18-dimensional realization, analytical parcel horseshoe, finite-cover check and physical-tag obstruction.
- [Observable sensitivity with exact closed dynamics](theorems/observable-sensitivity-closed-dynamics.md) — retain rho and its tangent; accessibility fraction, hidden-tangent infinite-gain criterion, regular-qubit counterexample, transport geometry and fixed quadratic strain.
- [Exact readout-dynamics closure](theorems/readout-dynamics-closure.md) — necessary and sufficient commutator-span criterion for all-state closure; affine flow and tangent equation, explicit nonclosure witness and restricted-family caveat.
- [Quantum Hamiltonian and tangent geometry](theorems/quantum-hamiltonian-tangent-geometry.md) — exact projective-state isometry versus operator-valued displacement tangent; ordered Hessian replacement, semiclassical limits, Gaussian counterexample, standalone LaTeX (not compile-tested).
- [Global OE maximum for every finite outcome count](theorems/all-outcome-obsen-global-maximum.md) — binary optimality proved for all finite POVMs in pure-state unitary tangents, via a global individual-effect certificate; resolves the higher-outcome gap.
- [Global binary-POVM instantaneous OE maximum](theorems/binary-obsen-global-maximum.md) — original binary proof via projector domination, scalar uniqueness and explicit KKT certificate; now extended to every finite outcome count above.
- [OE rate, QFI, and possible Pesin bridge](theorems/observational-entropy-qfi-pesin.md) — exact Fisher-speed bound and pure-state scaling; tangent-variable distinctions, solvable coarse-grained example, concise LaTeX and explicit unresolved bridge.
- [Classical chaos diagnostics versus quantum spectral tests](definitions/classical-chaos-diagnostics.md) — Lyapunov exponents, KS/topological entropy, mixing, Pesin assumptions, Bethe ansatz and level statistics; standalone LaTeX overview.
- [Fixed and optimized measured relative entropy differentials](theorems/fixed-povm-relative-entropy-derivative.md) — full-rank derivatives, unitary tangent, SLD Fisher response, and time invariance of the optimized quantity.

## Literature
- [Wang–Wang–Wu physical distance](papers/wang-wang-wu-physical-distance.md) — Wasserstein basis probabilities; pseudometric and explicit finite-time interpretation of a formally asymptotic exponent.
- [Soledad Gonzalo Cogno reading collection](../../neuroscience/papers/soledad_gonzalo_cogno/README.md) — computational-neuroscience papers, source annotations and a concise physicist-oriented standalone [LaTeX introduction](../../neuroscience/soledad_gonzalo_cogno_intro.tex); access limitations recorded, not compile-tested.
- [Geometric quantum mechanics sources](papers/quantum-geometric-mechanics-sources.md) — Ashtekar–Schilling and Hackl et al.; projective Killing flow, variational projection, verified pages and conventions.
- [Quantum tangent-response sources](papers/quantum-tangent-response-sources.md) — commutator Gram spectrum, OTOC averaging, Moyal derivatives and Goldfriend–Kurchan distinctions; source-check/search ledger.
- [Deffner: information production and quantum speed limits](papers/deffner-information-production-speed-limit.md) — precise link to our sharp pure-state OE rate, trace-norm/QFI speed and integrated fixed-POVM bound; finite-time rate conventions and Wasserstein-formula caveat.
- [Goldfriend–Kurchan quantum Pesin construction](papers/goldfriend-kurchan-pesin.md) — checked weak-noise entropy determinant, perturbation-QFI interpretation, limits and distinctions from fixed-POVM OE.
- [Probing chaos and criticality with OE](papers/probing-chaos-criticality-oe.md) — 2026 numerical phase-space POVM/Lyapunov correspondence, transition diagnostics and finite-shot resolution tradeoff.
- [Observational entropy in the kicked top](papers/observational-entropy-kicked-top.md) — verified Jz coarse-grainings and rate definitions; exponential deficit relaxation is distinct from linear entropy growth.
- [Binary shifts: source check and exact ALF calculation](papers/binary-shift-alf.md) — Størmer §9; zero-CNT examples have an explicit ALF partition of rate log 2; exact local-partition supremum.

## Numerical calculations

- [Kicked-top Haar-pure-state energy spread K=2,4,6](calculations/kicked-top-haar-energy-spread.md) — 5000 samples per K, distribution plot and exact Haar invariance; no chaos contrast for this ensemble and common instantaneous generator.
- [Quantum tangent geometry checks](calculations/quantum-tangent-geometry.md) — exact Gaussian centroid growth with constant QFI/overlap; seeded ordered polynomial derivative versus incorrect commuting Hessian.
- [Resolved rotor: 100-state mean energy uncertainty times ln2](calculations/rotor-100coherent-energy-ln2.md) — d512, K4–12, random position centers and p0=0, first kick; plot with standard errors and d1024 cutoff check.
- [Two-state rotor energy uncertainty](calculations/kicked-rotor-d2-energy.md) — K=8–13, fixed hbar=2pi/64, immediately after first kick; analytic two-state check and severe-truncation caveat.
- [Fixed four-outcome OE curves attaining optimized initial slopes](calculations/obsen-attained-rate-models-m4.md) — d256 SYK, top K6 and rotor K10; three-panel plot with tangent lines and frozen model-specific POVMs.
- [Four-outcome constant versus dimension](calculations/obsen-constant-m4-dimension.md) — 14 dimensions d=2–4096, exact reduced PGA in 45.5 seconds; PNG/PDF curve and CSV, lower-bound and restart caveats.
- [Matched kicked-top, rotor and SYK instantaneous rates](calculations/kicked-models-d256-m10-compare.md) — d=256, ten outcomes; energy uncertainty, physical-time QFI and common attained coefficient 5.8783229964; rotor cutoff checked.
- [Two SYK realizations: instantaneous PGA, energy uncertainty and time QFI](calculations/syk-instantaneous-pga-pair.md) — N=16, ten-outcome full-space POVMs, vacuum preparation, two disorder seeds; verified attained rates and constant physical-time QFI.
- [SYK single-Majorana probe QFI](calculations/syk-majorana-probe-qfi.md) — N=16 vacuum evolution, exact constant FQ=2 verified and plotted; parity and operational caveats.
- [100-coherent-state kicked-top QFI](calculations/kicked-top-qfi-100-coherent.md) — fixed-Jy angle QFI and physical-time QFI for the two-half-period drive; j=10, eight K values, 50 periods, seed 20261122.
- [Kicked-top j=10 fixed-Jy time-translation QFI through 50 kicks](calculations/kicked-top-j10-Jy-time-translation-qfi.md) — eight K values, normalization and coherent-state checks, one combined figure and full numerical CSV.
- [d=21 kicked rotor: low-initial-entropy fixed POVM, K=10 vs K=0](calculations/kicked-rotor-d21-low-initial-fixed-povm-K10-K0.md) — three-kick penalized fit and plot, full-effect Dykstra ascent, pronounced K10 momentum aliasing and unconverged optimizer.
- [K=10 rotor fixed-POVM derivative-linearity optimization, d=64](calculations/kicked-rotor-K10-fixed-povm-linearity-penalty-d64.md) — 50-point mu=1 interval objective, four starts, 501-point check, plot and convergence/cutoff caveats.
- [K=10 rotor, one fixed POVM through three kicks](calculations/kicked-rotor-K10-fixed-povm-kicks0to3.md) — four-point stroboscopic OLS slope optimized over unrestricted four-effect POVMs, d64 alias check and d768 cutoff result.
- [K=10 kicked-rotor post-kick instantaneous POVM rates](calculations/kicked-rotor-K10-postkick-instantaneous.md) — after kicks 1 and 2 with distinct optimized POVMs, d=64 cutoff artifact versus d=512 fixed-hbar check, and entropy plots.
- [d=64 Gaussian kicked-rotor free interval and four-outcome POVM](calculations/kicked-rotor-gaussian-free-d64-obsen.md) — measured momentum variance and fourth moment, assumed torus effective Planck constant, explicit attainable slope and verification.
- [Pure-state instantaneous OE coefficient at d=1024](calculations/pure-state-obsen-instantaneous-coefficient-d1024.md) — exact 2D reduction of unrestricted 1024D POVMs, ten-outcome numerical coefficient lower bound, and d=21 check.
- [Thirty coherent states, ten-outcome POVM, j=50 pilot](calculations/kicked-top-30-coherent-ten-outcome-j50.md) — d=101 feasible K=3,6 pilot, but strongly unconverged; runtime and restart limitation documented.
- [Kicked-top instantaneous rate: 20 pure/mixed preparations](calculations/kicked-top-instantaneous-ensemble20-mixed.md) — common four-outcome POVM for ten coherent pure and ten depolarized coherent mixed states, K=3,6, with convergence and strict-feasibility checks.
- [Kicked-top instantaneous POVM-gradient optimization](calculations/kicked-top-instantaneous-povm-gradient.md) — spin 10, four- and ten-outcome projected ascent, exact four-to-ten lifting, phase-resolved derivative and solver caveats.
- [Gradient-optimized kicked-top observational-entropy slopes](calculations/kicked-top-gradient-optimized-obsen.md) — four-outcome unrestricted fixed POVMs for k=3,6, matched and heuristic pre-Ehrenfest windows; sharp jumps and optimizer caveats.
- [Kicked-top Husimi phase space and parameter animations](calculations/kicked-top-husimi-k3-k6.md) — same initial coherent state after five kicks, two static densities and k-sweep animations, including a 50-fps 1080p version.
- [Four-model observational entropy, one graph](calculations/four-model-obsen-100-states.md) — SYK, kicked tops at k=2,4,5,6, Bose--Hubbard and GOE; 100 coherent preparations each, five kicks and normalized fixed-PVM observational entropy.
- [Kicked-top Chernoff observational entropy across POVM ranks](calculations/kicked-top-chernoff-observational-povm-ranks.md) — fixed Jx/Jz PVM blocks and an unsharp full-rank Jz POVM with discarded Lüders backaction; k-distinction beyond rank-one Jz.
- [Coupled kicked tops: OE versus positive classical exponents](calculations/coupled-kicked-tops-obsen-lyapunov.md) — product phase-space PGM, 100-state mean, two-top tangent-map QR exponents, and short pre-Ehrenfest slope comparison.
- [Kicked-top outcome relative entropy](calculations/kicked-top-relative-entropy.md) — matched 100-state fixed-POVM comparison with/without unrecorded Lüders backaction, plus exact full-record history comparison.
- [Simple kicked-top code and classical Lyapunov comparison](calculations/kicked-top-simple-povms-lyapunov.md) — paper/random-axis POVMs, 20-state and 20-PVM averages, tangent-map exponents, and window-sensitive short-time entropy slopes.
- [Kicked-top observational entropy](calculations/kicked-top-observational-entropy.md) — j=200, four fixed POVMs; single-state plots and 20-coherent-state averages for k=4,5,6,7 through 20 kicks.
- [SYK fixed-POVM observational entropy](calculations/syk-observational-entropy.md) — four plots: occupation and particle-number PVMs and their unsharp counterparts; N=16, one disorder realization.
- [Continuous SYK8 Benettin readout](calculations/syk8-benettin-readout.md) — 20 random generators, full-rank reference, HS readout rescaling and finite-time gain distribution.
- [Kicked-top Frechet check](calculations/kicked-top-frechet.md) — spin 10, fixed Jz measurement; finite-difference verification through 200 kicks, semilog plots and exponential fits show no convincing growth in tested windows.

## Open problems and conjectures
- [Intermediate linear observational-entropy growth](open-problems/observational-entropy-linear-growth.md) — conditional conjecture; commuting-POVM counterexample to a universal chaos implication.
- [K-property and positive ALF: proof foundations](open-problems/k-property-positive-alf.md) — tracial formulation, an exact conditional-expectation sufficient condition, and the remaining gap to the general implication.
- [Mixed kicked-top reconstruction](calculations/mixed-top-reconstruction.md) — directional Benettin readout and classical control.
- [Pure SYK diagonal readout](calculations/pure-syk-diagonal.md) — phase perturbation, quadratic and quartic controls.
