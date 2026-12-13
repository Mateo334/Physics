# Observable sensitivity with an exact underlying state

2026-11-25. User explicitly asks to explore observables/probabilities while retaining exact closed-system rho dynamics, without forcing autonomous probability dynamics or a pre-Ehrenfest window.

## Setup

Finite dimension, fixed H and finite fixed nonzero-effect POVM E_i; differentiable initial preparation rho_epsilon, full-rank reference for Fisher formulas; V=partial_epsilon rho_epsilon. Evolve rho and V under the same commutator generator L. Readouts p_i=Tr(E_i rho), s_i=Tr(E_i V). This is exact at every time and requires no intermediate measurement or reduced closure. A restricted preparation orbit requires its own tangent space, not every traceless Hermitian V.

## Kicked-top Petz feedback versus classical stretching — 2026-12-08

[Numerically tested] User requested a semiclassical model, chaotic and nonchaotic
cases, and side-by-side plots. For U=exp(-ik Jz²/(2j)) exp(-iπ Jy/2),
use theta=1.1, phi=0.7, j=5,10,20, rho0=0.8|coherent><coherent|+0.2 I/d,
and the Jz rank-one PVM. Evolve the reference unitarily without measurement;
after every kick feed the common-reference Petz-reconstructed tangent into
the next step. This changes tangent dynamics, unlike scalar resets. The
classical comparator is the maximal singular stretch on the sphere tangent
plane, with the matched rotation and twist. All rates are per kick.

At 64 kicks classical and full traceless-Hermitian Petz-maximal HS rates are,
respectively, 0 and (-0.8428,-0.5572,-0.3788) for k=0, and 0.9701 and
(-1.3705,-1.4714,-1.5148) for k=6, in j order. A single polar coherent
preparation tangent initially normalized by its Petz-readout HS norm gives
at j=10 rates -0.5930 and -1.5030, respectively. Classical k=6 rate at
4096 kicks is 0.9813 for the computed orbit, subject to chaotic orbit roundoff;
not a proof of asymptotic chaos or a classification of the phase space.
The full quantum and classical maxima optimize over different spaces.

The fixed-Jz pinching-feedback maximum is -0.6823 at 64 kicks in both cases:
the final twist commutes with the pinching. Unitary-only HS rate is zero.
Feedback alone therefore induces decay even for the regular rotation.
At each step Petz is a CPTP measure-and-prepare map, so trace-norm contraction
and norm equivalence give ||X_n||₂ <= sqrt(d)||X_0||₂ for Hermitian X.
Thus the maximal fixed-d asymptotic upper rate is nonpositive, although
finite-time HS gains can be positive. No positive classical exponent follows
by taking time to infinity first at fixed j.

Evidence: `../../calculations/code/top_petz_classical_comparison_20261208.py`;
`../../calculations/results/top_petz_classical_comparison_20261208_v2/`
contains comparison.png, curves.csv, source hashes and summary.json. Dense
j=1 validation through 8 kicks gives relative error <7e-16; finite-difference
classical Jacobian error <=4.5e-10 (step 1e-6); source hashes, versions,
tolerances and reference positivity are in the summary. Deterministic, no seed.
An earlier output directory without `_v2` is explicitly provisional: trace
roundoff contaminated its single-tangent results; v2 projects away trace drift.
Do not treat the first output as final.

Checkpoint: this pilot shows negative feedback rates in both controls and
stronger loss on the selected k=6 trajectory, not numerical equality with
classical stretching. No ensemble, detector-orientation, mixture or
semiclassical-limit convergence study. Next discriminating step: compare
matched two-dimensional preparation tangents and vary detector, mixture and
nearby initial conditions before interpreting discrimination or dimension
trends. Feedback is an intervened tangent protocol, not the physical tangent
of the uninterrupted closed quantum state.

### User-requested k=3,4,5,6 comparison

[Numerically tested] Same setup and initial point as above, now k=3,4,5,6,
j=3,5,10,20,40 and 64 kicks; omit the single tangent. At kick 64 the classical
rates are 0.3006, 0.7796, 0.8032, 0.9701. The Petz full-HS maximal rates,
in j order, are respectively
(-1.3063,-1.3592,-1.4177,-1.4028,-1.3763),
(-1.3150,-1.4388,-1.5350,-1.5627,-1.6141),
(-1.2963,-1.4658,-1.3932,-1.5057,-1.5453),
(-1.4620,-1.3705,-1.4714,-1.5148,-1.5737).
The classical 4096-kick rates on the computed trajectories are 0.3262,
0.6640, 0.8849, 0.9813; k=3 here is not a regular control. Orbit roundoff
and finite-time limitations apply.

Artifact: `../../calculations/results/top_petz_classical_k3456_fast_20261208/`
includes figure, CSV and detailed summary; main script
`../../calculations/code/top_petz_classical_k3456_fast_20261208.py`,
rank-one helper `../../calculations/code/top_petz_rankone_transfer_20261208.py`.
Rank-one transfer and Gram formulas were checked against dense calculation
at j=1,3,5, k=3,6, horizons 1,2,4,8: log-singular-value difference
<=1.8e-15. Max classical derivative finite-difference error 4.5e-10,
step 1e-6. Original dense j=40 run was stopped for runtime. No ensemble,
regular orbit, detector variation, or spin/time-limit convergence established.

### Paper's regular-to-chaotic parameter choices

[Numerically tested] User requested the same calculation at the phase-space
examples in Sreeram, Modak and Aravinda, arXiv:2212.01585v3, section II.2,
Fig. 1: k=0.5 regular, 2.5 mixed, 7 described as chaotic. Retain the same
initial point and feedback prescription, j=3,5,10,20, horizon 64. Classical
64-kick maxima are 0.03914, 0.30318, 1.05052 per kick; classical 4096-kick
rates are 0.00164, 0.09614, 1.11390, respectively. Finite-time rates do not
prove the asymptotic orbit classification, especially in the mixed regime.
Petz maximal rates at 64 kicks, ordered by j, are
(-1.1634,-1.1570,-1.2361,-1.2053),
(-1.2738,-1.3634,-1.4066,-1.3850),
(-1.4851,-1.3470,-1.4623,-1.4493).

The prior omission of small nonzero k missed the regular-regime example.
The paper does not claim all k<5 are integrable; it explicitly calls k=2.5
mixed. Evidence:
`../../calculations/code/top_petz_classical_paper_k_20261208.py`,
`../../calculations/results/top_petz_classical_paper_k_20261208/`
including comparison.png, curves.csv, source hashes and checks. The reused
rank-one/dense validation error is <=1.8e-15 in log singular value, and
classical finite-difference derivative error <=5.6e-10. No ensemble or
semiclassical convergence; classical and quantum maxima are on different
tangent spaces. Next compare multiple points, especially regular and chaotic
orbits within k=2.5, before attributing the feedback loss to chaos.

#### 10,000-kick extension

[Numerically tested] Same setup and full tangent optimization, now 10,000 kicks.
Classical endpoint rates for k=0.5, 2.5, 7: 0.000755, 0.111696,
1.106287. Petz rates ordered by j=3,5,10,20:
(-1.211644,-1.237320,-1.298581,-1.353322),
(-1.304764,-1.373208,-1.417104,-1.398917),
(-1.508576,-1.373919,-1.499760,-1.479281).
Spectral-norm rescaling avoids transfer-product underflow. First 64 rates match
the preceding run exactly; short dense comparisons differ by at most 1.78e-15
in log singular value. Command: `python calculations/code/top_petz_classical_10000_20261208.py`;
source hashes, parameters, checks and timings are in
`../../calculations/results/top_petz_classical_10000_20261208/summary.json`,
with curves.csv and comparison.png in the same directory.
Single orbit, no ensemble or convergence study; long chaotic classical
trajectories lose pointwise accuracy. No asymptotic or semiclassical claim.
Next discriminating step remains comparing different initial points, especially
within the mixed regime.

## Results

- [Proved] I_E=sum s_i²/p_i has derivative sum(2s_i dot s_i/p_i-s_i² dot p_i/p_i²). Its square-root logarithmic rate is dot I_E/(2I_E) where I_E>0. Readout rates are not identified with chaos exponents.
- [Proved, existing Fisher bound applied here] I_E<=F_Q(rho,V); common unitary conserves F_Q. The fraction eta=sqrt(I_E/F_Q) is in [0,1] for nonzero V. This is an accessibility measure, not a newly growing global information quantity. Self-contained SLD/Cauchy--Schwarz proof in TeX. Earlier local work: `fixed-povm-relative-entropy-derivative.md`.
- [Proved] Write CV=(Tr E_i V), T_t V=U_t V U_t†. For C nonzero on the chosen invariant ambient tangent space, sup_{CV!=0} ||CT_t V||/||CV|| is finite iff ker C is contained in ker(CT_t). Failure produces arbitrarily large ratios from V=Z+epsilon W, with CZ=0, CT_tZ!=0. Normalizing global tangent magnitude cannot fix this homogeneous ratio. For a restricted domain use the kernel inclusion on that actual domain.
- [Proved analytic control] H=hbar omega sigma_y/2, rho0=(I+r sigma_y)/2 with 0<r<1, V0=(a sigma_x+b sigma_z)/2, sigma_x PVM. The reference is stationary; V is a valid unitary-orbit tangent. p±=1/2, s±=±(a cos omega t+b sin omega t)/2, I_E=(a cos+b sin)², F_Q=a²+b². Arbitrary readout amplification from a small a occurs under periodic regular rotation. No numerical test needed.
- [Numerically tested] Unrestricted initial-generator optimization, separately at each endpoint, for the Mateo probability PVM and four-effect Petz readouts: `Mateo/optimized_readout_pilot.py`, matching-script pilot results `Mateo/optimized_readout_pilot_results_1.json`; previous run retained as `Mateo/optimized_readout_pilot_results_v2.json`. For each readout, all 22 sampled nonzero endpoints across fermions (4), SYK (2), and kicked top (16) had numerical initial-kernel leakage, indicating infinite supremal rate. Minimum relative leakage 0.01745 versus rank/leak tolerance 1e-10; numerical classification is not exact proof for each realization. Pure-depolarized state epsilon=0.001, one run, seeds 23 and 123, L=6/3 particles, N=6, j=3.5, 2 steps, top substeps 2; model sizes/time grids are reduced from source defaults. Self-check compares commutator tangent and explicit Petz norm, and synthetic finite/infinite cases. Endpoint probability optimization corresponds to the original single-direction QR ratio by telescoping, not optimization of a whole QR spectrum. Kernel leakage is a detector visibility effect, not chaos; already present in regular controls. Different endpoints may use different generators, and infinity is a supremum, not an attained finite-generator rate.
- Checkpoint: objective is full commutator-generator optimization, without restricting hidden components. Petz reconstruction has the same kernel as its POVM probability response for full-rank rho: if recovery vanishes, invert sqrt(rho) and pair the resulting effect sum with the evolved tangent to obtain sum_i dp_i²/q_i=0. Thus neither Petz recovery nor fixing generator norm removes the kernel obstruction. The reduced pilot cannot establish results for untested times, seeds or original-size grids. Next, if finite optimized curves are desired, agree on a physically motivated restricted generator family, an informationally complete readout, or a different initial normalization; each changes the question.
- [Numerically tested] User explicitly changed the object: remove initial-readout denominator; fix Hermitian generator HS norm 1 and optimize separately at each t the score log(max_A ||readout_t(-i[A,rho])||)/t. `Mateo/fixed_generator_readout_pilot.py`, matching-script run `Mateo/fixed_generator_readout_pilot_v2/data.json` and probability.png/petz.png in the same folder; v1 retained. Exact optimization uses the largest singular value of the real pure-depolarized orbit-tangent readout map divided by sqrt(2), because the minimum-HS generator realizing a horizontal v has norm sqrt(2)||v||. Eight matched states/readouts per model and kind; epsilon=0.001, L=6/3 fermions, N=6 SYK, j=3.5 top, seeds 23/123, 20 time samples. At t=4 mean scores for fermion integrable/nonintegrable coupling 0/0.96 are -0.14404/-0.15714 probability and -1.33496/-1.34975 Petz; in each case 4/8 paired differences favor the latter. Differences change sign across time; no robust ordering established. Maximum direct reconstructed-norm versus singular-vector discrepancy 3.35e-14. Distinct POVMs, different seeds and numerical scales prevent interpreting probability-vs-Petz scores as a direct dynamical comparison.
- This score is not a normalized growth rate: multiplying the fixed generator norm by c shifts it by log(c)/t, and even a constant norm below 1 gives a negative curve increasing toward zero as 1/t. Reselecting the initial generator at each horizon does not give a single perturbation trajectory. Such baseline/scale effects, tiny particle number, and no convergence assessment obstruct chaos conclusions. Next step, if requested: inspect raw optimum magnitudes and matched paired contrasts over more initial states, parameters and sizes; do not silently reinstate an initial-readout ratio.
- [Proved from finite transport duality] For a specified metric d_ij on outcomes, ||s||_tr=max_{|f_i-f_j|<=d_ij} sum f_i s_i is a norm for zero-sum s. W1(p_epsilon,p0)=|epsilon| ||s||_tr+o(|epsilon|). Pullback to V is a seminorm for incomplete POVMs; it is exact for any time, not a heuristic autonomous probability flow. Physical ground metric must be justified; maximizing potentials can switch, so generic smooth Hessian reasoning is unavailable.
- [Proved] With fixed quadratic output weight W, M=C*WC and q=<V,MV>, dot q=<V,(ML-LM)V>, using HS skew-adjointness of L. If M>0 (IC readout and positive weights), length gain <=sqrt(cond M) uniformly in time. For fixed ambient V, this geometry has no reference-state dependence; it can enter through restricted preparations, normalization or state-dependent output geometry.

## Interpretation / next decision

[Unresolved] Which physically fixed POVM, ground metric and initial perturbation family distinguish chaotic dynamics from regular visibility changes? No claim of intrinsic full-state stretching, new autonomous golden braid, or ALF/CNT/KS/Pesin identity. Candidate choices are statistical accessibility (Fisher, already studied locally) and physically structured transport (new direction). Preserve exact rho and V; do not repeat the prior argument that nonclosure makes the programme impossible.

Standalone derivation: `latex/observable_sensitivity_closed_dynamics.tex`. No pdflatex or tectonic found on PATH on 2026-11-25; NOT compile-tested. No numerical simulations performed.

## Diagonal-readout QR construction — 2026-12-01

[Candidate derivation] User requests a Benettin-style algorithm for the diagonal probabilities while retaining exact closed-system rho and its physical initial-state tangents. Fix an output basis and k initial Hermitian traceless tangents V_a with independent diagonal vectors, k<=d-1. Set C(V)=diag(V) as a real vector, evolve V_a by the same unitary as rho, and perform QR on their output columns. At each step apply the inverse R to the **full** propagated tangent columns, not only their diagonals; propagate those renormalized full lifts to the next step. As long as each output QR is full rank, the product of successive R matrices, including the initial QR factor, reconstructs the original initial-to-final response. QR diagonal sums are frame-dependent finite-time Gram-Schmidt rates, not generally finite-time singular-value rates; use the singular values of the full accumulated product with initial calibration for the latter. Rank loss makes this reset undefined and signals loss of output resolution, not divergent intrinsic instability. This is a QR factorization for selected lifted perturbations, not an autonomous probability-space cocycle, since hidden coherences influence future readout. No intervening measurement is required. Fixed-dimensional output of a fixed set of unitary-evolved initial tangents is uniformly bounded, hence no positive asymptotic rate for fixed initial calibration; transient visibility gain remains possible.

Independent audit confirmed the QR-product ordering, full-lift normalization and rank-loss caveat. Additional exact control: on the entire real Hilbert--Schmidt space of traceless Hermitian tangents, C is an orthogonal projection onto the d−1 dimensional diagonal traceless subspace and unitary conjugation is an isometry; hence C T_t has precisely d−1 nonzero singular values, all equal to one, at every time. This uses full-state initial normalization, not initial probability normalization, and need not hold on a restricted preparation tangent space. A qubit with H proportional to sigma_y and sigma_z readout illustrates both hidden-to-visible rotation (initial sigma_x) and rank loss (initial sigma_z at a quarter-turn); this is regular periodic motion.

Checkpoint: exact rho underneath; construction audited independently and checked against projection/isometry algebra, without upgrading it to an intrinsic spectrum. Next specify a physically motivated family of lifts and probability metric and compare finite-time readout rates with regular controls; no new numerical test.

## Matched kicked-top readout pilot — 2026-12-01

[Numerically tested] Exact unitary kicked-top dynamics for spin j=10,30,80, coherent-state preparation tangents, and six fixed POVM effects E_(a,±)=(I±J_a/j)/6. No intermediate measurement. Compare the probability Jacobian J_n, calibrated by its initial QR factor, with the classical kicked-top map and matched readout p_(a,±)=(1±x_a)/6. The latter is a scaled Euclidean isometry on tangent vectors, so its calibrated singular values are exactly the classical tangent-map singular values in the sphere's induced Euclidean metric; this is a direct classical connection for this particular detector, not a general POVM theorem. Classical and quantum initial preparation derivatives are matched.

For seed 20261201 and kicks n=1,3,12, the largest classical singular values at k=6 are 1.621, 9.108, 12269.878; quantum values at j=80 are 1.574, 2.703, 0.769. At n=1 quantum values for j=10,30,80 are 1.285, 1.499, 1.574. For regular k=0, both singular values remain 1 through 12 kicks at all tested j. At n=12, k=6 quantum largest values j=10,30,80 are 1.030, 1.036, 0.769. These are one trajectory and finite times; k=6 does not establish chaos of this particular orbit, and no semiclassical scaling or limiting exponent is proved. A fixed Jz PVM has initial rank one for the two coherent-state directions, so this two-direction initialization fails there. The six-outcome POVM is not the originally requested single basis PVM; extension to a suitable basis readout remains open.

Evidence: `calculations/code/pure_readout_tangent_pilot_20261201.py`, `calculations/results/pure_readout_tangent_pilot_20261201.json`. Seed 20261201, difference step 1e-6, check tolerance 2e-7: max probability-derivative finite-difference error 5.63e-10, QR telescoping versus direct 9.93e-16, norm 1.09e-14, unitarity 6.51e-14. The code checks QR of direct Jacobians and telescoping R factors, not a separately implemented full-lift reset simulation. Results file refuses overwrite, so reproduce after preserving or moving the existing artifact.

Checkpoint: A matched POVM demonstrates an exact classical tangent-map interpretation on the classical side and short-time numerical agreement on the quantum side, but the sampled longer-time comparison fails strongly. Next test an appropriate single fixed-basis PVM with an explicitly matched classical response and derivative, or establish that a faithful two-direction readout is unavailable in the selected model; assess finite-time convergence with increasing j and regular nontrivial controls. No general classical limit or chaos diagnostic established.

## Literature: classical probability response — 2026-12-01

[From source] Ahmad and Tanzi, *Observable Lyapunov Exponents for Globally Coupled Maps in the Mean-Field Limit*, arXiv:2609.27484v1 (2026), §1.3.1 Definition 1.1 and §1.3.2, https://arxiv.org/html/2609.27484v1 . The authors define scalar observable growth from |D(ψ∘F^n)(v)|, retaining the underlying state and tangent; they study finite-time and asymptotic observable rates, not requiring autonomous observed dynamics. Their §1.4 Example 1.1 has an observable blind to an expanding tangent, and Proposition 1.1 treats equality under specific assumptions. The source is a preprint; do not transfer its special theorems to arbitrary readouts. PDF `papers/ahmad-tanzi-observable-lyapunov-2609.27484.pdf`.

[Candidate derivation] The user's probability-vector formula is the vector-readout analogue with additional initial probability-response normalization, not identical to the paper's scalar finite-time definition. For any bounded scalar observable ψ with |ψ|≤1, T=( (1+ψ)/2, (1−ψ)/2 ) is a binary probability readout, and ||DT D F^n v||₂=|D(ψ∘F^n)v|/√2. Thus its normalized finite-time response is exactly the ratio of the source's scalar responses at times n and 0, where the initial derivative is nonzero; the normalizing constant does not affect the asymptotic rate. Strong prior art for the core construction, without claiming the paper studies the specific quantum-matched T, finite-time QR spectrum, or quantum–classical limits.

[From source] Ott, Rivas and West, *Observing Lyapunov Exponents of Infinite-Dimensional Dynamical Systems*, J. Stat. Phys. 161 (2015), §1.3 and Corollary 3.11, https://pmc.ncbi.nlm.nih.gov/articles/PMC5217760/ . Related observation/embedding results, but their stated theorem assumes induced observed dynamics and other hypotheses; it is not a no-closure theorem for the user's readout.

Checkpoint: user asks whether their precise classical probability-response formula and qualitative relation to classical Lyapunov growth already exist. Strong matching scalar-observable prior art found and exact binary probability embedding derived; general probability-vector and quantum-specific novelty remain unverified. Next search for an explicit vector-probability formulation or quantum-matched application before making a novelty claim.

## Classical Gaussian coordinate readout — 2026-12-01

The user calls the broader classical–quantum probability-readout Lyapunov construction **probabilistic lyaps**, or **plyap**. In the classical picture a measurement Markov kernel assigns an outcome distribution to each phase-space point without itself changing that point. The quantum analogue assigns outcome probabilities to a state via a POVM; a POVM alone does not specify a post-measurement state. Both constructions follow the change in readout probabilities for nearby evolving states. Outcome sets may overlap; simple additivity applies to disjoint sets. The analogy alone does not establish matched classical and quantum perturbation growth.

[Candidate derivation] User proposes separate normalized position and momentum distributions at each classical phase-space point, rather than a finite-outcome vector. On R^(2n), for fixed finite n, assign each coordinate x_j a one-dimensional normal density of fixed width σ_j>0 centered at x_j; equip the direct sum of density-tangent L² spaces with the combined L² norm. Differentiating the jth density gives squared L² norm (δx_j)²/(4√π σ_j³). Thus the readout differential induces a constant positive-definite diagonal quadratic form, uniformly equivalent to the Euclidean tangent norm. For differentiable dynamics defined along the trajectory, the calibrated readout and classical tangent singular-value rates differ by O(1/t), so their asymptotic spectra agree whenever the classical limits exist. Finite-time rates may differ. The constants can depend on n; no infinite-dimensional limit, arbitrary manifold/norm, time- or state-dependent widths, or quantum correspondence follows. Position and momentum distributions are separate readouts, not automatically a single basis PVM.

Checkpoint: The Gaussian construction is a classical example, not a derivation of the user's quantum τ. Next specify quantum preparation/measurement and test matched probability derivatives and limit order; equality of probabilities alone is insufficient.

## Ahmad–Tanzi implications for plyaps — 2026-12-02

Objective/scope: infer consequences of the saved 42-page arXiv:2609.27484v1 for fixed classical Markov-kernel and exact closed finite-dimensional quantum POVM probability-response plyaps, without identifying projected rates with intrinsic quantum chaos. [From source] PDF p. 3 Definition 1.1 Eq. (4) defines the scalar observable exponent by `t^{-1} log |D(psi o F^t)_x v|`, with the full tangent retained; autonomous readout dynamics is not required. Pp. 8–9 Example 1.1 exhibits a detector blind to a positive expanding direction; pp. 9–12 Proposition 1.1 requires diagonal Jacobian, simple spectrum, an invariant ergodic bounded-density measure and observable derivative sublevel bounds to recover all directional rates almost everywhere. Its proof uses Borel–Cantelli to make directional visibility decay subexponentially, not automatic equality. Pp. 4–8 Theorems 1.1–1.2 take N→infinity at each fixed time before t→infinity: for symmetric mean-field observables the response is controlled by the differential of a self-consistent transfer operator and can have a negative upper rate even when microscopic maps expand. These are classical coupled-map/infinite-population results, not quantum-unitary results.

[Reviewed direct derivation] For a fixed finite POVM and differentiable physical preparation family, set `V=partial_epsilon rho_epsilon|0`, `p_i(t,epsilon)=Tr(E_i U_t rho_epsilon U_t^dagger)`, `s_i(t)=Tr(E_i U_t V U_t^dagger)`. Since V is traceless Hermitian, writing `V=V_+-V_-`, `Tr V_+=Tr V_-=||V||_1/2` gives positive and negative outcome-response masses at most `||V||_1/2`, hence `||s(t)||_1<=||V||_1`, `|s_i(t)|<=||V||_1/2`, and `||s(t)||_2<=||V||_1/sqrt(2)` (sharp for a separating binary PVM). For fixed `||s(0)||_2>0`, an exponential normalized response through T requires `T<=lambda^{-1} log[||V||_1/(sqrt(2)||s(0)||_2)]`; transient visibility gain is not excluded. Autonomous fixed-d H gives the stronger statement `limsup_{t→infinity} t^{-1}log||s(t)||=0` when the response is not identically zero: a finite Bohr-frequency sum recurs arbitrarily near any nonzero value. The ordinary limit need not exist because of zeros/small values; if it exists it is zero. For general prescribed time-dependent U_t only the nonpositive upper bound is automatic. Zero initial response makes ratio normalization undefined; a zero final response has log `-infinity` in extended-real convention. With a probability-dependent outcome metric specify positive-probability/regularity assumptions before transferring the Euclidean bound. The source's negative collective rate illustrates loss of macroscopic sensitivity, not negative full-state quantum stretching. Classical Gaussian coordinate readout in the previous section is an explicitly calibrated nonblind control; matching quantum and classical *probability tangents* in a declared joint semiclassical/time limit is still unproved. No quantum theorem, numerical run or literature novelty claim follows from the paper.

[Source audit / unresolved] Paper p. 7 Theorem 1.1 contains `|bar v|` and may yield a zero limiting response even for nonzero `bar v`; take `log 0=-infinity`, and its directional-independence prose excludes `bar v=0`. P. 8 Theorem 1.2's negative upper bound may likewise be `-infinity`, not a finite negative exponent. On p. 37 Appendix A the claimed `C^2` bound on `(eta H_nu/f'_{eta+r nu})'` assumes only `eta in C^2` (p. 28 Lemma 2.12); that bound appears to require an additional derivative of eta, so the quadratic-remainder proof as written has a regularity gap. This does not disprove the stated contraction theorem: a weaker differentiability proof or stronger regularity could repair it; external functional-analytic citations have not been independently audited. Signed response's minus sign on p. 27 is consistent with the shifted-density derivative `-rho'_0` and disappears under the absolute value.

Checkpoint: [From source] classical observable-response prior art and noncommuting population/time limits; [Reviewed direct derivation] fixed-d quantum POVM output-bound obstruction. Open: give a specified probability kernel and matching POVM/preparation family, prove derivative-level quantum-to-classical agreement on a controlled time window, and test the same readout on a regular control. PDF: `papers/ahmad-tanzi-observable-lyapunov-2609.27484.pdf`.
