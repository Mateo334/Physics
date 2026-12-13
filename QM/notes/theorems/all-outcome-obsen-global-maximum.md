# All finite POVMs: binary optimality of the instantaneous OE rate

[Proved, analytic derivation in this workspace; no literature-novelty claim] For finite integer d>=2, a pure state at a differentiable unitary-evolution instant, full-space trace volumes, natural logarithms, and fixed POVM effects during differentiation, every finite outcome count m>=2 has the same exact maximum:

`R_max,m=(DeltaH/hbar) C_d`, with `C_d=2sqrt(p(1-p))ln[(d-1)p/(1-p)]`, where the unique p in (1/2,1) solves `(2p-1)ln[(d-1)p/(1-p)]=2`.

This resolves the higher-outcome gap previously recorded in the binary theorem and numerical notes. Their earlier PGA outputs remain numerical results; the new analytic certificate independently identifies the exact optimum they matched. It does not make an unconverged numerical run globally convergent.

## Deliverable and scope

Full standalone proof: `latex/all_outcome_obsen_global_maximum.tex`. **NOT compile-tested:** no pdflatex or tectonic is available. Independent subagent algebra review checked the global certificate, scalar branches, complex effects, zero probabilities and trace budget. No papers were needed or cited.

Binary attainment uses P=|phi><phi|, phi=sqrt(p)|0>+sqrt(1-p)|1>, with |0>=psi and |1>=i(H-<H>)psi/DeltaH. For m>2, split I-P proportionally into m-1 nonzero effects. Zero energy uncertainty gives zero derivative.

## Relation to energy-level spacing [Reviewed proof; algebraic corollary]

For one fixed finite-dimensional Hamiltonian, ordered energies `E_1<=...<=E_d`, and a **separately prepared** equal-amplitude neighboring eigenstate pair `psi_n=(|E_n>+|E_{n+1}>)/sqrt(2)`, the energy spread is `DeltaH_n=(E_{n+1}-E_n)/2`. Thus its individually optimized instantaneous rate is `R_n=C_d(E_{n+1}-E_n)/(2 hbar)`, including zero at degeneracy. With a specified local unfolding mean spacing `bar_delta_n>0`, the normalized sample `2 hbar R_n/(C_d bar_delta_n)` is **exactly** the unfolded nearest-neighbor spacing. Consequently its empirical distribution merely reproduces the chosen spacing statistic; it does not supply independent evidence for chaos, and the optimal POVM changes with the pair. The unnormalized mean over all adjacent pairs telescopes to `C_d(E_d-E_1)/[2 hbar(d-1)]`, insensitive to level correlations. For chaos comparisons first select a symmetry sector and define unfolding and energy window; neither exact identity implies spectral statistics universally diagnose chaos.

For a general pure preparation `psi=sum_n c_n |E_n>`, `DeltaH²=sum_{n<m}|c_n|²|c_m|²(E_n-E_m)²`. It depends on the state's spectral weights, not only on an unfolded nearest-neighbor spacing distribution; even for a fixed spectrum an eigenstate has zero rate, while a balanced superposition of extreme levels attains `C_d(E_d-E_1)/(2 hbar)`. A universal state- and measurement-independent relation to level repulsion therefore does not follow. A useful further test would have to fix a physically motivated preparation/readout family *before* comparing dynamical and spectral ensembles; the present optimized instantaneous rate does not establish such a connection.

## Directional interpretation [Candidate proof]

For any unit horizontal u at ψ (FS real inner product Re⟨u|w⟩), freeze the binary analyzer ζ=√a ψ−√(1−a)u at a=p*. Then dp₁[w]=−2√(a(1−a)) Re⟨u|w⟩, so dS[w]=C_d Re⟨u|w⟩ and classical FI on w is 4(Re⟨u|w⟩)². Time velocity corresponds to u=−iη. Every horizontal w is a possible unitary velocity (generator iℏ(|w⟩⟨ψ|−|ψ⟩⟨w|)), hence the all-outcome bound gives max dS[w]=C_d||w||. All maximizing differentials for nonzero w coincide by real Cauchy–Schwarz, not necessarily the POVMs. Reoptimizing on transported initial tangents therefore gives no stretching under common U. Fixed initial optimizer instead reads a projection. For L=ln(d−1), x=2p*−1 solves x(L+2atanh x)=2, hence x=2/L+O(L⁻³), C_d=L+2/L+O(L⁻³), not L+o(1/L).

## Global certificate, not a merging assumption

Normalize speed to one, so dotrho=-X, X=|0><1|+|1><0|. For every PSD effect set a=E00, b=Re E01, c=E11, V=Tr E. The rate is the sum of f(E)=2b ln(a/V), with zero-probability contributions defined by the actual zero derivative.

Put D=d-1, t=sqrt((1-p)/p), u=t². Stationarity gives ln(D/t²)=2(1+t²)/(1-t²). Define:

- `k=2t/[D(1+t²)]`
- `nu=2t/(1-t²)-2t³d/[D(1+t²)²]`
- `mu=-2ln[D(1+t²)/t²]+2nu/t`
- `lambda=nu/t²-2/t`

The common Hermitian certificate is `Lambda=lambda |0><0|+(mu/2)X+nu |1><1|+kI`. Its trace is `lambda+nu+kd=4t/(1-t²)=C_d`. The crucial global statement is `f(E)<=Tr(Lambda E)` for EVERY PSD effect, not merely first-order KKT stationarity.

For a>0, let x=b/a and y=V/a. PSD gives c/a>=x² and y>=1+x². Since nu>t>0, the effect inequality follows from

`G(x,y)=lambda+mu x+nu x²+ky+2x ln y >=0`, for all real x and y>=1+x².

### Complete scalar proof

1. Identities: `lambda+k=2t³[(3d-2)+(d-2)u]/[D(1-u)(1+u)²]>0`; `mu/2+ln(1+u)=-2u/(1-u)-2ud/[D(1+u)²]<0`; `nu/t-1 >= (1-u+7u²+u³)/[(1-u)(1+u)²]>0`; also 0<k<1.
2. For x>=0 minimize y at1+x². F(x)=G(x,1+x²) satisfies F(t)=F'(t)=0 and `F''=2(nu+k)+4x(x²+3)/(1+x²)²>0`. Thus F>=0.
3. For x=-r<0, the constrained minimizer is y=max(1+r²,2r/k). Let r_-<1<r_+ solve k(1+r²)=2r. Since k(1+t²)=2t/D<=2t, r_-<=t.
4. For r<=r_-, the minimum is `g(r)=lambda+k-r[mu+2ln(1+r²)]+(nu+k)r²>0`, using step1 and r<=t.
5. For every r>0, unconstrained minimization over y>0 gives the lower bound `h(r)=lambda-mu r+nu r²+2r-2r ln(2r/k)`. At r_-, h=g>0. At r*=1/t>r_-, h=h'=0; h''=2nu-2/r changes sign exactly once and h''(r*)>0. Thus r* is the only local minimum; any other stationary point is a maximum. Since h tends to +infinity, its minimum on [r_-,infinity) is at r_- or r*. Both are nonnegative. The actual constrained gap is always >=h, even when the unconstrained minimizing y is infeasible.
6. This handles d2 without any special-case assumption on the sign of lambda. For a=0, PSD gives b=0 and Tr(Lambda E)=nu c+kV>=0. Along a differentiable pure-state lift the outcome probability is O(time²), so its entropy derivative is zero.
7. Summing the effect inequalities and using completeness yields rate<=Tr Lambda=C_d, independently of outcome count. Binary attainment and proportional splitting prove equality for every finite m>=2.

The proof does not require effects to have isotropic complement blocks; arbitrary complex effects and all cross-complement couplings are included. No rate-nondecreasing pair-merging lemma is asserted. This is a direct replacement for the proposed induction.

## Numerical sanity check

[Numerically tested, not a premise] `calculations/code/test_obsen_multioutcome_dual.py`; output `calculations/results/obsen_multioutcome_dual_test.json`. Float64, SciPy brentq xtol1e-14, deterministic dimensions 2,3,4,8,21,256,4096. At each dimension, 30,001 uniform x points on [-30,30] plus both exact contact x values, with y minimized analytically; local bounded minimization near sampled minima. Assert tolerance -1e-9, smallest sampled gap approximately -2.24e-14 (roundoff), with contacts at x=t and x=-1/t. This finite-domain numerical check is not a global proof. Python3.11.9, NumPy2.2.3, SciPy1.15.1.

[Numerically tested, independent random starts] `calculations/code/check_obsen_random_start_alignment_20261126.py`, output `calculations/results/obsen_random_start_alignment_20261126.json`: seed 20261126, two random starts each at d=2 and d=21, two outcomes, 1000-iteration cap, no analytic-optimum seed. After outcome permutation, the best-matching effect is within full-space Frobenius distance 2.57–3.70e-7 of the predicted `P=|phi><phi|`; coefficient discrepancies are at most 1.18e-10 in magnitude and projected-gradient residuals 1.40–2.15e-6. The computed coefficients exceed the analytic bound by ~7.1e-11 (d=2) and ~1.18e-10 (d=21) because effect eigenvalues reach approximately -4.5e-11; **these rounded candidates are not strictly feasible and the discrepancies are not counterexamples**. Completeness errors are zero at saved precision. Each run stopped when no step improved by >1e-12, not at a specified residual threshold; this is a small reduced-family numerical confirmation of the effect orientation, not an independent global-optimality or convergence proof. Command from `projects/chaos/`: `python calculations/code/check_obsen_random_start_alignment_20261126.py`; Python3.11.9, NumPy2.2.3, SciPy1.15.1; optimizer SHA-256 `794623379fb8587332f9da9f9c69ffe4cbf2d2af240a368b9c25cf6aedf6954b` (file hash independently checked).

## Limitations

Not a mixed-state, common-ensemble-POVM, restricted-measurement, finite-time, continuous-outcome, ALF/CNT, or chaos theorem. No derivative at a delta-kick discontinuity is claimed. Effects are selected for a chosen instant and held fixed during differentiation.
