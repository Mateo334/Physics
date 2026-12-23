# Fermion POVM and pinching Benettin pilot

## Wave-function spreading: paper aliases and decisions

[From source] Local labels for this discussion:

- [A: Borgonovi, Izrailev, Santos](https://arxiv.org/abs/1802.08265), Eqs. 10–11, Figs. 1–2. Quench an H0 eigenstate, measure participation in that fixed basis. Approximate growth rate 2Γ uses survival decay, not RMS energy width. No matched evolving integrable comparison in those examples.
- [B: Balasubramanian et al.](https://arxiv.org/abs/2202.06957), Sec. II, Fig. 12. Krylov mean depth; early-time optimization is not global. For one-sided thermofield-double evolution the spectrum fixes the weights. Uncorrelated levels with matched mean density lose the peak and decline; not a general initial-state result.
- [Paper C: Flambaum, Izrailev](https://arxiv.org/abs/quant-ph/0103129), Secs. III–VI. Initial mean-field basis state; cascade estimate for Shannon entropy growth Γ ln M. Exponentiated entropy is not inverse collision probability in general.
- [D: Torres-Herrera, Santos](https://arxiv.org/abs/1702.04363), Figs. 1–2. Site-basis spin starts; entropy grows also in integrable examples. Late averaged survival hole and entropy bulge probe spectral correlations, not independent evidence of instability.

**Approach C** means free hopping leads, not paper C. Configuration participation is 1/Σ p² over configurations; physical participation is N²/Σ ⟨nⱼ⟩² over sites. Here γ(t) is a log derivative of mean occupation participation, not A's Γ.

[Numerically tested] Shelved as a robust chaos criterion: hopping-matched controls explain most early growth; the modest physical excess for core eigenstate starts nearly disappears on averaging occupation starts. Reopen only with a distinction surviving matched transport and preparation controls. Not a universal no-go. [Heuristic] Independent spins with fields g/j and z starts can mimic near-exponential growth over a window; this is not a disproof of A's quantitative rate relation.

## Paper A: independent hopping and density quenches, 2026-12-22

[Numerically tested] Separate from feedback. Open half-filled chain, t=V=1, split the signed second-neighbor hopping and unshifted density product in `fermion_sparse_staged_20261204.hamiltonian` with coefficients t',V' independently in (0,.12,.24,.48,.72,.96), including zero. Fixed H0 eigenbasis within reflection sectors. Eight nondegenerate starts closest to each sector mean per sector; within-sector gap cutoff 1e-10. L8 even sector has two degenerate vectors excluded as starts; participation uses the eigensolver basis there (basis-sensitive), survival independent of that choice.

From `projects/chaos`, OPENBLAS_NUM_THREADS=1, `python calculations/code/fermion_gamma_20261222.py 8 .005` (SHA256 7DB967690BB24C456A28D43892693EE304109C1D40457D45C73E8EDA42928ECE; deterministic, no seed; exclusive `calculations/results/gamma_20261222_L8_0.005.csv`). Norm/stationarity tolerance 1e-10. Following [A](https://arxiv.org/html/1802.08265v2) Eqs. 10–11 and Figs. 1–2, average survival W over starts, subtract exact diagonal floor F, divide by 1−F. Our window: first .8 to first .2 crossing by time 20; minus log-linear slope with free intercept, split at .4 to test curvature. Compare log slope of mean participation over same window with twice fitted rate. No quench: stationary by construction. RMS energy width across starts is distinct from fitted rate; exactly proportional to coupling along rays by H0 eigenstate preparation.

L8: on t'=V'=.12,.24,.48,.72,.96 effective rates .324,.711,1.594,2.358,3.165, late/early slopes 1.40–1.65. At .96 hopping alone 2.933 vs density alone .883. Density alone .12,.24 never reaches window end. Across completed nonzero fits participation slope / (2 Gamma) .278–.591. Not evidence of a stable exponential or a chaos threshold; finite window and size, no nonstationary integrable control.

Same command for `8 .0025`, `12 .005`, `12 .0025`; CSV names `gamma_20261222_L{L}_{dt}.csv` with dt as 0.005 or 0.0025. Halving dt changes no missing fits and moves Gamma by <.017, split ratios by <.007 and participation ratios of slopes by <.005 across both grids. L12 finer diagonal Gamma .122,.701,1.680,2.639,3.588; participation slope/(2 Gamma) .603,.796,.866,.878,.884 but late/early slopes .306,1.217,1.429,1.471,1.488. Density alone .96: .790, .967, 1.077 respectively. Hopping alone .96: 3.243, .826, 1.468. Improved slope agreement does not imply a constant rate. L12 has 83/472 and 72/452 degenerate H0 sector vectors; as above excluded as starts but included as destinations. No degeneracy-basis robustness check.

[From source] A Eq. 15 proposes an association, not a theorem. Strongly chaotic spin-chain evidence against universal proportionality: arXiv:2211.10451 Fig. 12 and Eq. 25 rescale KS by L and LDOS width by sqrt(L), with logarithmic fit; arXiv:2307.05681v2 Fig. 10 compares participation with exp(2 sigma t/hbar), Eq. 35 gives classical width of order sqrt(L). At fixed coupling and spin the reported scalings give different L powers. Not an exact asymptotic proof or a comparison of independently fitted survival Gamma to KS.

## C: expansion into free leads, 2026-12-22

[Numerically tested] Same 16 L8 starts as A above, vacuum on m=5,7 sites each side. `OPENBLAS_NUM_THREADS=1`, `MPLBACKEND=Agg`, `python calculations/code/fermion_escape_20261222.py` from projects/chaos, SHA256 FC4E47B7C35D830DECB07D453C527B56925E3825D381D3C26330E033B3D1D83B. Exclusive `calculations/results/fermion_escape_20261222.{csv,png}`. No randomness. Open, unit NN hopping throughout including contacts; models 0 free, 1 core V=1, 2 core V=1 plus t'=V'=.96, no other couplings. Integrability of attached model 1 not assumed. Exact closed dynamics via sparse expm_multiply t=0:.04:4; norms, initial eigenstates and interacting core blocks checked at 1e-10. R from averaged squared distances outside per particle, F mean fraction outside, mean of full occupation-basis participation, gamma log derivative of this mean via Schrodinger equation (interior centered difference discrepancy <.05).

Through t=2 max lead-length differences R .00233, F 1.24e-6, participation .069, gamma .00150; by t=3 gamma differs by up to .651. Not a convergence proof. On exploratory [1,2] m=7 gamma ranges 1.496–1.613, 1.345–1.472, 1.017–1.343 respectively. Free expansion alone mimics a plateau. Model 2 leads participation at 1 but falls behind free by 2. Not A's survival Gamma or a chaos criterion.

### C: hopping-matched controls, 2026-12-22

From `projects/chaos`, OPENBLAS_NUM_THREADS=1, MPLBACKEND=Agg, `python calculations/code/fermion_matched_20261222.py 5` and `7` (SHA256 AC9C7DA460FA9F7307AAA4B537E8DA3B39E9D140A10BFF0BB3F02541BAC8D664), `python calculations/code/fermion_matched_report_20261222.py` (1DD7B15346F0355DC25FABA59B01F3BBC2FBF47CF8DC4DAF1E3A0AF96001C482). Exclusive `calculations/results/matched_20261222_m{5,7}.npz` and `matched_20261222.png`. Same geometry, 16 A starts and all 70 occupations. Interacting V=1 with t',V' independently 0:.24:.96 (corners only for m=7); y=-1 sentinel for free V=V'=0 at same t'. No randomness. Chebyshev orders 0–99 scaled by maximum absolute row sum; last four coefficients <1e-15, norm and interacting diagonal grid core matrix checks 1e-10, prior expm_multiply mean participation agreement 1e-8. Independent free occupation check via all 4x4 minors of the one-body propagator at .24, m=5, t'=0,.96, ensemble means tolerance 1e-10.

Preselected first gain of .5,1,2 in 16/sum of squared mean site occupations per state, linear interpolation on 0:.02:2, omit unmatched, check .04 and common cohort. Report geometric mean paired ratios of configuration participation minus one, not rate or ratio of ensemble means. Fixed-time check .24 from earlier unsubmatched peak. Isolated core gap ratios pooled within reflection sectors, discard outer floor(10%) each end, omit adjacent pairs with max gap <=1e-10. Independent direct reflection-folded spectrum calculation (same grid, stdout only): L8 corner ratios (00,0V,t0,tV) .441,.598,.492,.551; L12 .310,.541,.532,.543. L12 nonzero grid .497–.551; exact degeneracies at origin complicate comparison to Poisson. No L12 dynamics in C.

[Numerically tested] All hits for both ensembles and all grid points. At .24 A mean participation free t'=0 / free .96 / interacting .96,.96: 26.5455 / 30.9833 / 31.6348; centered log-mean slopes step .02: .868 / 1.806 / 1.942 (step .04: .866 / 1.799 / 1.934). Matched +1 effective site, corner order above, A excess percentages 2.22,6.47,4.39,4.23 vs occupation ~0,~0,-.02,-.01. L8 gap ratio Spearman over grid for +.5,+1,+2: A .273,.585,.545; occupation -.124,-.046,-.223. At +2 A both .96 only +.49% vs density-only +9.33%. Max absolute paired log-ratio change .00672 on coarser mesh, 1.63e-7 across lead lengths at corners. No robust preparation-independent excess. Matching effective sites does not match density profiles or times.

## Coherence amplification and population contraction, 2026-12-16

[Numerically tested] L8 full 4899-mode direct spectra, same commands as L4 below replacing 4 by 8 and using 5 BLAS threads. γ=1, Δt=.2. In order g=0/.96, occupation max 1/70 both, 35/32 saturated within 1e-10, 3341/3140 positive (>1e-10), positive sums 20.4699/17.3539. Random1 maxima .01428571429/.01428522611, saturated 4/0, positives 2940/2850, positive sums 11.5217/9.5318. All absolute sums of signed rates <1.34e-10. Independent check: at gap tolerance 1e-10 the commuting Hermitian space has dimension 74/70; occupation diagonal ranks 39/38 at that tolerance using products of equal-energy real eigenvectors. The scan's restricted diagonal-only nullity 31/32 uses arbitrary eigenvectors in degeneracies, not the full commutant. For g=0 even a random basis leaves at least 74−70=4 commuting null directions.

`python calculations/code/fermion_amplify_scan_20261216.py` (SHA256 196813F0A702EF261DFF88DF3D0411BF05B38666B9CC422129423A310B95CF7C, one BLAS thread) → `calculations/results/amplify_scan_20261216.csv`; `python calculations/code/fermion_amplify_plot_20261216.py` (MPLBACKEND=Agg) → `calculations/results/amplify_20261216.png`. Eight matched normalized Gaussian Hermitian traceless starts in detector coordinates (seed 20261216), three complex QR bases seeds 20261217–19. Trace/Hermiticity/reference normalization tolerance 1e-9; gain bounds, energy/identity closed forms and γ=0 rates checked to 1e-10. Occupation mean rates at N=1000, Δt=.2 for γ=.25,1,4: .000914/.000754, .008248/.007246, .050025/.047680; matching centered H HS width by dividing H(.96) by 1.33106424 gives .007869 for γ=1. At N=5000 default rates .011874/.011856, still below the maximum. At fixed T=40 γ=1, Δt=.05,.2,.8 give .006918/.005599, .006916/.005597, .007987/.007668 (for .05 reran scan run(g,'occupation',1,.05,1.,800) with 800 added to checkpoint tuple, stdout only). Basis dependence and energy scale confound chain discrimination; no size or symmetry-sector robustness established. Full QR only L4.

User's auxiliary map, not Petz or the unitary derivative. [Candidate proof] On traceless Hermitians each step has HS norm α=exp(γΔt/d), smallest singular value β=exp(−γΔt), absolute determinant one by multiplicities d²−d and d−1. For N steps in any fixed basis the intersection of kernels of P Ad_U^k, k=1..N, has dimension at least d²−1−N(d−1). Thus for N≤d the maximal finite-time log singular rate is exactly γ/d, even for random bases. A random start measures a directional rate, not this maximum.

Open L8 N4 reflection permutes occupation configurations, with 6 palindromes and 32 two-element orbits. Choose a simultaneous energy/reflection eigenbasis. The 70-dimensional real span of its projectors commutes with H, but its occupation diagonal is constant on each of only 38 orbits. At least 32 independent kernel directions are therefore traceless, commute with H, and have L(X)=αX. This proves equality at every N and for the spectral radius, for both couplings and any γ, Δt>0. Energy-basis and identity controls give the full two-level spectrum analytically. No pairwise symmetry follows.

[Numerically tested] Commands from projects/chaos: `python calculations/code/fermion_amplify_20261216.py 4 occupation` and repeat with `random1` (OPENBLAS_NUM_THREADS=1, SHA256 166D94C5B77FF7D2FCB752246FF8D8B62481C8A251212EB5DDBE6F206F43E341). Outputs `calculations/results/amplify_{L}_{g}_{basis}_20261216.npz`, exclusive. γ=1, Δt=.2. Dense real HS matrix (Helmert diagonal + symmetric/imaginary pairs), direct eigenvalue moduli vs full QR at N=100,1000,10000 (random frame seed 20261216, complex Gaussian QR basis seed 20261217). L4 Nparticles=2, all 35 rates: final worst sorted errors .00277/.00224 occupation and .00171/.00140 random for g=0/.96. QR sums <1e-9, singular values checked to 1e-10. Finite QR estimates are not exact asymptotic rates.

## Fixed occupation visibility, 2026-12-15 [Numerically tested]

Window comparison: same command below with `--dt 0.002` and `--dt 0.2` (updated SHA256 ABE631DA08C52148E17BA172F038718C1176EBB89ABB4A728A934EC22BA3973F); outputs append `_dt0.002` or `_dt0.2` before extension. 301 samples each, early insets use min(dt,.02). All 31 shared times per run match original NPZ within 1e-10 for all pairs. Mean visibility at .6: .4585/.4724/.4913; averages over t=6:.2:60: .4976/.4987/.4984. No feedback or change of dynamics.

`python calculations/code/fermion_visibility_20261215.py` (OPENBLAS_NUM_THREADS=1, MPLBACKEND=Agg, SHA256 B3FAFF90DA348A1ABA9465C09AB3FC931A842B774475247F0C7997FA1D471C63), exclusive `calculations/results/fermion_visibility_20261215.{png,npz}`. Open L8 N4, 100 matched Haar kets from setup(70,100,20261205), partner multiplies each occupation amplitude by exp(.01 i v), independent standard normal v seed 20261215. Same .3 I/70 background cancels in TV/trace distance. Fixed rank-one occupation PVM, exact unitary evolution only, no feedback. t=0:.02:6. Normalization, initial invisibility and upper bound tolerance 1e-10; analytic right slopes checked at 1e-5 within 1e-4.

g=0,.48,.96 mean slopes 1.290,1.438,1.788; matching Frobenius norm of off-diagonal H to g=0 by time rescaling gives 1.290,1.314,1.337. Mean visibility at t=1 .480,.492,.501. Most initial speed difference explained by hopping scale; residual not attributed to chaos. Middle coupling not independently classified.

## Spectral pinching after Petz, 2026-12-15 [Numerically tested]

Same setup and original detectors as Dec 14 below. After Petz, before HS normalization, retain both diagonal blocks of the instantaneous reference (ranks 1 and 69); same operation on baseline only at t=0. `python calculations/code/fermion_postpetz_20261215.py` (OPENBLAS_NUM_THREADS=1, SHA256 C3DB0434C17F45D057DD95F3DF22309A67413D6F18244CCE9DA7A17EF91382B7), exclusive `calculations/results/fermion_postpetz_20261215.csv`. Checks at 1e-9: initial pinching alone zero, first pre-pinching gain agrees with prior CSV, probability normalization, traces, block structure, HS nonincrease under pinching. All gains >1e-12.

Median feedback rates t=6 relative to projected baseline, adaptive/frozen: g=0 pair -5.459/-5.872, field -.215/-2.576; g=.96 pair -5.917/-6.125, field -.221/-3.307. Adaptive field steps 2–30: 7/928 gains >1+1e-9 in each model, all steps 2 or 3, six shared sample IDs, maxima 1.130/1.067. None elsewhere; no cumulative gain over physical input. No evidence of chaos-specific growth.

## Shared adaptive projectors, 2026-12-14 [Numerically tested]

Finite-time only. `python calculations/code/fermion_adaptive_20261214.py` (OPENBLAS_NUM_THREADS=1, SHA256 B7A86553D8F795B5075C494A61F7283184D8AF4C4DCAA034B18A72EB3D093CD5), exclusive `calculations/results/fermion_adaptive_20261214.csv`. Open L8 N4, first 32 paired Haar states and horizontal tangents from setup(70,100,20261205), rho=.3 I/70+.7 pure, dt=.2 x30. Reference-only PVMs updated vs frozen at t=0: first two sites' marginal eigenbasis (four number-resolved outcomes), or eigenbasis of rho A+A rho, A=sum 2^(i-8)n_i (zero-based sites, chosen to split degeneracies). No detector derivative. Gap/initial size/gain floors 1e-12, probability, trace and static first-step checks 1e-9.

Median feedback log gain/time at t=6 relative to initial Petz readout (first input physical, not recovered), adaptive/frozen: g=0 pair -4.230/-4.476, field -.372/-2.387; g=.96 pair -4.649/-4.701, field -.394/-2.978. No cumulative gain over unit physical input. After first measurement only 1/3712 adaptive steps exceeds 1+1e-9: integrable field sample 19 step 5, 1.00082832026639, independently reproduced with dense_read to 1e-9. Uninterrupted probability norm exceeded own baseline at least once on 29/32,29/32 (g=0 pair,field), 31/32,29/32 (.96); not chaos-specific. Frozen field median probability log gains at t=6 +1.365/+1.324 vs adaptive -.014/-.330: initial alignment matters. No energy-scale matching, other fields or size scaling tested.

## Energy-spacing diagnostic, 2026-12-11

### Eigenstate kick: probability and Petz readouts, 2026-12-13

For P an eigenprojector onto one normalized ket and local V=n₁, the physical tangent X(t)=U(t)(−i[V,P])U(t)† has no energy diagonal. Any energy-only POVM gives zero first-order signal, not a zero logarithmic exponent. Even at finite kick its probabilities are constant in time. For any POVM, the fixed-reference pure-state Petz reconstruction is P times the sum of probability tangents, hence zero (zero-probability outcomes have zero physical derivative). This does not differentiate the recovery map itself.

Separate control: previous full-rank ρ=.3 I/70+.7P with tangent .7 X, same normalized probability gains as pure case. Petz HS norm after measurement, not feedback. Fixed global random detectors test visibility of moving coherences, not spatial propagation or a local ETH test. Haar projectors have no preferred tangent orientation, so a systematic growth signal is not expected from isotropic sampling.

[Numerically tested] `python calculations/code/fermion_eigen_plyap_20261213.py` (SHA256 FE31889C6463DC5C1632760B3B5B9F1C28855538CD65808FB0D071B38D32787A), `calculations/results/fermion_eigen_plyap_20261213.csv` (exclusive write). L8 N4 full sector eigensolver indices 14–55 zero-based, two matched draws from setup(70,100,20261205), Δt=.2 through 6. Tangent norm, horizontality and energy diagonal checked to 1e-10, reconstructed trace to 1e-9, readout floor 1e-12. Projective/coarse/Wishart/weak median log gain per time at g=0: probability .00074/.01205/.01505/.00074, Petz .00157/.01126/.00863/.00084; g=.96: probability .001/−.00269/−.02549/.001, Petz .00193/.00085/−.01426/.00575. Across 16 groups median traces increased on 13–18 of 30 steps. No consistent growth advantage; does not exclude short windows. Next: distant local readout with absolute response since initially commuting kick gives zero baseline.

### Finite-resolution crossover, 2026-12-13 [Numerically tested]

L24,N4 reflection + only. H(.96)+λH(0) divided by 1+λ gives existing H(g), g=.96/(1+λ). Ran `python calculations/code/fermion_resolution_20261213.py` (SHA256 32B6A12BA6EF2797978146B6F39128147A2AD369A7B68850E2CE28DE165C23C0); `calculations/results/fermion_resolution_20261213/` contains intermediate spectra, worker checks and summary.csv (exclusive creation). Reused endpoint archives and dense worker below, deterministic no seed, trace absolute <1e-7 and trace-square relative <1e-10. Central 4277 gaps, raw r excludes adjacent pairs with max gap ≤1e-10; keep all gaps for detection. Gaussian noise in unfolded rank units, known pair equal priors, optimal one-shot success Φ(s/(2σ)). For λ=0,3,15,63,∞, cubic unfolding and σ=.2, fractions strictly above .9: .7971,.8057,.7094,.6067,.5918; mean r=.5296,.5363,.4934,.4154,.3869. Degree 5 reverses small first uptick; endpoint ordering survives σ=.1,.2,.4. This is a spacing CDF test, not proof of chaos, monotonicity or hardware performance. Next check other parity or fixed physical linewidth.

### Matched Gaussian Slater energy uncertainties [Numerically tested]

User approved interpreting coherent-state-like preparations as four Gaussian-orbital Slater determinants (not Glauber states). L24,N4 full dimension10626, no reflection restriction. Raw orbitals `exp(-(j-center)^2/(4 sigma^2))*exp(i*k*j)`, sites1..24, QR orthonormalization; occupation-basis amplitudes are occupied-row determinants. Sigma specifies pre-orthonormalization, untruncated single-orbital probability width. Identical states used for couplings0 and.96.

| Centers | sigma | k | mean H,0 | DeltaH,0 | mean H,.96 | DeltaH,.96 |
|---|---|---|---|---|---|---|
| 3,9,15,21 | 1.5 | 0 | -7.3874 | .2681 | -13.0319 | .8180 |
| 3,9,15,21 | 1.5 | pi/2 | .0202 | 1.2976 | 5.8333 | 1.5500 |
| 3,9,15,21 | 1.5 | pi | 7.4279 | .3158 | 1.7835 | .5428 |
| 3,5,7,9 | 1.5 | 0 | -6.0229 | .6788 | -8.0804 | 1.6014 |
| 3,9,15,21 | 3 | 0 | -7.3295 | .4917 | -13.1695 | .7887 |

Variance computed as `||Hpsi-meanH psi||²`, checked against second moment subtraction; maximum discrepancy2.94e-13, norm error1.11e-15, orbital orthogonality6.39e-16, all checks tolerance1e-9. Deterministic, no seed. Code `calculations/code/fermion_gaussian_slater_uncertainty_20261211.py`; result `calculations/results/fermion_gaussian_slater_uncertainty_20261211/summary.json` stores unrounded values, versions, hashes and checks. Primary inspected preparation, basis ordering and moment code. Five examples only, no ensemble conclusion; energy scales not matched, larger uncertainty does not establish chaos. Requested computation complete.

### Full-spectrum 80-bin follow-up [Numerically tested]

User requested 80 bins with enough computed spacings, not rebinning the 319-gap sample. Completed full L24,N4 spectra at couplings 0 and .96 in reflection sectors + (5346) and − (5280), sequential dense solves. Approximately 10% of levels trimmed from each end per sector; 4277 and 4223 gaps, totaling 8500 per model, unfolded separately before pooling. Cubic rank-staircase fits passed the script's 0.5%-of-retained-count RMS criterion; degrees 4/5 also monotonic, largest mean absolute gap change about .048. This criterion is a numerical choice, not a proof of accurate unfolding.

Mean raw bounded adjacent-gap ratios: coupling 0, + .3869 / − .3880; coupling .96, + .5296 / − .5204. Each integrable sector has 48 retained near-zero gaps and 40 double-near-zero pairs excluded only from undefined ratios (threshold 1e-10); nonintegrable sectors have none. All gaps remain in histograms. Eighty bins over [0,4], density counts/(8500*bin width); 149 integrable gaps and zero nonintegrable gaps outside plot, not renormalized away. Count errors in JSON are descriptive square-root-count estimates, not correlated-spectrum confidence intervals.

Artifacts: `calculations/code/fermion_spacing_10k_80bins_20261211.py`; `calculations/results/fermion_spacing_10k_80bins_20261211/{summary.json,spectra_gaps.csv,spacing_80bins.png}` and sector spectrum archives. Seed null (deterministic dense solver), one thread, tolerance 1e-8, per-worker timeout 900s; Python3.11.9, NumPy2.2.3, SciPy1.15.1. Recorded script SHA256 `93e970fe6cb91ea20f69e10d3b220bfb3e04e7df6ef76abbfb2a571f63ca0b70`. Agent reports trace and trace-square checks passed and all previous400 energies/model matched within1e-7. Primary inspected unfolding, pooling, histogram normalization and ratio code and rendered figure; no independent eigensolve performed.

Checkpoint: requested plot complete; prior artifacts preserved. Remaining limitations: no exhaustive additional-symmetry audit, unfolding sensitivity, sparse tails, and fixed N=4 is not matched-filling size scaling. No further computation required for requested plot.

### Larger-size follow-up

#### L24,N4 sparse spectrum

[Numerically tested] User authorized d10626; reflection+ sector dimension5346.
Script `calculations/code/fermion_spacing_10k_20261211.py`; artifacts under
`calculations/results/fermion_spacing_10k_20261211/`, completed record
`summary_resumed.json`, `spectra_gaps.csv`, `spacing.png`. Original runtime
gate record preserved; resumed after measured first solve justified second.
400 shift-invert eigenvalues/model, central320 levels retained,319 gaps,
318 raw adjacent-gap ratios. Targets sector mean energies .5000/.9583,
retained windows .2887.. .7118 and .6762..1.2401 for couplings0/.96.
Mean bounded gap ratios .3930/.5016. Degree3 staircase unfolding;
monotonic degree4/5 alternatives shift gaps mean absolute .068/.068
and .0197/.0200 respectively. 416-level overlap matches all extracted400
within1e-7; no near-zero retained gaps at1e-10. This overlap does not certify
spectral contiguity or complete degenerate multiplicities.
Primary inspected final histogram plot: Poisson-like integrable and
repulsion/non-Poisson nonintegrable contrast. No interpolation displayed,
as user requested. No exhaustive symmetry audit; fixedN versus largerL
changes filling and is NOT matched-density scaling. No form factor computed.

[Numerically tested] User authorized L12,N4,d495. Reflection sectors255/240;
central80% retained separately, degree3 smooth staircase unfolding,
395 within-sector gaps pooled per model. Script
`calculations/code/fermion_spacing_495_20261211.py`; data and plot under
`calculations/results/fermion_spacing_495_20261211/`.
Raw central-gap ratio means: coupling0 +sector .4085 (199 ratios),
-sector .3974 (186); coupling.96 +sector .5464 (203), -sector .5084 (190).
Integrable sectors retain8/9 near-zero gaps; four double-near-zero adjacent
pairs per sector omitted only from undefined ratios, not from gap data.
Nonintegrable sectors have no near-zero gaps. Reflection commutators zero,
sector reconstruction maximum error2.39e-13.

Degree4/5 fits remained monotonic; mean absolute unfolded-gap shifts
.0330/.0356 for coupling0, .0277/.0420 for coupling.96; histogram
total-variation changes .0380/.0430 and .0304/.0532. Primary inspected plot:
coupling0 resembles Poisson more than GOE and .96 displays GOE-like level
repulsion. PCHIP curves are visual guides, not probability-density fits.
Other symmetries not exhaustively audited; finite-size evidence supports
the expected contrast but is not proof of chaos, nor verification of
the earlier six-site Lyapunov diagnostic.

[Numerically tested] Requested consecutive energy gaps and interpolated
spacing distribution for existing L6,N3 models. Script
`calculations/code/fermion_spacing_20261211.py`; artifacts
`calculations/results/fermion_spacing_20261211/{spacing.png,summary.json,spacings.csv}`.
Full spectra have 20 levels and 19 consecutive gaps. Reflection-resolved
sectors each have dimension10; pool 9 gaps per sector after dividing by
each sector's mean (18 gaps/model). This is a global mean-normalized proxy,
NOT reliable local unfolding. PCHIP curves through gap samples and histogram
midpoints are visual interpolation only, not additional data or a fitted
normalized probability density. Poisson/GOE reference curves do not constitute
classification. Reflection commutator checked; max sector eigenvector
residual7.59e-15. Other possible symmetry resolution and larger sizes untested.
Primary inspected resulting figure. Requested plot complete, but too few
gaps for reliable distribution/chaos conclusions.

## Fixed IC probability readout — 2026-12-11

### Requested 20-outcome comparison

### Localized IC optimization checkpoint

### Helstrom visibility threshold pilot

#### Early crossing refinement

[Numerically tested] User requested refine crossings within [0,.1] BEFORE
selecting three optimization horizons. New
`calculations/code/fermion_helstrom_refined_20261211.py` preserves threshold
.5 and original 200-candidate pool per model. Only candidate index0
(original optimization horizon .1) crosses in this interval for each model.
Earliest pool crossings: coupling0 .09755685550746648; coupling.96
.07776494005969926. All candidates start below threshold.
Halved bracket-step check changes roots <=6.4e-13; no global earliest-time
claim over all perturbations.

Common targets are .25,.5,.75 times the earlier crossing:
T=.019441: rates 1.03547/1.47781, difference .44234;
T=.038882: rates 1.03052/1.46999, difference .43947;
T=.058324: rates 1.02410/1.45776, difference .43365.
Rates ordered coupling0/coupling.96. All six unconstrained pure-orbit SVD
maxima pass 101-point path constraints and 201-point refinement, so are
global optima for the sampled constrained problems; no SLSQP needed.
Refined max visibility pairs .48149/.48623,.48594/.49234,.49052/.49856.
No continuous-time feasibility certificate. Direct readout error <=1.76e-17,
generalized-eigenvalue/SVD discrepancy2.22e-15, physical curve difference
error3.33e-13, H0 rate zero, detector spectrum replay exact.
Artifacts `calculations/results/fermion_helstrom_refined_20261211/{summary.json,crossings.png}`;
JSON contains vectors, all candidate crossings, paths, parameters and hashes.
Primary checked saved crossing evidence; no separate rerun.
Checkpoint: requested early-time comparison complete. Visibility cutoff is
not saturation plateau; very short-time model difference is not a chaos
discriminator. Continuous constraint certification and Hamiltonian-timescale
controls remain unperformed.

[Numerically tested, 2026-12-11] User replaced spatial saturation with a
per-tangent visibility cutoff: r(t)=||readout(V(t))||_1/||V||_1, initially
threshold .9, lower if no crossing in tested window. Optimize L2 probability
growth only for tangents staying below cutoff. Same localized pure state,
38-dimensional physical tangent domain and fixed 800-outcome IC detector.
For pure-orbit tangents ||V||_1=sqrt(2)||V||_HS. This is an infinitesimal
Helstrom fraction, not finite-state saturation or a demonstrated plateau.

Script `calculations/code/fermion_helstrom_ic_opt_20261211.py` screened
200 exact unrestricted L2 maximizers per model (horizons .1..20), tracking
each on the 0..20 grid, dt=.1. Highest tested common crossed threshold was
.5; .9,.8,.7,.6 had no sampled crossings (not proofs of unattainability).
All screened candidates began below .5; earliest sampled crossing was .1
for both models. Selected common target times .025,.05,.075.
Optimized rates coupling0/coupling.96/difference:
T=.025: 1.03421/1.47603/.44182;
T=.05: 1.02703/1.46353/.43651;
T=.075: 1.01747/1.44291/.42544.
Last coupling.96 rate is an SLSQP feasible achieved lower bound, NOT a
certified maximum; the corresponding difference also is not the difference
of two certified maxima. Other five unrestricted maxima were feasible on
the constraint grid and hence global for the grid-constrained problem.
Tangents differ between models and times.

Final half-spacing checks gave max r respectively .48269/.48792,
.48852/.49588,.49483/.4999999917. Last result is threshold-adjacent;
no continuous-time certificate. Direct readout error <=1.75e-17,
generalized-eigenvalue/SVD discrepancy 3.55e-15, trace-norm identity error
4.44e-16. Additional H=0 audit zero, physical-curve difference error
<=3.33e-13. Artifacts:
`calculations/results/fermion_helstrom_ic_opt_20261211/{summary.json,screen.png,additional_checks.json}`.
Primary inspected saved screening/status evidence; no separate rerun.

Checkpoint: bounded comparison completed, but .1 is the FIRST screening
time step, so crossing-time resolution is inadequate to call these universal
pre-saturation times. Feasibility is candidate-specific and grid-only.
Next discriminating step is early-time crossing refinement and continuous
constraint certification, especially the last near-boundary candidate.
No chaotic classification/discriminator inferred; coupling strengths also
change the Hamiltonian timescale.

[Unresolved, 2026-12-11] User requested optimization at three common
pre-saturation times, comparing the two couplings. New script
`calculations/code/fermion_localized_ic_opt_20261211.py` uses the same
800-outcome IC detector and pure Fock preparation with sites 0,1,2 occupied.
Candidate optimization domain is its 38-real-dimensional physical pure-orbit
tangent space with initial probability-norm calibration, not all 399
traceless Hermitian directions.

Spreading sampled at dt=.05 through T=40; MSD is mean squared distance from
fixed initial center 1, per particle. Operational plateau criterion uses
width-2 running averages, reference over T=20..40, tolerance 10% of change
from initial MSD, and width-4 persistence. Neither model qualified.
First nonpersistent crossings 5.05 (coupling0) and 4.10 (.96) are NOT
saturation times. Late MSD means 5.0785/5.1451, unsmoothed standard deviations
.9436/.9377. No common target times selected and NO optimizations run.
Detector spectrum replay exact, tangent-basis error 1.37e-15, whitening
error 1.29e-14. Optimization-specific zero diagnostics in summary JSON
are placeholders, not passed checks; primary corrected its misleading
status string to explicitly record the blocker.

Artifacts: `calculations/results/fermion_localized_ic_opt_20261211/`
contains `summary.json`, `spreading.png`, `NOT_RUN_CHECKS.json`.
Next step requires agreeing a different finite-size spreading-time criterion
or explicit early times; do not silently relax the plateau criterion or
report a nonexistent optimized comparison.

[Numerically tested] User subsequently requested 20 outcomes despite failure
of full-domain Escher. New script `calculations/code/fermion_20outcome_readout_20261211.py`
replays the same four preparations/tangents (seed 20261211) and uses detector
seed 20261212. Square frame normalization of 20 rank-one vectors yields a
rank-one PVM, not IC. Rank 19 on the 399-dimensional traceless Hermitian
domain, nullity 380, full-domain c=0 and C=1 to roundoff. No finite global
Escher rate bound. Rectangular SVD's nonzero singular values must not be
mistaken for a positive full-domain lower bound.

At T=8 the four directional rates are [0.02552,0.03266,-0.06034,-0.03916]
for coupling 0 and [0.02285,-0.04178,-0.03516,0.00727] for 0.96.
H=0 rates vanish; no feedback or generator optimization. Completeness error
3.50e-13, projector idempotence error 5.27e-14, tangent norm error 8.88e-16,
preparation replay error zero, preparation finite-difference error 8.33e-10
(step 1e-5, tolerance 1e-8; other checks 1e-10).
Artifacts: `calculations/results/fermion_20outcome_readout_20261211/{summary.json,rates.png}`.
JSON records source hashes, versions and all time-resolved rates. Run from
projects/chaos using `python calculations/code/fermion_20outcome_readout_20261211.py`.
Primary checked rank/nullspace handling, rate expression and saved diagnostic
evidence. One detector/four directions do not establish chaos discrimination;
requested pilot complete, no larger ensemble tested.

[Numerically tested] User requested finite-time probability tangent rates and
the uniform differential bounds c,C (called "Escher" in discussion), not
asymptotic rates or feedback. New pilot uses the same L=6,N=3,d=20 Hamiltonians,
four matched rho=0.7|psi><psi|+0.3I/d and HS-normalized commutator tangents.
One fixed shared random rank-one 800-outcome POVM, normalized by the frame
inverse square root, has traceless-Hermitian readout rank 399. Seed 20261211.
Euclidean probability norm versus HS tangent norm gives
c=0.009983787181572409, C=0.06528367096661501, C/c=6.538968607735595.
These are singular-value bounds on the full traceless tangent space, not
trajectory sampling estimates. The detector is IC, not SIC.

Exact unitary endpoint transport at T=0.2,...,8, with no intermediate
measurement, yields lambda_f=log(||readout(V(T))||/||readout(V(0))||)/T.
At T=8 the four rates for next-nearest coupling 0 are
[-0.00764,-0.00186,-0.00584,-0.00244]; for 0.96 they are
[-0.00405,0.00038,0.00196,0.00252]. All rates obey
|lambda_f| <= log(C/c)/T (0.23472 at T=8).
H=0 rates vanish. These are directional rates, not a full singular spectrum.
The HS reference rate is exactly zero; finite-time readout rates depend on
the detector metric. No chaos discriminator or small-system chaos
classification is established by this one-detector, four-direction pilot.

Evidence: `calculations/code/fermion_ic_readout_20261211.py`,
`calculations/results/fermion_ic_readout_20261211/summary.json`,
and `rates.png` in that result directory. Command from projects/chaos:
`python calculations/code/fermion_ic_readout_20261211.py`; refuses overwrite.
Code SHA256 b36f7fa96d9dd5fe947239c3da2e0045365d18a4430f9aa9071a60dddee63ccf.
Tolerance 1e-10; central preparation finite difference step 1e-5 with
tolerance 1e-8. Completeness error 1.22e-14, tangent norm error 8.88e-16,
matrix/direct readout error 4.78e-17, finite-difference error 1.41e-10.
Primary inspected POVM normalization, HS basis, transport, rate normalization,
Hamiltonian helper and saved diagnostic evidence; no separate rerun.

Checkpoint: requested bounded calculation complete. A larger ensemble or
symmetry-resolved chaos verification would be a separate next test, not
evidence supplied here. No feedback, generator optimization or SIC used.

## Scope and status

[Numerically tested] User requested a qualitative comparison of reconstruction
and probability/pinching approaches for the integrable and nonintegrable
models of Šafránek, Deutsch and Aguirre, arXiv:1803.00665v2, Sec. VII,
Eq. (46). This is a spinless-fermion model, not an ordinary Bose–Hubbard
model. Paper parameters: open boundaries, hbar=t=V=1; (t',V')=(0,0) or
(0.96,0.96). The paper's example uses N=4, L=16 after an expansion; this
pilot instead uses N=3, L=6, fixed full system, dimension 20. No level
statistics or chaos classification was checked for this small realization.

## Experiment

Four matched states rho=0.7|psi><psi|+0.3 I/20 and matched tangents
X=-i[A,rho], with random complex-Gaussian psi and Hermitian A, normalized in
Hilbert–Schmidt norm. One five-outcome complex-Gaussian Wishart POVM normalized
to sum to identity; independently one fixed random rank-one projective pinching
basis. Same draws for both Hamiltonians. Seed 20261204. Exact exponentials,
horizon T=8, intervals 0.2 and 0.1. The POVM elements are random-matrix
Gaussian, not Gaussian functions of a position variable.

For POVM reconstruction use R_rho(X)=sum_a Tr(E_a X)
sqrt(rho) E_a sqrt(rho)/Tr(E_a rho), varying reference rho unitarily.
For tau use fixed-basis pinching F(X). The two detector ensembles are distinct.
The physical tangent and rho are evolved by exact common unitary conjugation.
Scalar protocol divides the full tangent by its observed HS norm each step.
Feedback protocol replaces the tangent by the normalized reconstruction or
pinched operator each step: this is a different, intervened process. Both start
with the physical tangent divided by its initial readout norm. Feedback
initially retains unobserved components until its first intervention.

## Results

At T=8, scalar rates for reconstruction at t'=0 are
0.00923, 0.01844, 0.04197, -0.21946; at t'=0.96 they are
-0.00855, -0.10250, -0.00019, -0.07956. Pinching scalar rates at t'=0
are -0.01765, -0.06005, 0.06437, -0.01350; at t'=0.96 they are
0.04471, -0.01497, 0.03863, 0.00044. Both signs occur and ranges overlap.
Four examples and one detector draw cannot establish a discriminator.

At interval 0.2 the reconstruction feedback rates span -11.71 to -11.55
(integrable) and -12.49 to -12.00 (nonintegrable); at interval 0.1 they
span -22.40 to -22.01 and -22.90 to -22.46. Pinching feedback spans
-0.549 to -0.472 versus -0.884 to -0.681 at 0.2, and -0.319 to -0.277
versus -0.486 to -0.367 at 0.1. Changing interval changes intervention
frequency and the physical protocol; this is not integrator convergence.
Detector-induced decay requires comparison with identity evolution; the code
only checks trace-norm contraction for that control, not its rates.

## Evidence and limits

`../../calculations/code/fermion_readout_pilot_20261204.py` and
`../../calculations/results/fermion_readout_pilot_20261204.json`;
run from project root as `python calculations/code/fermion_readout_pilot_20261204.py`.
The code refuses to overwrite results. SHA256
803e498a94791b020ac447abddd74dde0336c9d69a326038fc5bdfb3d6fb9ca9;
Python 3.11.9, NumPy 2.2.3, SciPy 1.15.1. POVM completeness error 1.1e-14;
minimum probability 0.124; scalar telescoping error 1.9e-13; scalar endpoint
interval difference 1.2e-14. Finite-difference preparation/readout check
6.3e-11 tests fixed-reference reconstruction, not differentiation with respect
to the reference. Independently constructed full-Fock fermionic creation and
annihilation matrices reproduce both Hamiltonian matrices exactly, including
the next-nearest hopping sign.

Uncorrected feedback developed amplified trace roundoff; current run Hermitizes
and subtracts Tr(Y)rho before each normalization, with maximum relative
correction 2.2e-14. This is a numerical repair, not proof of convergence in
near-zero directions. Reconstructed feedback is a CPTP measure-and-prepare
channel at each reference, fixing rho and preserving trace. Trace-norm
contractivity bounds its cumulative HS gain in finite dimension, though
individual HS steps can expand. Fixed projective pinching contracts HS norm.
Neither establishes the requested chaos indicator.

## Checkpoint

Objective: matched comparison of both readouts and both rescaling conventions.
Result: provisional finite-time overlap and feedback interval sensitivity;
no robust separation demonstrated. Blockers: one detector realization,
four initial states, one small system and horizon; no uncertainty estimates,
multiple particle numbers, identity-feedback rates, or predeclared classifier.
Next discriminating step: matched ensembles of POVMs, pinching bases, states
and horizons with identity-evolution feedback baselines and initial-visibility
controls, at more than one size. Report distributions and uncertainty rather
than selecting positive rates. Retain the scalar/intervention distinction.

## Full 16-site feasibility gate

[Numerically tested] User requested the full L=16, N=4 sector. Two independent
matched state/basis draws, seeds 20261205 and 20261206, d=1820, dt=0.2,
T=0.4, one full-rank random rank-one projective measurement per draw. Both
the reconstruction and pinching use the same projectors. Base state is
0.7|psi><psi|+0.3 I/d; the normalized tangent is a random rank-two physical
unitary-orbit tangent. A random full-system preparation was used, not the
paper's initial 8-site confinement and expansion. There is no full-size
Wishart POVM result. Matched Hamiltonians use paper couplings, and H=0 is an
identity control. Scalar and feedback protocols are as defined above.

T=0.4 rates, each pair integrable/nonintegrable:
seed 20261205: pinching scalar 0.0509/0.0125, pinching feedback
-0.6693/-1.1913, reconstruction scalar -0.0232/-0.0262, reconstruction
feedback -2.9736/-3.5456.
seed 20261206: pinching scalar 0.0384/0.0220, pinching feedback
-0.5975/-1.1322, reconstruction scalar 0.0107/0.1865, reconstruction
feedback -2.9848/-2.9670. Identity reconstruction feedback rates
-2.2775 and -2.3724; other identity rates approximately zero.
This short, two-draw gate cannot support detector or chaos discrimination.

Sparse Hamiltonian action and exact low-rank reference/tangent factors were
checked against dense calculations at L=6 for all four branches and all three
models (max matrix discrepancy 1.29e-14). At full size, scalar telescope error
<=6.65e-16, max tangent trace 9.24e-14, max relative trace repair 5.80e-15.
Full-size JSON fields `matrix_error`, `rate_error`, `factor_norm_error` are
zero placeholders because direct dense comparison was disabled, not measured
zero errors. Seed 20261206 initial readout norms: 0.02261 pinching, 0.01472
reconstruction. Sparse propagation is numerical, not analytically exact;
no full-size independent propagator convergence comparison.

Outputs `../../calculations/results/fermion_sparse_full_gate_20261204.json`
and `../../calculations/results/fermion_sparse_checkpoints_two_step_full_20261205.json`.
Code `../../calculations/code/fermion_sparse_staged_20261204.py` and
`../../calculations/code/fermion_sparse_checkpoints_20261205.py`.
Sampled process peaks approximately 0.47 and 0.50 GiB, times 146 and 232 s;
a separate four-step attempt timed out at 420 s and produced no result. Resource
records are in `../../calculations/results/fermion_sparse_*monitor_20261205.json`.
One BLAS thread. Script hashes and Python/NumPy/SciPy versions in result JSON.

Checkpoint: full dimension is feasible for a brief projective gate; the
requested >=100-state heterogeneous-detector experiment is not completed.
The earlier L=6 ensemble job was cancelled without validated results. The
full-size naive feedback implementation is too slow for 100 states at the
tested horizon without major optimization; benchmark compressed transition
operators and detector structure before scaling, validate any alternative at
L=6, and preserve the distinct feedback and scalar definitions. Longer
horizons, many detectors and states, paper expansion preparation, uncertainty,
and Wishart effects remain open.

## Eight-site ensemble checkpoint

[Numerically tested] The subsequent L=8, N=4, d=70 calculation completes
100 matched random full-system states, two draws per family, 30 interventions
at dt=0.2 (T=6), both protocols and H=0 control. Families are rank-one
projective, five-block projective, five-effect Wishart, weak projective, and
pinching. Reference rho=0.7|psi><psi|+0.3 I/d; tangents are random
unitary-orbit directions. This is not the paper's L=16 expansion preparation.
Seed 20261205, bootstrap seed 20261206. Results and detector-conditional
state bootstrap distributions are in
`../../calculations/results/fermion_readout_fast_20261205/summary.json`,
with per-detector checkpoints alongside; code is
`../../calculations/code/fermion_readout_fast_20261205.py`.

Mean matched rates (0.96 minus 0) for scalar / feedback are respectively:
projective 0.0007 / -0.7787; coarse 0.0019 / -0.7243; Wishart
-0.0015 / -0.6799; weak 0.0045 / -0.6175; pinching 0.0025 / -0.5307.
Feedback contrasts are negative for both individual draws in every family;
they compare repeatedly intervened dynamics, not closed-system tangent
growth. Bootstrap intervals condition on just two fixed detectors and do
not establish population-level discrimination. Scalar rates telescope.

Full run took 13.48 s with one BLAS thread using low-rank reference and
detector-basis/effect contractions. Dense-map comparisons at L=6 and L=8,
all families and models, test one state per branch for five steps and scalar
endpoints; maximum log discrepancy approximately 1.1e-14. Full-run maximum
tracelessness error 5.4e-15 and relative numerical trace repair 1.9e-12.
Full checkpoint `dense_log_error` zeros are placeholders, not dense checks;
`min_gain` is only the final step. Initial erroneous Wishart probability was
fixed before these validations and production. Validation metadata and exact
commands are in `run_notes.json` in the same results directory.

Remaining gaps: only two detector draws, one size/horizon/interval, no
30-step dense comparison, no finite difference or independent Choi test for
this implementation. No asymptotic or chaos claim follows. A next test is
more independently sampled detector bases and sizes/horizons, with identity
controls and interval dependence retained, rather than treating conditional
state intervals as detector-population uncertainty.

### Time-resolved rerun

[Numerically tested] The same seeded L=8 ensemble was rerun recording all 30
individual feedback log gains, cumulative feedback rates, and scalar endpoint
rates, for each state and detector. Code
`../../calculations/code/fermion_readout_trajectory_20261205.py`; arrays and
summary under `../../calculations/results/fermion_readout_trajectory_20261205/`.
Final rates reproduce the saved original checkpoints exactly in floating point;
this checks recording consistency, not independent correctness of the shared
factorization. Maximum trace residual 5.33e-15, repair 1.82e-12.

Mean cumulative feedback rates at steps 1, 5, 10, 20, 30 (integrable /
nonintegrable): pinching [0.040,-0.705,-0.774,-0.782,-0.770] /
[0.023,-1.256,-1.352,-1.336,-1.301]; projective reconstruction
[0.018,-2.912,-2.971,-3.105,-3.164] /
[0.000,-3.547,-3.714,-3.880,-3.942]. Remaining readouts and instantaneous
gains are in the summary. First step is direct readout growth; it does not
include the effect of repeatedly feeding back previously reconstructed tangents.
H=0 yields negative reconstruction feedback rates but zero pinching feedback
up to roundoff. No long-time convergence inferred.

### Spectrum investigation, in progress

The user requests QR spectra, exact null directions, and sums of positive
rates, with efficient memory use. For prescribed channel sequences the
reconstruction and pinching steps are CPTP; trace-norm contractivity gives
HS product norm <= sqrt(d), so positive asymptotic exponents are excluded.
Pinching and unitary conjugation are individually HS contractions, so
finite-time HS singular and orthonormal-QR rates are nonpositive as well.
Finite-time reconstruction rates may be positive due to transient HS expansion.
This is the fixed-reference-channel tangent cocycle, not the derivative of
the nonlinear update rho -> R_rho(rho)=rho; the latter includes derivatives
of R_rho and is just identity for this isolated update.

If the effects span dimension r including I, reconstruction has rank r-1 on
traceless Hermitian operators and d²-r exact kernel dimensions. Complete
rank-one pinching has rank d-1 and kernel dimension d²-d. Later steps may
reduce rank further. QR completion must not introduce artificial surviving
directions; numerical near-zero must not be silently labeled exact zero.
Finite-time QR rates depend on the initial ordered frame and generally differ
from basis-independent singular-value rates. Raw effect coefficients require
the physical HS Gram metric, and full-space finite-time singular values require
the first-step input metric.

Preliminary code `../../calculations/code/fermion_full_spectra_20261205.py`
and results in `../../calculations/results/fermion_full_spectra_20261205/`;
read `PROVISIONAL_STATUS.txt` before using artifacts. One state/draw for
coarse-projective and Wishart gave no positive finite-time QR or singular
rates; this is not an ensemble result. L=6 dense-transition check 5.2e-15,
determinant/singular identity 1.2e-13, but initial L=8 full sweep was too
slow and stopped. Next step: optimize using small first-step Gram matrices and
single-thread BLAS, verify against the dense map and finish matched ensemble.

The optimized Gram-matrix sweep completed at the same L=8 ensemble scope:
100 states, two draws, 30 steps at dt=0.2, all five families and three
Hamiltonians. Code `../../calculations/code/fermion_spectra_gram_20261205.py`;
results `../../calculations/results/fermion_spectra_gram_20261205/`, particularly
`summary_complete.json` and `VALIDATION_PROFILE.txt`. First-step right singular
vectors fix the QR frame; unit HS input normalization differs from the earlier
single-tangent readout normalization. QR positive-rate sums are zero for both
Hamiltonians and all families, as are singular-rate positive sums. H=0
projective reconstruction has mean positive singular-rate sum 0.00649
(conditional state-bootstrap 95% [0.00475,0.00853]); QR sum zero. This
finite-time transient at H=0 illustrates that such positivity is not a chaos
indicator. H=0 pinching apparent positives ~1e-13 are roundoff.

Mean largest singular rates, integrable/nonintegrable: projective -2.7419/
-3.5384; coarse -5.0216/-5.7478; Wishart -13.1813/-13.8695; weak
-20.6916/-21.3062; pinching -0.6235/-1.0462. Structural first-step exact
kernel dimensions: 4830 for 70-effect projective/weak and rank-one pinching,
4895 for five-effect coarse/Wishart. Later exact rank losses require separate
checking. Across all projective runs 4436 out of 41400 surviving singular slots
are numerically unresolved (NaN), not counted as exact -infinity; the positive
sum is determined by the resolved top rates. A first-ten-state per-transition
SVD rank audit was completed; the full-sample rank audit was still running at
this checkpoint. Finite-time QR basis dependence, particularly pinching's
degenerate initial singular frame, and the two-detector limitation remain.

The full per-transition SVD audit subsequently completed: 87,000 post-first
transitions across all states, detectors, models and families, none below the
1e-12 numerical rank threshold; minimum observed singular-value ratio 0.0813.
See `../../calculations/results/fermion_spectra_gram_20261205/rank_audit_100.json`.
This does not resolve the ill-conditioned 30-step projective product values.
